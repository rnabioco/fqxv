//! Assign overlapping long reads to the same block.
//!
//! Reads are compared by a sketch of canonical k-mers. Each read keeps its strongest
//! neighbours, the strongest pairs are merged first into clusters of at most half a
//! block, clusters are packed into blocks next to the ones they overlap, and a few
//! passes then move single reads to the block that holds most of their overlaps.
//!
//! Everything here is a function of the reads alone, never of the thread count.

use rayon::prelude::*;
use tracing::info;

/// K-mer length: long enough that chance and most repeats do not pair reads, short
/// enough to fall between HiFi errors.
const K: usize = 25;
/// Densest sampling: one k-mer in 64.
const SAMPLE_LIMIT: u64 = u64::MAX / 64;
/// Most sampled k-mers held at once, at 12 bytes each. Larger inputs are sampled
/// more thinly instead of taking more memory; this is still 70 k-mers per 20 kb read
/// at 37 Gbases.
const MAX_ENTRIES: usize = 1 << 27;
/// A k-mer in more reads than this is treated as a repeat, unless the whole file is
/// covered that deeply.
const REPEAT_FLOOR: usize = 48;
/// Bound on the same, so that no k-mer costs more than this many pairings per read.
const REPEAT_CEILING: usize = 512;
/// Neighbours kept per read.
const NEIGHBOURS: usize = 16;
/// Most reads grouped, so that `2 * NEIGHBOURS` list entries a read fit a `u32`.
const MAX_READS: usize = 1 << 26;
/// Passes of single-read moves.
const REFINE_PASSES: usize = 4;

#[inline]
fn mix64(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Distinct k-mer hashes of `read` below `limit`, in `out`.
fn sketch_read(read: &[u8], limit: u64, out: &mut Vec<u64>) {
    out.clear();
    let mask = (1u64 << (2 * K)) - 1;
    let (mut fw, mut rc, mut run) = (0u64, 0u64, 0usize);
    for &b in read {
        let c = u64::from(fqxv_dna::code_strict(b));
        if c > 3 {
            run = 0;
            continue;
        }
        fw = (fw << 2 | c) & mask;
        rc = rc >> 2 | (3 - c) << (2 * (K - 1));
        run += 1;
        if run >= K {
            let h = mix64(fw.min(rc));
            if h < limit {
                out.push(h);
            }
        }
    }
    out.sort_unstable();
    out.dedup();
}

/// The sampled k-mers of every read seen so far.
pub(crate) struct Sketch {
    limit: u64,
    max_entries: usize,
    /// `[hash high, hash low, read]`.
    entries: Vec<[u32; 3]>,
    reads: u32,
}

impl Sketch {
    pub(crate) fn new() -> Self {
        Self::with_capacity_limit(MAX_ENTRIES)
    }

    fn with_capacity_limit(max_entries: usize) -> Self {
        Sketch {
            limit: SAMPLE_LIMIT,
            max_entries,
            entries: Vec::new(),
            reads: 0,
        }
    }

    /// Add the next `reads`, in file order.
    pub(crate) fn extend(&mut self, reads: &[&[u8]]) {
        let (first, limit) = (self.reads, self.limit);
        let new: Vec<Vec<[u32; 3]>> = reads
            .par_iter()
            .enumerate()
            .map_init(Vec::new, |buf, (i, r)| {
                sketch_read(r, limit, buf);
                let id = first + i as u32;
                buf.iter()
                    .map(|&h| [(h >> 32) as u32, h as u32, id])
                    .collect()
            })
            .collect();
        self.reads += reads.len() as u32;
        for v in new {
            self.entries.extend(v);
        }
        // Halving a threshold keeps exactly the k-mers a lower one would have
        // sampled from the start, so how the reads were batched does not matter.
        while self.entries.len() > self.max_entries {
            self.limit /= 2;
            let limit = self.limit;
            self.entries
                .retain(|e| (u64::from(e[0]) << 32 | u64::from(e[1])) < limit);
        }
    }

    /// Weighted neighbours of each read: `(neighbour, shared k-mers)`, symmetric.
    fn into_graph(mut self) -> Graph {
        let n = self.reads as usize;
        self.entries.par_sort_unstable();
        // Reads by k-mer, for the k-mers found in more than one read.
        let mut ids: Vec<u32> = Vec::new();
        let mut buckets: Vec<u32> = vec![0];
        for run in self.entries.chunk_by(|a, b| a[..2] == b[..2]) {
            if run.len() > 1 {
                ids.extend(run.iter().map(|e| e[2]));
                buckets.push(ids.len() as u32);
            }
        }
        drop(self.entries);
        let cap = repeat_cap(&buckets);

        // K-mers by read.
        let mut start = vec![0u32; n + 1];
        for &r in &ids {
            start[r as usize + 1] += 1;
        }
        for i in 0..n {
            start[i + 1] += start[i];
        }
        let mut at = start.clone();
        let mut kmers = vec![0u32; ids.len()];
        for (b, w) in buckets.windows(2).enumerate() {
            for &r in &ids[w[0] as usize..w[1] as usize] {
                kmers[at[r as usize] as usize] = b as u32;
                at[r as usize] += 1;
            }
        }
        drop(at);

        let mut edges: Vec<Edge> = (0..n)
            .into_par_iter()
            .map_init(
                || (Vec::new(), Vec::new()),
                |(seen, top): &mut (Vec<u32>, Vec<(u32, u32)>), r| {
                    seen.clear();
                    top.clear();
                    for &b in &kmers[start[r] as usize..start[r + 1] as usize] {
                        let s = buckets[b as usize] as usize..buckets[b as usize + 1] as usize;
                        if s.len() <= cap {
                            seen.extend(ids[s].iter().filter(|&&o| o as usize != r));
                        }
                    }
                    seen.sort_unstable();
                    top.extend(
                        seen.chunk_by(|a, b| a == b)
                            .map(|run| (run.len() as u32, run[0])),
                    );
                    // Strongest first, the earlier read on ties.
                    top.sort_unstable_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
                    top.iter()
                        .take(NEIGHBOURS)
                        .map(|&(weight, o)| Edge {
                            a: o.min(r as u32),
                            b: o.max(r as u32),
                            weight,
                        })
                        .collect::<Vec<_>>()
                },
            )
            .flatten_iter()
            .collect();
        edges.par_sort_unstable();
        edges.dedup();
        Graph::new(n, edges)
    }

    /// Split reads of the given lengths into blocks of about equal size, none over
    /// `budget` bases unless a single read is. Returns each block's reads in file
    /// order, blocks ordered by their first read, or `None` when there is nothing to
    /// gain: a single block, or no overlaps.
    #[cfg(test)]
    pub(crate) fn into_blocks(self, lens: &[u32], budget: u64) -> Option<Vec<Vec<u32>>> {
        self.into_overlaps(lens, budget)?.blocks(lens, budget)
    }

    /// Which reads overlap, for [`Overlaps::blocks`] with `budget` or more. `None` when
    /// those would give nothing.
    pub(crate) fn into_overlaps(self, lens: &[u32], budget: u64) -> Option<Overlaps> {
        debug_assert_eq!(lens.len(), self.reads as usize);
        if blocks_for(lens, budget) < 2 || lens.len() > MAX_READS {
            return None;
        }
        let graph = self.into_graph();
        (!graph.edges.is_empty()).then_some(Overlaps(graph))
    }
}

/// Blocks of `budget` bases for reads of the given lengths.
fn blocks_for(lens: &[u32], budget: u64) -> usize {
    let total: u64 = lens.iter().map(|&l| u64::from(l)).sum();
    // A little slack lets whole clusters land where their neighbours are.
    total.div_ceil((budget - budget / 32).max(1)) as usize
}

/// The overlaps between the reads of a [`Sketch`].
pub(crate) struct Overlaps(Graph);

impl Overlaps {
    /// See [`Sketch::into_blocks`].
    pub(crate) fn blocks(&self, lens: &[u32], budget: u64) -> Option<Vec<Vec<u32>>> {
        let graph = &self.0;
        let total: u64 = lens.iter().map(|&l| u64::from(l)).sum();
        let n_blocks = blocks_for(lens, budget);
        if n_blocks < 2 {
            return None;
        }
        let mut p = Packing {
            lens,
            graph,
            block: vec![UNPLACED; lens.len()],
            fill: vec![0; n_blocks],
            budget,
            affinity: vec![0; n_blocks],
            touched: Vec::new(),
        };
        p.place_clusters(total / n_blocks as u64 / 2);
        p.refine();
        info!(
            blocks = n_blocks,
            edges = graph.edges.len(),
            kept_pct = p.kept_percent(),
            "grouped overlapping reads"
        );
        let mut blocks = vec![Vec::new(); n_blocks];
        for (r, &b) in p.block.iter().enumerate() {
            blocks[b as usize].push(r as u32);
        }
        blocks.retain(|b| !b.is_empty());
        blocks.sort_unstable_by_key(|b| b[0]);
        Some(blocks)
    }
}

/// How many reads may share a k-mer before it is ignored: a few times the typical
/// multiplicity, so that deeply covered genomes are not mistaken for repeats.
/// `buckets` are cumulative counts.
fn repeat_cap(buckets: &[u32]) -> usize {
    let mut entries = [0u64; REPEAT_CEILING + 1];
    for w in buckets.windows(2) {
        let m = (w[1] - w[0]) as usize;
        entries[m.min(REPEAT_CEILING)] += m as u64;
    }
    let half = entries.iter().sum::<u64>() / 2;
    let mut acc = 0;
    let median = entries.iter().position(|&e| {
        acc += e;
        acc > half
    });
    (median.unwrap_or(0) * 4).clamp(REPEAT_FLOOR, REPEAT_CEILING)
}

/// Two reads (`a < b`) and how many sampled k-mers they share.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Edge {
    a: u32,
    b: u32,
    weight: u32,
}

struct Graph {
    edges: Vec<Edge>,
    start: Vec<u32>,
    adjacent: Vec<(u32, u32)>,
}

impl Graph {
    fn new(n: usize, edges: Vec<Edge>) -> Self {
        let mut start = vec![0u32; n + 1];
        for e in &edges {
            start[e.a as usize + 1] += 1;
            start[e.b as usize + 1] += 1;
        }
        for i in 0..n {
            start[i + 1] += start[i];
        }
        let mut at = start.clone();
        let mut adjacent = vec![(0, 0); edges.len() * 2];
        for e in &edges {
            for (p, q) in [(e.a, e.b), (e.b, e.a)] {
                adjacent[at[p as usize] as usize] = (q, e.weight);
                at[p as usize] += 1;
            }
        }
        Graph {
            edges,
            start,
            adjacent,
        }
    }

    fn neighbours(&self, r: u32) -> &[(u32, u32)] {
        let r = r as usize;
        &self.adjacent[self.start[r] as usize..self.start[r + 1] as usize]
    }

    /// Merge the strongest pairs first, up to `cap` bases a cluster. Returns
    /// `(bases, reads)` per cluster, largest first.
    fn clusters(&self, lens: &[u32], cap: u64) -> Vec<(u64, Vec<u32>)> {
        fn find(parent: &mut [u32], mut x: u32) -> u32 {
            while parent[x as usize] != x {
                parent[x as usize] = parent[parent[x as usize] as usize];
                x = parent[x as usize];
            }
            x
        }
        let mut order: Vec<Edge> = self.edges.clone();
        order.par_sort_unstable_by(|x, y| y.weight.cmp(&x.weight).then(x.cmp(y)));
        let mut parent: Vec<u32> = (0..lens.len() as u32).collect();
        let mut size: Vec<u64> = lens.iter().map(|&l| u64::from(l)).collect();
        for e in order {
            let (p, q) = (find(&mut parent, e.a), find(&mut parent, e.b));
            let sum = size[p as usize] + size[q as usize];
            if p == q || sum > cap {
                continue;
            }
            let (p, q) = if size[p as usize] >= size[q as usize] {
                (p, q)
            } else {
                (q, p)
            };
            parent[q as usize] = p;
            size[p as usize] = sum;
        }
        let mut by_root: Vec<(u32, u32)> = (0..lens.len() as u32)
            .map(|r| (find(&mut parent, r), r))
            .collect();
        by_root.par_sort_unstable();
        let mut clusters: Vec<(u64, Vec<u32>)> = by_root
            .chunk_by(|x, y| x.0 == y.0)
            .map(|c| (size[c[0].0 as usize], c.iter().map(|x| x.1).collect()))
            .collect();
        clusters.par_sort_unstable_by(|x, y| y.0.cmp(&x.0).then(x.1[0].cmp(&y.1[0])));
        clusters
    }
}

const UNPLACED: u32 = u32::MAX;

/// Reads being assigned to blocks.
struct Packing<'a> {
    lens: &'a [u32],
    graph: &'a Graph,
    block: Vec<u32>,
    fill: Vec<u64>,
    budget: u64,
    /// Overlap weight between the reads being placed and each block; nonzero only
    /// at `touched`.
    affinity: Vec<u64>,
    touched: Vec<u32>,
}

impl Packing<'_> {
    fn weigh(&mut self, reads: &[u32]) {
        for b in self.touched.drain(..) {
            self.affinity[b as usize] = 0;
        }
        for &r in reads {
            for &(o, w) in self.graph.neighbours(r) {
                let b = self.block[o as usize];
                if b != UNPLACED {
                    if self.affinity[b as usize] == 0 {
                        self.touched.push(b);
                    }
                    self.affinity[b as usize] += u64::from(w);
                }
            }
        }
    }

    /// The block with room for `size` more bases that overlaps the weighed reads
    /// most, or else the emptiest one with room.
    fn best_with_room(&self, size: u64) -> Option<usize> {
        (0..self.fill.len())
            .filter(|&b| self.fill[b] + size <= self.budget)
            .max_by_key(|&b| {
                use std::cmp::Reverse;
                (self.affinity[b], Reverse(self.fill[b]), Reverse(b))
            })
    }

    fn put(&mut self, reads: &[u32], size: u64, b: usize) {
        for &r in reads {
            self.block[r as usize] = b as u32;
        }
        self.fill[b] += size;
    }

    fn place_clusters(&mut self, cap: u64) {
        for (size, reads) in self.graph.clusters(self.lens, cap) {
            self.weigh(&reads);
            if let Some(b) = self.best_with_room(size) {
                self.put(&reads, size, b);
                continue;
            }
            // No block has room for all of it: read by read.
            for r in reads {
                let size = u64::from(self.lens[r as usize]);
                self.weigh(&[r]);
                let emptiest = || (0..self.fill.len()).min_by_key(|&b| self.fill[b]);
                let b = self.best_with_room(size).or_else(emptiest);
                self.put(&[r], size, b.unwrap_or(0));
            }
        }
    }

    fn refine(&mut self) {
        for _ in 0..REFINE_PASSES {
            let mut moved = false;
            for r in 0..self.lens.len() as u32 {
                self.weigh(&[r]);
                let from = self.block[r as usize] as usize;
                let size = u64::from(self.lens[r as usize]);
                let to = self
                    .touched
                    .iter()
                    .map(|&b| b as usize)
                    .filter(|&b| {
                        self.affinity[b] > self.affinity[from] && self.fill[b] + size <= self.budget
                    })
                    .max_by_key(|&b| (self.affinity[b], std::cmp::Reverse(b)));
                if let Some(to) = to {
                    self.fill[from] -= size;
                    self.put(&[r], size, to);
                    moved = true;
                }
            }
            if !moved {
                break;
            }
        }
    }

    /// Share of the overlap weight that joins two reads of one block.
    fn kept_percent(&self) -> u64 {
        let (mut kept, mut all) = (0u64, 0u64);
        for e in &self.graph.edges {
            all += u64::from(e.weight);
            if self.block[e.a as usize] == self.block[e.b as usize] {
                kept += u64::from(e.weight);
            }
        }
        kept * 100 / all.max(1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `n` reads from each of `genomes`, dealt out in turn, every other one reversed.
    fn dealt(genomes: usize, n: usize, len: usize) -> Vec<Vec<u8>> {
        let mut x = 7u64;
        let mut next = move |m: usize| {
            x = mix64(x);
            (x % m as u64) as usize
        };
        let g: Vec<Vec<u8>> = (0..genomes)
            .map(|_| (0..10_000).map(|_| b"ACGT"[next(4)]).collect())
            .collect();
        (0..n * genomes)
            .map(|i| {
                let at = next(10_000 - len);
                let r = &g[i % genomes][at..at + len];
                if (i / genomes).is_multiple_of(2) {
                    r.to_vec()
                } else {
                    fqxv_dna::revcomp(r)
                }
            })
            .collect()
    }

    fn sketch(reads: &[Vec<u8>], batch: usize, max: usize) -> Sketch {
        let mut s = Sketch::with_capacity_limit(max);
        let refs: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
        for c in refs.chunks(batch) {
            s.extend(c);
        }
        s
    }

    #[test]
    fn reads_of_one_genome_share_blocks() {
        let reads = dealt(4, 30, 4_000);
        let lens = vec![4_000u32; reads.len()];
        let budget = 30 * 4_000 + 20_000;
        let blocks = sketch(&reads, 1_000, MAX_ENTRIES)
            .into_blocks(&lens, budget)
            .expect("several blocks of overlapping reads");
        assert_eq!(blocks.iter().map(Vec::len).sum::<usize>(), reads.len());
        for b in &blocks {
            assert!(b.len() as u64 * 4_000 <= budget);
            assert!(b.is_sorted());
            assert!(b.iter().all(|r| r % 4 == b[0] % 4), "{b:?}");
        }
    }

    #[test]
    fn batching_does_not_change_the_result() {
        let reads = dealt(3, 40, 3_000);
        let lens = vec![3_000u32; reads.len()];
        let run = |batch| sketch(&reads, batch, 2_000).into_blocks(&lens, 150_000);
        let whole = run(1_000);
        assert!(whole.is_some());
        assert_eq!(whole, run(1));
        assert_eq!(whole, run(7));
    }

    #[test]
    fn nothing_to_gain_is_none() {
        let reads = dealt(1, 10, 2_000);
        let lens = vec![2_000u32; 10];
        assert!(
            sketch(&reads, 10, MAX_ENTRIES)
                .into_blocks(&lens, 1 << 20)
                .is_none(),
            "one block"
        );
        let unrelated = dealt(40, 1, 2_000);
        let lens = vec![2_000u32; 40];
        assert!(
            sketch(&unrelated, 10, MAX_ENTRIES)
                .into_blocks(&lens, 20_000)
                .is_none(),
            "no overlaps"
        );
    }
}
