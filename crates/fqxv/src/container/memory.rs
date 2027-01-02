//! How many long-read blocks may be in memory at once.
//!
//! A block of long reads needs up to a few gigabytes while it is coded: its reads, the
//! indexes of the sequence codecs, and a quality model of up to 500 MiB, of which every
//! parallel segment takes a copy. One block a thread is therefore more than many
//! machines have, and one copy a thread is more than is worth having.
//!
//! Two limits follow. Whole blocks in flight are limited by the memory available,
//! because blocks already wait for each other in order. Copies of the quality model come
//! out of a [`fqxv_fqzcomp::CopyRoom`] that the whole pool shares, of a size that does
//! not grow with the threads. Neither has a task wait for memory inside the pool, where
//! it could wait for a task it is keeping from running: a block always has one copy,
//! and one that finds no more room codes its segments one after another.
//!
//! The limits decide when a block and its segments are coded, never how, so the output
//! does not depend on them.

use super::*;
use std::path::Path;

/// Memory for copies of quality models when no budget is asked for, in bytes: a little
/// over 32 copies of the largest model, so that up to 32 threads are not held back.
/// More threads get no more.
///
/// A copy counts at its full size, which it reaches only if every context occurs. Those
/// of real reads take about half of that.
const DEFAULT_COPY_ROOM: u64 = 16 << 30;

/// The share of a budget that may go to copies of quality models.
const COPY_SHARE: u64 = 2;

/// Memory one block and its copies of the quality model take, in bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct BlockCost {
    /// Everything but the copies.
    block: u64,
    /// One copy of the quality model.
    copy: u64,
    /// Copies the block can use at once, given enough threads and room.
    copies: u64,
}

impl BlockCost {
    /// What coding a block of long reads takes, or `None` for short reads, whose blocks
    /// are not limited.
    ///
    /// Two bytes a base are the reads. The other term is the sequence candidates, which
    /// are coded one after another: six bytes a base for the indexes of the overlap
    /// codecs, or the hashed order-k table where that is larger. The graph coder runs
    /// beside those, with its table, its lanes' models and two bytes a base.
    pub(crate) fn to_encode(block: &RawBlock, params: &Params, platform: Platform) -> Option<Self> {
        if !is_long_read(&block.lens) {
            return None;
        }
        let bases = block.seq.len() as u64;
        let hashed = match params.seq_hash_bits {
            0 => 0,
            bits => 12 * bases.min(1 << bits.min(32)),
        };
        let graph = if graph_wanted(platform, params) {
            2 * bases + fqxv_seq::graphcm::model_bytes(block.seq.len())
        } else {
            0
        };
        let mut seen = [false; 256];
        block.qual.iter().for_each(|&q| seen[usize::from(q)] = true);
        let copy = fqxv_fqzcomp::long_read_model_bytes(seen.iter().filter(|&&s| s).count());
        let segments = quality_chunking_for(params, platform, block.qual.len())
            .map_or(0, |c| c.segments.saturating_sub(1) as u64);
        Some(BlockCost::new(
            2 * bases + hashed.max(6 * bases) + graph,
            copy,
            segments,
        ))
    }

    /// A block that takes `data` bytes and a model of `model` bytes, with `segments`
    /// parallel segments that each code on a copy of the model.
    fn new(data: u64, model: u64, segments: u64) -> Self {
        BlockCost {
            block: data + model,
            copy: model,
            copies: segments,
        }
    }

    /// What decoding a block takes, from its payload. `None` if its quality stream is
    /// not a long-read one, or cannot be parsed: decoding then reports the damage.
    ///
    /// Five bytes a base cover the sequence, its codec's index, the qualities and the
    /// text made of them.
    fn to_decode(payload: &[u8]) -> Option<Self> {
        let [_, seq, qual] = payload_stream_locs(payload, 0).ok()?;
        let at = usize::try_from(qual.offset).ok()? - FRAME_HEAD_LEN;
        let m = fqxv_fqzcomp::decode_memory(payload.get(at..at + qual.len as usize)?)?;
        let seq_at = usize::try_from(seq.offset).ok()? - FRAME_HEAD_LEN;
        // The other sequence decoders stay within what the block takes anyway.
        let graph = match payload.get(seq_at) {
            Some(&SEQ_METHOD_GRAPH) => m.bases as u64 + fqxv_seq::graphcm::model_bytes(m.bases),
            _ => 0,
        };
        Some(BlockCost::new(
            payload.len() as u64 + 5 * m.bases as u64 + graph,
            m.model,
            m.copies as u64,
        ))
    }

    /// The size of a copy of the quality model.
    pub(crate) fn model(&self) -> u64 {
        self.copy
    }

    /// What `n` such blocks take at once on `threads` threads, with `room` bytes for
    /// copies of the model.
    pub(crate) fn total(&self, n: usize, threads: usize, room: u64) -> u64 {
        let n = n as u64;
        // A block has one copy even where there is no room.
        let copies = (n * self.copies)
            .min(threads as u64)
            .min(room / self.copy.max(1))
            .max(n * self.copies.min(1));
        n * self.block + copies * self.copy
    }

    /// The most blocks, from 1 to `max`, that stay within `budget` on `threads` threads.
    fn blocks_within(&self, budget: u64, room: u64, max: usize, threads: usize) -> usize {
        let fits = |n: usize| self.total(n, threads, room) <= budget;
        (1..=max).rev().find(|&n| fits(n)).unwrap_or(1)
    }
}

/// The memory blocks of long reads may take.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Budget {
    /// `None` for no limit.
    total: Option<u64>,
    /// How much of it copies of quality models may take.
    room: u64,
}

impl Budget {
    pub(crate) const UNLIMITED: Budget = Budget {
        total: None,
        room: u64::MAX,
    };

    /// `asked`, or else three quarters of what the process can still get. The rest is
    /// for what is not counted per block, and for costs above the estimate.
    pub(crate) fn new(asked: Option<u64>) -> Self {
        Budget::of(asked, || available(Path::new("/")))
    }

    /// [`Budget::new`], with `available` to say what the process can still get.
    fn of(asked: Option<u64>, available: impl FnOnce() -> Option<u64>) -> Self {
        let total = asked.or_else(|| Some(available()? / 4 * 3));
        let share = total.map(|t| t / COPY_SHARE);
        Budget {
            total,
            // A budget that is asked for says how much the copies may take, too.
            room: match (asked, share) {
                (Some(_), Some(share)) => share,
                (_, share) => share.map_or(DEFAULT_COPY_ROOM, |s| s.min(DEFAULT_COPY_ROOM)),
            },
        }
    }

    /// Memory for the copies of quality models that the threads of a pool share.
    pub(crate) fn copy_room(self) -> u64 {
        self.room
    }

    /// Divide the budget between two jobs that would take `first` and `second` bytes at
    /// their widest, or `None` if they do not both fit and have to run one after the
    /// other. What is left over goes to the second.
    ///
    /// `None` too where there is no limit, which means that what is available is not
    /// known.
    pub(crate) fn share(self, first: u64, second: u64) -> Option<(u64, u64)> {
        let budget = self.total?;
        (first.checked_add(second)? <= budget).then(|| (first, budget - first))
    }

    /// Set `bytes` aside for something else.
    pub(crate) fn less(self, bytes: u64) -> Self {
        Budget {
            total: self.total.map(|b| b.saturating_sub(bytes)),
            ..self
        }
    }

    /// How many blocks like the one that costs `cost` to have in memory: `max` if they
    /// fit, and never none.
    pub(crate) fn blocks(self, cost: Option<BlockCost>, max: usize, threads: usize) -> usize {
        let max = max.max(1);
        let (Some(budget), Some(cost)) = (self.total, cost) else {
            return max;
        };
        let n = cost.blocks_within(budget, self.room, max, threads);
        if n < max {
            tracing::debug!(
                blocks = n,
                of = max,
                budget,
                "memory limits the blocks in flight"
            );
        }
        n
    }

    /// Whether there is a limit to stay within.
    pub(crate) fn is_limited(self) -> bool {
        self.total.is_some()
    }

    /// [`Budget::blocks`] for a block about to be decoded, from its payload, opened if
    /// the archive is encrypted.
    pub(crate) fn blocks_to_decode(self, payload: &[u8], max: usize, threads: usize) -> usize {
        match self.total {
            Some(_) => self.blocks(BlockCost::to_decode(payload), max, threads),
            None => max,
        }
    }
}

/// Memory this process can still take: what the machine has available, or what its
/// control groups allow if that is less. `None` where neither can be read, which is
/// everywhere but Linux.
///
/// `root` is `/`, except in tests.
fn available(root: &Path) -> Option<u64> {
    let read = |path: &str| std::fs::read_to_string(root.join(path)).ok();
    let kib = |text: &str, key: &str| -> Option<u64> {
        let line = text.lines().find_map(|l| l.strip_prefix(key))?;
        let n: u64 = line.split_whitespace().next()?.parse().ok()?;
        Some(n * 1024)
    };
    let machine = kib(&read("proc/meminfo")?, "MemAvailable:")?;
    let resident = read("proc/self/status").and_then(|s| kib(&s, "VmRSS:"));
    let groups = read("proc/self/cgroup").unwrap_or_default();
    let limit = groups
        .lines()
        .filter_map(|line| {
            // `id:controllers:path`; version 2 has one line, without controllers.
            let mut fields = line.splitn(3, ':').skip(1);
            let (controllers, path) = (fields.next()?, fields.next()?);
            let (mount, file) = if controllers.is_empty() {
                ("sys/fs/cgroup", "memory.max")
            } else if controllers.split(',').any(|c| c == "memory") {
                ("sys/fs/cgroup/memory", "memory.limit_in_bytes")
            } else {
                return None;
            };
            // Every group up to the root applies. In a container the path may not
            // exist, and the root is the container's own group.
            Path::new(path.trim_start_matches('/'))
                .ancestors()
                .filter_map(|dir| {
                    let text =
                        std::fs::read_to_string(root.join(mount).join(dir).join(file)).ok()?;
                    // "max" is no limit.
                    text.trim().parse::<u64>().ok()
                })
                .min()
        })
        .min();
    Some(match limit {
        Some(limit) => machine.min(limit.saturating_sub(resident.unwrap_or(0))),
        None => machine,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const GIB: u64 = 1 << 30;

    fn of(asked: u64) -> Budget {
        Budget::new(Some(asked))
    }

    #[test]
    fn a_budget_is_shared_only_when_both_jobs_fit() {
        assert_eq!(of(10).share(4, 6), Some((4, 6)));
        assert_eq!(of(20).share(4, 6), Some((4, 16)));
        assert_eq!(of(9).share(4, 6), None);
        assert_eq!(of(9).share(u64::MAX, 6), None);
        // Nothing is known about the memory.
        assert_eq!(Budget::UNLIMITED.share(4, 6), None);
    }

    #[test]
    fn budget_bounds_blocks_and_their_copies() {
        let cost = BlockCost {
            block: GIB,
            copy: GIB / 2,
            copies: 7,
        };
        let any = u64::MAX;
        // Two blocks have 14 copies, more than eight threads can use at once.
        assert_eq!(cost.blocks_within(6 * GIB, any, 32, 8), 2);
        assert_eq!(cost.blocks_within(6 * GIB, any, 32, 32), 1);
        assert_eq!(cost.blocks_within(9 * GIB, any, 32, 32), 2);
        // 32 blocks and 32 copies need 48 GiB.
        assert_eq!(cost.blocks_within(48 * GIB, any, 32, 32), 32);
        assert_eq!(cost.blocks_within(48 * GIB - 1, any, 32, 32), 31);
        // With room for eight copies, the threads no longer count.
        assert_eq!(cost.total(4, 32, 4 * GIB), 8 * GIB);
        assert_eq!(cost.total(4, 256, 4 * GIB), 8 * GIB);
        // A block's own copy is there with no room at all.
        assert_eq!(cost.total(4, 32, 0), 6 * GIB);
        // One block always goes ahead.
        assert_eq!(cost.blocks_within(0, any, 32, 32), 1);
        assert_eq!(of(0).blocks(Some(cost), 0, 0), 1);
        // No budget or no cost: no limit.
        assert_eq!(Budget::UNLIMITED.blocks(Some(cost), 9, 8), 9);
        assert_eq!(of(0).blocks(None, 9, 8), 9);
    }

    #[test]
    fn chunk_budget_derivation() {
        // A block with parallel segments always has one copy; a serial one has none.
        let parallel = BlockCost::new(100, 10, 7);
        assert_eq!(parallel.total(2, 32, 0), 2 * 110 + 2 * 10);
        assert_eq!(parallel.total(2, 32, 50), 2 * 110 + 5 * 10);
        assert_eq!(parallel.total(2, 4, 1000), 2 * 110 + 4 * 10);
        assert_eq!(BlockCost::new(100, 10, 0).total(2, 32, 1000), 2 * 110);

        // By default the room does not grow with the machine.
        let room = |asked, available| Budget::of(asked, || available).copy_room();
        assert_eq!(room(None, Some(100 * GIB)), DEFAULT_COPY_ROOM);
        assert_eq!(room(None, Some(1000 * GIB)), DEFAULT_COPY_ROOM);
        assert_eq!(room(None, None), DEFAULT_COPY_ROOM);
        // A small machine, or control group, gets less.
        assert_eq!(room(None, Some(8 * GIB)), 8 * GIB / 4 * 3 / 2);
        let group = Root::new(
            "derive",
            &[
                MEMINFO,
                STATUS,
                ("proc/self/cgroup", "0::/job\n"),
                ("sys/fs/cgroup/job/memory.max", "12884901888\n"),
            ],
        );
        assert_eq!(
            room(None, available(&group.0)),
            (12 * GIB - (1 << 20)) / 4 * 3 / 2
        );
        // Asking for a budget sets the room with it.
        assert_eq!(room(Some(64 * GIB), Some(8 * GIB)), 32 * GIB);
        assert_eq!(room(Some(0), None), 0);
    }

    /// A directory standing in for `/`, removed when dropped.
    struct Root(std::path::PathBuf);

    impl Root {
        fn new(name: &str, files: &[(&str, &str)]) -> Self {
            let dir = std::env::temp_dir().join(format!("fqxv-mem-{}-{name}", std::process::id()));
            for (path, text) in files {
                let path = dir.join(path);
                std::fs::create_dir_all(path.parent().unwrap()).unwrap();
                std::fs::write(path, text).unwrap();
            }
            Root(dir)
        }
    }

    impl Drop for Root {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    const MEMINFO: (&str, &str) = (
        "proc/meminfo",
        "MemTotal:       64000000 kB\nMemAvailable:   50000000 kB\n",
    );
    const STATUS: (&str, &str) = ("proc/self/status", "Name:\tfqxv\nVmRSS:\t    1024 kB\n");

    #[test]
    fn available_memory_heeds_every_control_group() {
        let at = |name, files: &[(&str, &str)]| available(&Root::new(name, files).0);
        assert_eq!(at("none", &[]), None);
        assert_eq!(at("machine", &[MEMINFO]), Some(50_000_000 * 1024));

        let v2 = ("proc/self/cgroup", "0::/slurm/job_1/step_0\n");
        let max = ("sys/fs/cgroup/slurm/job_1/step_0/memory.max", "max\n");
        let job = ("sys/fs/cgroup/slurm/job_1/memory.max", "12884901888\n");
        assert_eq!(
            at("v2", &[MEMINFO, STATUS, v2, max, job]),
            Some(12 * GIB - (1 << 20))
        );
        assert_eq!(
            at("v2-max", &[MEMINFO, STATUS, v2, max]),
            Some(50_000_000 * 1024)
        );

        // Version 1, in a container that does not see its own path.
        let v1 = (
            "proc/self/cgroup",
            "5:cpu,cpuacct:/x\n4:memory:/docker/abc\n0::/\n",
        );
        let own = ("sys/fs/cgroup/memory/memory.limit_in_bytes", "4294967296\n");
        assert_eq!(
            at("v1", &[MEMINFO, STATUS, v1, own]),
            Some(4 * GIB - (1 << 20))
        );
        // The version 1 way of saying "no limit".
        let open = (own.0, "9223372036854771712\n");
        assert_eq!(
            at("v1-open", &[MEMINFO, STATUS, v1, open]),
            Some(50_000_000 * 1024)
        );
    }
}
