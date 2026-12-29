//! How many long-read blocks may be in memory at once.
//!
//! A block of long reads needs up to a few gigabytes while it is coded: its reads, the
//! indexes of the sequence codecs, and a quality model of up to 500 MiB, of which every
//! parallel segment takes a copy. One block a thread is therefore more than many
//! machines have. The limit here is on whole blocks, because that bounds the model
//! copies too (a block has at most `segments - 1` of them) and because blocks already
//! wait for each other in order: no task ever waits for memory inside the pool, where
//! it could wait for a task it is keeping from running.
//!
//! The limit decides when a block is coded, never how, so the output does not depend
//! on it. With enough memory it does nothing.

use super::*;
use std::path::Path;

/// Memory one block and its copies of the quality model take, in bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct BlockCost {
    /// Everything but the copies.
    block: u64,
    /// One copy of the quality model.
    copy: u64,
    /// Copies the block can use at once, given enough threads.
    copies: u64,
}

impl BlockCost {
    /// What coding a block of long reads takes, or `None` for short reads, whose blocks
    /// are not limited.
    ///
    /// Two bytes a base are the reads. The other term is the sequence candidates, which
    /// are coded one after another: six bytes a base for the indexes of the overlap
    /// codecs, or the hashed order-k table where that is larger.
    pub(crate) fn to_encode(block: &RawBlock, params: &Params, platform: Platform) -> Option<Self> {
        if !is_long_read(&block.lens) {
            return None;
        }
        let bases = block.seq.len() as u64;
        let hashed = match params.seq_hash_bits {
            0 => 0,
            bits => 12 * bases.min(1 << bits.min(32)),
        };
        let mut seen = [false; 256];
        block.qual.iter().for_each(|&q| seen[usize::from(q)] = true);
        let copy = fqxv_fqzcomp::long_read_model_bytes(seen.iter().filter(|&&s| s).count());
        Some(BlockCost {
            block: 2 * bases + hashed.max(6 * bases) + copy,
            copy,
            copies: resolve_quality_chunking(params, platform)
                .map_or(0, |c| c.segments.saturating_sub(1) as u64),
        })
    }

    /// What decoding a block takes, from its payload. `None` if its quality stream is
    /// not a long-read one, or cannot be parsed: decoding then reports the damage.
    ///
    /// Five bytes a base cover the sequence, its codec's index, the qualities and the
    /// text made of them.
    fn to_decode(payload: &[u8]) -> Option<Self> {
        let [.., qual] = payload_stream_locs(payload, 0).ok()?;
        let at = usize::try_from(qual.offset).ok()? - FRAME_HEAD_LEN;
        let m = fqxv_fqzcomp::decode_memory(payload.get(at..at + qual.len as usize)?)?;
        Some(BlockCost {
            block: payload.len() as u64 + 5 * m.bases as u64 + m.model,
            copy: m.model,
            copies: m.copies as u64,
        })
    }

    /// What `n` such blocks take at once on `threads` threads.
    pub(crate) fn total(&self, n: usize, threads: usize) -> u64 {
        let copies = (n as u64 * self.copies).min(threads as u64);
        n as u64 * self.block + copies * self.copy
    }

    /// The most blocks, from 1 to `max`, that stay within `budget` on `threads` threads.
    fn blocks_within(&self, budget: u64, max: usize, threads: usize) -> usize {
        let fits = |n: usize| self.total(n, threads) <= budget;
        (1..=max).rev().find(|&n| fits(n)).unwrap_or(1)
    }
}

/// The memory blocks of long reads may take, or `None` for no limit.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Budget(Option<u64>);

impl Budget {
    pub(crate) const UNLIMITED: Budget = Budget(None);

    /// `asked`, or else three quarters of what the process can still get. The rest is
    /// for what is not counted per block, and for costs above the estimate.
    pub(crate) fn new(asked: Option<u64>) -> Self {
        Budget(asked.or_else(|| Some(available(Path::new("/"))? / 4 * 3)))
    }

    /// Divide the budget between two jobs that would take `first` and `second` bytes at
    /// their widest, or `None` if they do not both fit and have to run one after the
    /// other. What is left over goes to the second.
    ///
    /// `None` too where there is no limit, which means that what is available is not
    /// known.
    pub(crate) fn share(self, first: u64, second: u64) -> Option<(u64, u64)> {
        let budget = self.0?;
        (first.checked_add(second)? <= budget).then(|| (first, budget - first))
    }

    /// Set `bytes` aside for something else.
    pub(crate) fn less(self, bytes: u64) -> Self {
        Budget(self.0.map(|b| b.saturating_sub(bytes)))
    }

    /// How many blocks like the one that costs `cost` to have in memory: `max` if they
    /// fit, and never none.
    pub(crate) fn blocks(self, cost: Option<BlockCost>, max: usize, threads: usize) -> usize {
        let max = max.max(1);
        let (Some(budget), Some(cost)) = (self.0, cost) else {
            return max;
        };
        let n = cost.blocks_within(budget, max, threads);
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

    /// [`Budget::blocks`] for a block about to be decoded.
    pub(crate) fn blocks_to_decode(self, payload: &[u8], max: usize, threads: usize) -> usize {
        match self.0 {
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

    #[test]
    fn a_budget_is_shared_only_when_both_jobs_fit() {
        assert_eq!(Budget(Some(10)).share(4, 6), Some((4, 6)));
        assert_eq!(Budget(Some(20)).share(4, 6), Some((4, 16)));
        assert_eq!(Budget(Some(9)).share(4, 6), None);
        assert_eq!(Budget(Some(9)).share(u64::MAX, 6), None);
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
        // Two blocks have 14 copies, more than eight threads can use at once.
        assert_eq!(cost.blocks_within(6 * GIB, 32, 8), 2);
        assert_eq!(cost.blocks_within(6 * GIB, 32, 32), 1);
        assert_eq!(cost.blocks_within(9 * GIB, 32, 32), 2);
        // 32 blocks and 32 copies need 48 GiB.
        assert_eq!(cost.blocks_within(48 * GIB, 32, 32), 32);
        assert_eq!(cost.blocks_within(48 * GIB - 1, 32, 32), 31);
        // One block always goes ahead.
        assert_eq!(cost.blocks_within(0, 32, 32), 1);
        assert_eq!(Budget(Some(0)).blocks(Some(cost), 0, 0), 1);
        // No budget or no cost: no limit.
        assert_eq!(Budget::UNLIMITED.blocks(Some(cost), 9, 8), 9);
        assert_eq!(Budget(Some(0)).blocks(None, 9, 8), 9);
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
