//! How many copies of a long-read quality model are alive at once.
//!
//! The parallel segments of a block each start from a copy of the model the first
//! segment trained, of up to about 500 MiB. A thread pool may be given a [`CopyRoom`],
//! which bounds the memory all the copies made on its threads take together, however
//! many threads and blocks there are.
//!
//! A block always has one copy, room or not, so that it never waits for another block.
//! That copy counts against the room like any other. The room decides how many segments
//! are coded at once, never how one is coded, so the bytes do not depend on it.

use std::cell::RefCell;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, PoisonError};

/// Memory, in bytes, for copies of a long-read quality model.
#[derive(Debug)]
pub struct CopyRoom {
    size: u64,
    /// What the copies alive take, which the one each block always has may push past
    /// `size`.
    used: AtomicU64,
}

thread_local! {
    static ROOM: RefCell<Option<Arc<CopyRoom>>> = const { RefCell::new(None) };
}

impl CopyRoom {
    /// Room for `bytes` of copies.
    #[must_use]
    pub fn new(bytes: u64) -> Arc<Self> {
        Arc::new(CopyRoom {
            size: bytes,
            used: AtomicU64::new(0),
        })
    }

    /// Bound the copies made on this thread by this room, which other threads may share.
    /// For the start handler of a thread pool. A thread without a room is not bounded.
    pub fn install(self: Arc<Self>) {
        ROOM.set(Some(self));
    }

    /// Whether [`CopyRoom::take`] of `bytes` could succeed now.
    fn has(&self, bytes: u64) -> bool {
        self.used.load(Ordering::Relaxed).saturating_add(bytes) <= self.size
    }

    /// Take `bytes` of the room, if that much is left.
    fn take(&self, bytes: u64) -> Option<Taken<'_>> {
        let mut used = self.used.load(Ordering::Relaxed);
        loop {
            let more = used.checked_add(bytes).filter(|&m| m <= self.size)?;
            match self
                .used
                .compare_exchange_weak(used, more, Ordering::Relaxed, Ordering::Relaxed)
            {
                Ok(_) => return Some(Taken(self, bytes)),
                Err(now) => used = now,
            }
        }
    }

    /// Take `bytes` whether or not they are left.
    fn hold(&self, bytes: u64) -> Taken<'_> {
        self.used.fetch_add(bytes, Ordering::Relaxed);
        Taken(self, bytes)
    }
}

/// Room taken, given back when dropped.
struct Taken<'a>(&'a CopyRoom, u64);

impl Drop for Taken<'_> {
    fn drop(&mut self) {
        self.0.used.fetch_sub(self.1, Ordering::Relaxed);
    }
}

/// What the lanes of one [`from_snapshot`] share.
struct Lanes<'a, M, J, R, F> {
    snapshot: &'a M,
    bytes: u64,
    room: Option<Arc<CopyRoom>>,
    run: F,
    jobs: Mutex<std::iter::Enumerate<std::vec::IntoIter<J>>>,
    /// Jobs no lane has taken yet.
    waiting: AtomicUsize,
    /// Whether another lane has been offered to the pool and has not started.
    offered: AtomicBool,
    done: Mutex<Vec<(usize, R)>>,
}

/// Run `run` on every job, each with its own copy of `snapshot`, and return the results
/// in the order of the jobs. Jobs run in parallel on the current pool, as many at once
/// as its threads and its [`CopyRoom`] allow, and never fewer than one. `bytes` is the
/// size of a copy.
///
/// Room that another block gives back is picked up when a lane takes its next job, or
/// sooner if `run` calls the function it is given from time to time.
pub(crate) fn from_snapshot<M, J, R>(
    snapshot: &M,
    bytes: u64,
    jobs: Vec<J>,
    run: impl Fn(&mut M, J, &dyn Fn()) -> R + Sync,
) -> Vec<R>
where
    M: Clone + Sync,
    J: Send,
    R: Send,
{
    let n = jobs.len();
    let lanes = Lanes {
        snapshot,
        bytes,
        room: ROOM.with_borrow(Clone::clone),
        run,
        waiting: AtomicUsize::new(n),
        offered: AtomicBool::new(false),
        jobs: Mutex::new(jobs.into_iter().enumerate()),
        done: Mutex::new(Vec::with_capacity(n)),
    };
    {
        // The first lane, whose copy is made whether or not there is room.
        let _held = lanes.room.as_ref().filter(|_| n > 0).map(|r| r.hold(bytes));
        rayon::scope(|scope| lane(scope, &lanes));
    }
    let mut done = lanes
        .done
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner);
    done.sort_unstable_by_key(|&(i, _)| i);
    done.into_iter().map(|(_, r)| r).collect()
}

/// Offer the pool another lane if jobs are waiting and there is room for its copy.
fn offer<'s, M, J, R, F>(scope: &rayon::Scope<'s>, lanes: &'s Lanes<'_, M, J, R, F>)
where
    M: Clone + Sync,
    J: Send,
    R: Send,
    F: Fn(&mut M, J, &dyn Fn()) -> R + Sync,
{
    let room = |r: &Arc<CopyRoom>| r.has(lanes.bytes);
    if lanes.waiting.load(Ordering::Relaxed) == 0
        || !lanes.room.as_ref().is_none_or(room)
        || lanes.offered.swap(true, Ordering::Relaxed)
    {
        return;
    }
    scope.spawn(move |scope| {
        lanes.offered.store(false, Ordering::Relaxed);
        match &lanes.room {
            Some(room) => {
                if let Some(_taken) = room.take(lanes.bytes) {
                    lane(scope, lanes);
                }
            }
            None => lane(scope, lanes),
        }
    });
}

/// Take jobs until none is left.
fn lane<'s, M, J, R, F>(scope: &rayon::Scope<'s>, lanes: &'s Lanes<'_, M, J, R, F>)
where
    M: Clone + Sync,
    J: Send,
    R: Send,
    F: Fn(&mut M, J, &dyn Fn()) -> R + Sync,
{
    loop {
        let job = {
            let mut jobs = lanes.jobs.lock().unwrap_or_else(PoisonError::into_inner);
            let job = jobs.next();
            lanes.waiting.store(jobs.len(), Ordering::Relaxed);
            job
        };
        let Some((i, job)) = job else { return };
        offer(scope, lanes);
        let mut copy = lanes.snapshot.clone();
        let result = (lanes.run)(&mut copy, job, &|| offer(scope, lanes));
        lanes
            .done
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .push((i, result));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicUsize;

    /// Counts how many of it are alive.
    struct Counted<'a>(&'a AtomicUsize, &'a AtomicUsize);

    impl Clone for Counted<'_> {
        fn clone(&self) -> Self {
            let alive = self.0.fetch_add(1, Ordering::SeqCst) + 1;
            self.1.fetch_max(alive, Ordering::SeqCst);
            Counted(self.0, self.1)
        }
    }

    impl Drop for Counted<'_> {
        fn drop(&mut self) {
            self.0.fetch_sub(1, Ordering::SeqCst);
        }
    }

    #[test]
    fn a_block_has_one_copy_without_room() {
        let room = CopyRoom::new(0);
        assert!(room.take(1).is_none());
        let held = room.hold(5);
        assert!(!room.has(1) && room.take(1).is_none());
        drop(held);
        assert_eq!(room.used.load(Ordering::SeqCst), 0);
    }

    #[test]
    fn room_bounds_the_copies_of_all_blocks() {
        const BLOCKS: usize = 4;
        for copies in [0u64, 1, BLOCKS as u64 + 3] {
            let room = CopyRoom::new(copies * 10 + 9);
            let at_start = Arc::clone(&room);
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(8)
                .start_handler(move |_| Arc::clone(&at_start).install())
                .build()
                .unwrap();
            let (alive, most) = (AtomicUsize::new(0), AtomicUsize::new(0));
            pool.scope(|blocks| {
                for _ in 0..BLOCKS {
                    blocks.spawn(|_| {
                        // Not counted: it is the snapshot, not a copy of it.
                        alive.fetch_add(1, Ordering::SeqCst);
                        let snapshot = Counted(&alive, &most);
                        let jobs: Vec<usize> = (0..16).collect();
                        let got = from_snapshot(&snapshot, 10, jobs, |_, j, between| {
                            between();
                            std::thread::sleep(std::time::Duration::from_millis(1));
                            between();
                            j * 2
                        });
                        assert_eq!(got, (0..16).map(|j| j * 2).collect::<Vec<_>>());
                    });
                }
            });
            // A snapshot for each block, and what there is room for. A block that starts
            // when the room is full adds its own copy to that.
            let bound = 2 * BLOCKS + copies as usize;
            assert!(most.load(Ordering::SeqCst) <= bound, "copies={copies}");
            assert_eq!(room.used.load(Ordering::SeqCst), 0, "given back");
        }
    }
}
