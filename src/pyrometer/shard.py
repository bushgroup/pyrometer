"""Ensemble sharding: one Monte Carlo ensemble split across processes.

The three ensemble kernels -- `mc.simulate`, `sc.run` and the chronological replay
behind `timeseries.chronological_width_report` / `chronological_trace` -- evolve members
that never interact: in `mc.simulate` every member resamples the pool i.i.d.
at every step, in `sc.run` every ion carries its own drive phase and its own
collisions, and in the chronological replay members share only the recorded
velocity sequence. So an ensemble of `n` members is exactly the union of
`n_shards` smaller ensembles run independently, and everything downstream
consumes sums over members, which merge exactly (lab record, task 108).

This module holds what the three kernels share:

* **the shard layout** -- `sizes(n, n_shards)` splits an ensemble as
  `numpy.array_split` does, and shard `k` of a call labelled `label` draws
  everything from `rng.stream(shard_label(label, k))`. The shard count is an
  argument of the call, never a property of the host, so a result reproduces
  from its label and its `n_shards` whatever the worker count;
* **the runner** -- `map_shards(fn, jobs, workers)` runs one job per shard,
  serially by default. Serial is the only safe default: `batch.run_queue`
  and several exploration scripts already run one process per file or per
  condition, and a pool inside a pool worker oversubscribes the machine.
  `workers > 1` spawns a pool for the call, with every BLAS/OpenMP library
  pinned to one thread through the environment it hands the children;
  `workers` may instead be an existing pool (anything with a `.map`), so a
  driver running many sharded calls pays the spawn cost once (`pool()`).

Spawned workers re-import the calling script, so any script that passes
`workers > 1` must call from under an `if __name__ == "__main__":` guard,
exactly as `batch.run_queue` requires.
"""

import contextlib
import os
import signal

import numpy as np

#: Default shard count for a recorded-pool `T_u` (lab record, task 108): the
#: shard-to-shard spread is what the combined error bar is estimated from, so
#: this is also its number of replicates (15 degrees of freedom).
N_SHARDS = 16

#: Windows cannot wait on more than 63 handles at once; `multiprocessing`
#: refuses pools past 61 workers there.
MAX_WORKERS = 61

THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")


def sizes(n, n_shards):
    """Members per shard: `n` split into `n_shards` near-equal parts."""
    n, n_shards = int(n), int(n_shards)
    if n_shards < 1:
        raise ValueError("n_shards must be >= 1, got {}".format(n_shards))
    if n_shards > n:
        raise ValueError("n_shards={} exceeds the ensemble size {}".format(
            n_shards, n))
    return [len(a) for a in np.array_split(np.arange(n), n_shards)]


def shard_label(label, k):
    """The `rng.stream` label shard `k` of a call labelled `label` draws from."""
    return "{}:shard{}".format(label, int(k))


@contextlib.contextmanager
def pinned_threads():
    """Set every BLAS/OpenMP thread variable to 1 for the block, then restore.

    Children inherit the environment at spawn time; numpy is already imported
    by the time a pool initializer runs, too late to pin it from there.
    """
    saved = {k: os.environ.get(k) for k in THREAD_VARS}
    os.environ.update({k: "1" for k in THREAD_VARS})
    try:
        yield
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def _worker_init():
    # Ctrl-C belongs to the parent, which terminates the pool.
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def pool(workers):
    """A spawn pool of `workers` processes, one BLAS thread each.

    Use it as a context manager and pass it as `workers=` to every sharded
    call of a driver, so the pool is spawned once. The caller must be under
    an `if __name__ == "__main__":` guard.
    """
    import multiprocessing as mp
    workers = int(workers)
    if not 1 <= workers <= MAX_WORKERS:
        raise ValueError("workers must be 1..{}, got {}".format(
            MAX_WORKERS, workers))
    with pinned_threads():
        return mp.get_context("spawn").Pool(workers, initializer=_worker_init)


def map_shards(fn, jobs, workers=1):
    """`[fn(job) for job in jobs]`, serially or on a process pool.

    `workers` is `None`/1 (serial, in this process), an int > 1 (a spawn pool
    of that many processes for this call only, capped at `len(jobs)`), or an
    existing pool (anything with `.map`). `fn` must be a module-level
    function so the pool can pickle it. Results come back in job order, so a
    merge never depends on which worker finished first.
    """
    jobs = list(jobs)
    if workers is None or (isinstance(workers, (int, np.integer))
                           and int(workers) <= 1):
        return [fn(j) for j in jobs]
    if hasattr(workers, "map"):
        return list(workers.map(fn, jobs))
    p = pool(min(int(workers), len(jobs)))
    try:
        out = p.map(fn, jobs)
        p.close()
    except BaseException:
        p.terminate()
        raise
    finally:
        p.join()
    return out


__all__ = ["N_SHARDS", "MAX_WORKERS", "THREAD_VARS", "sizes", "shard_label",
           "pinned_threads", "pool", "map_shards"]
