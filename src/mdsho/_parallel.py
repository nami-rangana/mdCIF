"""How many CPU cores mdsho uses, and ordered worker pools.

``n_jobs`` (Python) / ``--jobs`` (CLI) everywhere: None or 0 = every CPU this process may run
on (``os.sched_getaffinity``, so a Slurm job's allocation, not the node's), or the
``MDSHO_JOBS`` environment variable if set; a negative number counts back from that (-1 = all,
-2 = all but one, as in scikit-learn). Results are gathered in task order and no task's result
depends on how the work was split (no reductions across tasks), so the output is the same for
any number of workers.

Worker processes come from joblib's loky backend (joblib ships with scikit-learn): fresh
interpreters, not forks of the caller (which may hold open HDF5/NetCDF files and BLAS thread
pools), that do not re-run the caller's script, so a plain script without an
``if __name__ == "__main__":`` guard works; the workers stay up between calls. Each worker
limits BLAS to one thread, so N workers use N cores.
"""

import os
from concurrent.futures import ThreadPoolExecutor


def available_cpus():
    """CPUs this process may run on (respects Slurm/cgroup CPU sets)."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):          # macOS / Windows
        return max(1, os.cpu_count() or 1)


def resolve_jobs(n_jobs=None):
    """Number of workers for ``n_jobs`` (see the module docstring); at least 1."""
    cpus = available_cpus()
    if n_jobs is None or n_jobs == 0:
        env = os.environ.get("MDSHO_JOBS", "").strip()
        if not env:
            return cpus
        n_jobs = int(env)
        if n_jobs == 0:
            return cpus
    n_jobs = int(n_jobs)
    return max(1, n_jobs if n_jobs > 0 else cpus + 1 + n_jobs)


def process_map(fn, tasks, n_jobs=None):
    """``fn(task)`` for every task, in worker processes; yields the results in task order.

    ``fn`` must be a module-level function (it is pickled by name). With one worker (or
    one task) everything runs here, in this process, with no pool.
    """
    tasks = list(tasks)
    n = min(resolve_jobs(n_jobs), len(tasks))
    if n <= 1:
        for t in tasks:
            yield fn(t)
        return
    from joblib import Parallel, delayed, parallel_config

    with parallel_config(backend="loky", inner_max_num_threads=1):   # read when created
        results = Parallel(n_jobs=n, return_as="generator")(delayed(fn)(t) for t in tasks)
    yield from results


def thread_map(fn, items, n_jobs=None, max_threads=32):
    """``fn(item)`` for every item in up to ``max_threads`` threads, in order (a list).

    For work that waits on the file system (stat, small reads on a network file system): a
    waiting thread releases the GIL, so the threads overlap their waits whatever the number
    of cores; ``n_jobs=1`` runs everything here, one item after the other.
    """
    items = list(items)
    n = 1 if resolve_jobs(n_jobs) == 1 else min(max_threads, len(items))
    if n <= 1:
        return [fn(x) for x in items]
    with ThreadPoolExecutor(max_workers=n) as ex:
        return list(ex.map(fn, items))
