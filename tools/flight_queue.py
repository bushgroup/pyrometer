"""Internal temperature `T_u` for a queue of trajectory files -> one CSV.

    uv run tools/flight_queue.py <file> [more ...] --out summary.csv \\
        --m-da 1060.56 --natoms 150 --clock-us 0 501 [options]
    uv run tools/flight_queue.py <dir> --glob '*.txt.gz' --out summary.csv ...

Every file is one condition, run under the same shared flags: ion mass, atom
count, CLOCK window, ions per file, drive axis. A series that varies any of
them is run as separate invocations (they may share one --out CSV; each row
carries its own parameters). Inputs are SIMION recording exports
(`.txt`/`.txt.gz`) or converted `.parquet` files; nothing is written beside
them.

Files run in parallel, one per worker (`--workers`, default cores - 1). Each
row is appended to --out as its file finishes. Rerunning the same command
skips every file already finished with the same parameters and retries every
file that errored, so an interrupted queue is resumed by running it again.
A file that fails becomes an error row and the queue carries on.

`pyrometer.batch` documents the recipe and every column. N2 only.
Needs the reference checkout under external/ (`uv run tools/bootstrap.py`).
"""

import argparse
import fnmatch
import os
import sys

import pyrometer
from pyrometer import batch


def _sources(paths, pattern):
    out = []
    for p in paths:
        if os.path.isdir(p):
            out += [os.path.join(p, n) for n in sorted(os.listdir(p))
                    if fnmatch.fnmatch(n, pattern)
                    and os.path.isfile(os.path.join(p, n))]
        else:
            out.append(p)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("src", nargs="+",
                    help="trajectory file(s), or a directory to scan")
    ap.add_argument("--glob", default="*.txt.gz",
                    help="filename pattern when a source is a directory "
                         "(default *.txt.gz)")
    ap.add_argument("--out", required=True,
                    help="the summary CSV; appended to, and resumed from, "
                         "if it exists")
    ap.add_argument("--m-da", type=float, required=True,
                    help="ion mass, Da")
    ap.add_argument("--natoms", type=int, required=True,
                    help="atom count, for the heat capacity (3N - 6 modes)")
    ap.add_argument("--clock-us", type=float, nargs=2, required=True,
                    metavar=("LO", "HI"),
                    help="the CLOCK window, half-open [LO, HI) in us of "
                         "flight. Required: it depends on the flight "
                         "programme, and one window must hold one condition")
    ap.add_argument("--n-ions", type=int, default=1,
                    help="ions flown per file (default 1); sets the per-ion "
                         "collision rate the diagnostics use")
    ap.add_argument("--drive-axis", type=int, default=1, choices=(0, 1, 2),
                    help="velocity component the confinement drive acts "
                         "along, 0/1/2 = vx/vy/vz (default 1, the lateral "
                         "in-board axis of this project's workbench)")
    ap.add_argument("--gas", default="n2",
                    help="bath gas; only n2 is accepted")
    ap.add_argument("--workers", type=int, default=None,
                    help="worker processes (default cores - 1)")
    ap.add_argument("--n-ens", type=int, default=batch.N_ENS,
                    help="MC ensemble size (default {}, the worked "
                         "example's)".format(batch.N_ENS))
    ap.add_argument("--n-steps", type=int, default=batch.N_STEPS,
                    help="MC collisions per ensemble member (default {}, "
                         "the worked example's)".format(batch.N_STEPS))
    ap.add_argument("--n-shards", type=int, default=batch.N_SHARDS,
                    help="ensemble shards, each on its own block-bootstrap "
                         "resample; their spread is T_u's error bar "
                         "(default {})".format(batch.N_SHARDS))
    ap.add_argument("--n-blocks", type=int, default=batch.N_BLOCKS,
                    help="contiguous blocks per bootstrap resample "
                         "(default {})".format(batch.N_BLOCKS))
    args = ap.parse_args(argv)

    params = dict(m_da=args.m_da, natoms=args.natoms,
                  clock_lo_us=args.clock_us[0], clock_hi_us=args.clock_us[1],
                  n_ions=args.n_ions, drive_axis=args.drive_axis,
                  gas=args.gas.lower(), n_ens=args.n_ens,
                  n_steps=args.n_steps, n_shards=args.n_shards,
                  n_blocks=args.n_blocks)
    try:
        batch.check_params(**params)
    except ValueError as exc:
        print("refused: {}".format(exc), file=sys.stderr)
        return 2
    if not os.path.isdir(os.path.join(pyrometer.EXTERNAL, "GetIonSPA")):
        print("external/GetIonSPA is missing -- the heat capacity and the "
              "MC need it. Run:  uv run tools/bootstrap.py", file=sys.stderr)
        return 2
    srcs = _sources(args.src, args.glob)
    missing = [s for s in srcs if not os.path.isfile(s)]
    if missing:
        print("not found: {}".format(", ".join(missing)), file=sys.stderr)
        return 2
    if not srcs:
        print("no sources matched", file=sys.stderr)
        return 1
    out_dir = os.path.dirname(os.path.abspath(args.out))
    os.makedirs(out_dir, exist_ok=True)

    print("{} file(s) -> {}   m {:g} Da, {} atoms, CLOCK [{:g}, {:g}) us, "
          "{} ion(s), drive axis {}, {}".format(
              len(srcs), args.out, args.m_da, args.natoms, *args.clock_us,
              args.n_ions, "xyz"[args.drive_axis], args.gas.upper()))
    s = batch.run_queue(srcs, args.out, workers=args.workers,
                        progress=lambda m: print(m, flush=True), **params)
    print("-" * 72)
    print("{n_ok} ok, {n_error} error, {n_skipped} skipped of {n_queued}; "
          "commit {commit}".format(**s))
    if s["interrupted"]:
        return 130
    return 1 if s["n_error"] else 0


if __name__ == "__main__":
    sys.exit(main())
