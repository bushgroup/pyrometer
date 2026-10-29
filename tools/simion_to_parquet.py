"""Convert SIMION recording exports to the trajectory storage format.

    uv run tools/simion_to_parquet.py <src.txt[.gz]> [more ...] [options]
    uv run tools/simion_to_parquet.py <dir> --glob '*.txt.gz'

Each source becomes one `.parquet` beside it (or under `--out-dir`), same
filename stem, holding one condition's event table plus the metadata that
makes it self-describing: schema version, write profile, the condition and
workbench blocks handed in with `--condition`/`--workbench`, per-column units
and meanings, and the source's name, byte size, sha256 and verbatim SIMION
header line. `pyrometer.traj` documents the format.

Every conversion is verified before it counts: the source text is re-parsed
and compared to what the Parquet holds, column by column, at the storage width
the file declares, and the row counts must agree. Float columns are stored
float32 by default, so the check that matters is the stronger one -- that every
value still reproduces the six significant digits SIMION printed. A cast that
would drop a printed digit is refused, not rounded. `--verify-only` re-runs
both checks against files already converted. Nothing here deletes a source --
that decision stays with whoever can see both.

`--condition` and `--workbench` take JSON, either inline or as `@path.json`.
A per-source mapping keyed by filename (or by basename, or by the stem) is
accepted for both, so one invocation can carry a whole set's conditions table.

A flight recorded by `examples/simion/pyrometer_hs1.lua` v3 is a pair: the
recording and the time stream the program wrote beside it. Pass the time
stream with `--time-stream` (one source), or rename it `<stem>.ts.txt` (or
`.ts.txt.gz`) beside its recording and it is found. The pair becomes
`<stem>.parquet` (`row_is: collision`) and `<stem>.timestep.parquet` (`row_is:
timestep`), tied by one `flight_id` (default: the stem; `--flight-id`), and is
refused unless the two texts are one flight. A recording whose program line
says it wrote a time stream is refused without one, unless `--no-time-stream`
says to convert the collision file alone. `--verify-only` on a recording
checks its pair when the companion is there.
"""

import argparse
import gzip
import json
import os
import sys

from pyrometer import traj


def _json_arg(text):
    if text is None:
        return None
    if text.startswith("@"):
        with open(text[1:], encoding="utf-8") as fh:
            return json.load(fh)
    return json.loads(text)


def _for_source(blob, src):
    """A per-source block out of an inline dict or a filename-keyed mapping."""
    if not blob:
        return {}
    base = os.path.basename(src)
    stem = base.split(".")[0]
    for key in (src, base, stem):
        if key in blob:
            return blob[key]
    # Not keyed by file: one block for every source.
    return blob


def _stem(src):
    stem = os.path.basename(src)
    for ext in (".txt.gz", ".txt", ".gz", ".csv"):
        if stem.endswith(ext):
            return stem[:-len(ext)]
    return stem


def _dest(src, out_dir):
    return os.path.join(out_dir or os.path.dirname(os.path.abspath(src)),
                        _stem(src) + ".parquet")


def _is_time_stream(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", errors="replace") as fh:
        return fh.readline().startswith(traj.TIME_STREAM_LINE)


def _sources(paths, pattern):
    """Recordings to convert. A time stream is never one: it is found from
    its recording, so a directory scan passes over it."""
    import fnmatch
    out = []
    for p in paths:
        if os.path.isdir(p):
            out += [os.path.join(p, n) for n in sorted(os.listdir(p))
                    if fnmatch.fnmatch(n, pattern)
                    and os.path.isfile(os.path.join(p, n))
                    and not _is_time_stream(os.path.join(p, n))]
        else:
            out.append(p)
    return out


def _time_stream_for(src, given, none):
    """The time stream that goes with `src`, or None for a collision file
    alone. Raises when the recording says its flight wrote one and none is
    found, so a time stream cannot be dropped silently."""
    if none:
        return None
    if given:
        return given
    stem = os.path.join(os.path.dirname(os.path.abspath(src)), _stem(src))
    for ext in (".ts.txt", ".ts.txt.gz"):
        if os.path.exists(stem + ext):
            return stem + ext
    said = (traj.program_line(src) or {}).get("time_stream")
    if said:
        raise ValueError(
            "the recording's program wrote a time stream ({}, dt_us {}) and "
            "none was found as {}.ts.txt beside it. Pass it with "
            "--time-stream, or --no-time-stream to convert the collision "
            "file alone".format(said.get("file"), said.get("dt_us"),
                                _stem(src)))
    return None


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("src", nargs="+",
                    help="SIMION export(s), or a directory to scan")
    ap.add_argument("--glob", default="*.txt.gz",
                    help="filename pattern when a source is a directory "
                         "(default *.txt.gz)")
    ap.add_argument("--out-dir", default=None,
                    help="write the .parquet files here (default: beside "
                         "each source)")
    ap.add_argument("--profile", default="full", choices=sorted(traj.PROFILES),
                    help="which columns to keep (default full -- a dropped "
                         "column is unrecoverable once the source is gone)")
    ap.add_argument("--condition", default=None,
                    help="JSON, or @file.json: the condition block, or a "
                         "mapping from source filename to one")
    ap.add_argument("--workbench", default=None,
                    help="JSON, or @file.json: the workbench block "
                         "(axis convention, row semantics, decimation)")
    ap.add_argument("--extras", default=None,
                    help="JSON, or @file.json: declarations for columns "
                         "outside the fixed superset")
    ap.add_argument("--dtype", default=None,
                    choices=[d for d in traj.PERMITTED_DTYPES
                             if d != "int64"],
                    help="storage dtype for float columns (default {}); "
                         "reads always come back float64 either way".format(
                             traj.DEFAULT_FLOAT_DTYPE))
    ap.add_argument("--significant-digits", type=int,
                    default=traj.SIMION_SIGNIFICANT_DIGITS,
                    help="how many significant digits the source carries "
                         "(default {} -- SIMION's %%g). Every float column is "
                         "checked against this and the write refused if the "
                         "storage dtype would drop a printed digit. Pass 0 to "
                         "skip, only for a source whose precision is unknown."
                         .format(traj.SIMION_SIGNIFICANT_DIGITS))
    ap.add_argument("--compression-level", type=int,
                    default=traj.COMPRESSION_LEVEL,
                    help="zstd level (default {})".format(
                        traj.COMPRESSION_LEVEL))
    ap.add_argument("--overwrite", action="store_true",
                    help="reconvert sources whose .parquet already exists")
    ap.add_argument("--verify-only", action="store_true",
                    help="do not convert; re-check existing .parquet files "
                         "against their sources")
    ap.add_argument("--time-stream", default=None,
                    help="the time stream pyrometer_hs1.lua v3 wrote beside "
                         "this recording (one source only; default: "
                         "<stem>.ts.txt[.gz] beside it, if there)")
    ap.add_argument("--no-time-stream", action="store_true",
                    help="convert the collision file alone, even when the "
                         "recording says its flight wrote a time stream")
    ap.add_argument("--flight-id", default=None,
                    help="the flight_id tying a pair (one source only; "
                         "default: the stem)")
    args = ap.parse_args(argv)

    condition = _json_arg(args.condition)
    workbench = _json_arg(args.workbench)
    extras = _json_arg(args.extras)
    srcs = _sources(args.src, args.glob)
    if not srcs:
        print("no sources matched", file=sys.stderr)
        return 1
    if (args.time_stream or args.flight_id) and len(srcs) != 1:
        print("--time-stream and --flight-id name one flight; {} sources "
              "matched".format(len(srcs)), file=sys.stderr)
        return 1
    if args.out_dir:
        os.makedirs(args.out_dir, exist_ok=True)

    n_fail = 0
    for src in srcs:
        dst = _dest(src, args.out_dir)
        try:
            ts = _time_stream_for(src, args.time_stream, args.no_time_stream)
            tdst = (None if ts is None
                    else dst[:-len(".parquet")] + ".timestep.parquet")
            if args.verify_only:
                action = "verified"
            elif (os.path.exists(dst) and not args.overwrite
                  and (tdst is None or os.path.exists(tdst))):
                action = "kept, verified"
            elif ts is None:
                traj.from_simion_text(
                    src, dst, profile=args.profile,
                    condition=_for_source(condition, src),
                    workbench=_for_source(workbench, src),
                    extras=extras, dtype=args.dtype,
                    significant_digits=args.significant_digits or None,
                    compression_level=args.compression_level)
                action = "converted"
            else:
                if extras:
                    raise ValueError("--extras is for a collision file alone; "
                                     "a pair's columns are fixed")
                traj.from_simion_pair(
                    src, ts, dst, timestep_dst=tdst,
                    flight_id=args.flight_id, profile=args.profile,
                    condition=_for_source(condition, src),
                    workbench=_for_source(workbench, src), dtype=args.dtype,
                    significant_digits=args.significant_digits or None,
                    compression_level=args.compression_level)
                action = "converted"
            if ts is None:
                reps = [(dst, src, traj.verify(dst, src=src))]
            else:
                both = traj.verify_pair(dst, recording=src, time_stream=ts)
                reps = [(dst, src, both["collision"]),
                        (tdst, ts, both["timestep"])]
        except Exception as exc:                       # noqa: BLE001
            n_fail += 1
            print("FAIL  {}\n      {}: {}".format(
                os.path.basename(src), type(exc).__name__, exc))
            continue
        for path, text, rep in reps:
            src_mb = os.path.getsize(text) / 1e6
            dst_mb = os.path.getsize(path) / 1e6
            print("OK    {}  {}  {} rows x {} cols  {:.1f} -> {:.1f} MB "
                  "({:.2f}x)".format(
                      os.path.basename(path), action, rep["n_rows"],
                      len(rep["columns"]), src_mb, dst_mb,
                      dst_mb / src_mb if src_mb else float("nan")))
            if rep["dropped_columns"]:
                print("      dropped by the {!r} profile: {}".format(
                    rep["profile"], ", ".join(rep["dropped_columns"])))
            if "ticks" in rep:
                tk = rep["ticks"]
                print("      time stream: {} ticks of {} us from tick {}, "
                      "{:.4f} of rows on a collision; tied to its recording"
                      .format(tk["ticks_total"], tk.get("dt_us"),
                              tk["first_tick"],
                              tk.get("collided_fraction", float("nan"))))

    print("-" * 72)
    if n_fail:
        print("{} of {} failed. Nothing was deleted; fix these before "
              "retiring any source.".format(n_fail, len(srcs)))
        return 1
    print("{} file(s) OK".format(len(srcs)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
