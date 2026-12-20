"""Measure a tier-3 correction for one trajectory file, and write its sidecar.

    uv run tools/tier3_correction.py <file.parquet> --plateau clock \\
        --drive-axis vx --drive-hz 9.43e5 [--dry-run] [--n-shards 16 --workers 16]

`--plateau` is a workbench segment of the file or `LO,HI` in microseconds.
The drive axis and frequency come from the file when its condition block
carries them (`drive_axis`, `drive_omega_rad_s`) and are required otherwise.
The sidecar goes beside the trajectory as `<stem>.correction.json`; an
existing one is never overwritten. `--dry-run` stops after the diagnostics
and the cost estimate. A thin wrapper around `pyrometer.tier3.measure_trajectory`
(lab record, task 226); its docstring says where every input comes from.

Exit status: 0 measured (or a dry run), 2 refused (the reason is printed).
Nothing the diagnostics read is a refusal (lab record, task 230): a
condition they flag is measured, and the warning is printed and kept with
the result.
"""

import argparse
import math
import sys

from pyrometer import tier3


def _plateau(text):
    if "," in text:
        lo, hi = text.split(",", 1)
        return (float(lo), float(hi))
    return text


def parse(argv):
    p = argparse.ArgumentParser(
        prog="tier3_correction.py",
        description="One trajectory file and its plateau in; a licence and, "
                    "when licensed, a tier-3 correction sidecar out.")
    p.add_argument("file", help="a pyrometer.traj collision file (or its "
                                "time-stream companion)")
    p.add_argument("--plateau", required=True, type=_plateau,
                   help="a workbench segment name, or LO,HI in us")
    om = p.add_mutually_exclusive_group()
    om.add_argument("--drive-hz", type=float,
                    help="the drive's frequency in Hz (omega = 2 pi f)")
    om.add_argument("--omega-rad-s", type=float,
                    help="the drive's angular frequency in rad/s")
    p.add_argument("--drive-axis", choices=sorted(tier3.AXES),
                   help="the velocity component the drive acts along")
    p.add_argument("--case", help="the correction's name (default: the "
                                  "file's flight_id or stem)")
    p.add_argument("--gas", help="bath gas, if the file does not say")
    p.add_argument("--T-gas", type=float, dest="T_gas",
                   help="bath temperature in K (default: the file's "
                        "T_gas_K, else pyrometer.T_GAS)")
    p.add_argument("--hc-profile", default="peptide",
                   help="heat-capacity profile (default: peptide)")
    p.add_argument("--timestep", choices=("auto", "on", "off"),
                   default="auto",
                   help="use the file's time-stream companion: auto (if it "
                        "names one), on (require it), off (collision rows "
                        "only, as every store entry)")
    p.add_argument("--stream-prefix", default="tier3")
    p.add_argument("--label", help="stream label (default: flight_id or "
                                   "stem)")
    p.add_argument("--n-shards", type=int)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--dry-run", action="store_true",
                   help="stop after the licence and the cost estimate")
    p.add_argument("--quiet", action="store_true")
    return p.parse_args(argv)


def main(argv=None, **overrides):
    """Run the script; `overrides` reach `measure_trajectory` unchanged
    (`run_sizes=`, `T_u_sizes=`, `metric_kwargs=` -- for tests). -> (exit
    status, result or None)."""
    a = parse(sys.argv[1:] if argv is None else argv)
    omega = (2.0 * math.pi * a.drive_hz if a.drive_hz is not None
             else a.omega_rad_s)
    kw = dict(omega_rad_s=omega, drive_axis=a.drive_axis, case=a.case,
              gas=a.gas, T_gas=a.T_gas, hc_profile=a.hc_profile,
              timestep={"auto": "auto", "on": True, "off": False}[a.timestep],
              stream_prefix=a.stream_prefix, label=a.label,
              n_shards=a.n_shards, workers=a.workers, dry_run=a.dry_run,
              sidecar=True, verbose=not a.quiet)
    kw.update(overrides)
    try:
        res = tier3.measure_trajectory(a.file, a.plateau, **kw)
    except tier3.Refusal as e:
        print("REFUSED " + str(e), file=sys.stderr, flush=True)
        return 2, None
    return 0, res


if __name__ == "__main__":
    sys.exit(main()[0])
