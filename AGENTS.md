# Helping someone use pyrometer

pyrometer estimates the internal temperature of an ion that is activated by collisions with a gas,
from a trajectory of that ion simulated in SIMION. This file tells a coding agent how to help a
person get that number and report it correctly. The person is usually a mass spectrometrist who
knows SIMION, has a device and an ion of their own, and has not seen this code. The shipped flights
are worked examples from one device, so do not carry their settings or values over to a flight of
the user. The last section is for contributors to the code.

The [quick start](README.md#quick-start) goes from a clone to a temperature for a shipped example
in four commands. Run it first in a new clone: if it prints `T_u 717.3 +/- 14.3 K`, the
installation works.

Before you run anything on a flight of the user, find out four things about it, because no tool can
read them from the numbers in a file:

1. **What is in the file.** One row per collision, with the velocity before the collision? Recorded
   with `examples/simion/pyrometer_hs1.lua`, or in another way?
2. **The ion.** Its mass in Da and its number of atoms.
3. **The gas.** The batch queue takes nitrogen at 298 K and nothing else.
4. **The time window.** Which part of the flight holds one steady condition, in µs of flight?

If one of these is unknown, ask. Do not guess, because a wrong value yields a normal-looking
temperature. For the shipped examples the answers are in `examples/README.md` and in the
`.condition.json` and `.workbench.json` files beside each flight in `examples/data/`.

## 1. Install

The user needs [git](https://git-scm.com/) and
[uv](https://docs.astral.sh/uv/getting-started/installation/). In the clone:

```
uv run tools/bootstrap.py
uv run tools/check_public.py
```

- Run every script as `uv run <path/to/script.py>`. It installs the pinned Python and packages
  the first time. Never use the `python` on `PATH`.
- `tools/bootstrap.py` downloads IonSPA into `external/`. IonSPA has its own license, which allows
  non-profit research use within an institution and no redistribution. Point the user to
  `external/GetIonSPA/LICENSE`. It also downloads two references for a file format of acquired
  data, which no temperature needs.
- `tools/check_public.py` is the self-check. It takes several minutes and is optional for a user.

## 2. Record

SIMION must write one row per collision, with the velocity of the ion **before** that collision.
A recording made by SIMION itself holds the velocity after it, and a temperature from such a file
reads too low. The program `examples/simion/pyrometer_hs1.lua` writes the right rows, and a second file with
the velocity at equal intervals of flight time.
[docs/simion-recording-guide.md](docs/simion-recording-guide.md) gives the settings, the pitfalls,
and the checks. Follow it in order, and do not write a recording program of your own.

A flight should hold one ion and one condition. For its length, see
[how long to fly](docs/simion-recording-guide.md#how-long-to-fly).

## 3. Convert

Conversion is optional for the batch queue, which also reads SIMION text exports. Convert to keep a
flight with its record, to use the time stream of a flight, or to measure a residual at tier 3.

```
uv run tools/simion_to_parquet.py examples/data/bradykinin-2plus-35Vguard.txt.gz --out-dir examples/out --condition "@examples/data/bradykinin-2plus-35Vguard.condition.json" --workbench "@examples/data/bradykinin-2plus-35Vguard.workbench.json"
```

- The two JSON files say what the ion, the instrument, and the axes were. Help the user to write
  them from the shipped pair, and ask for each value that you do not know.
- Quote each argument that begins with `@`, because PowerShell reads a bare `@` as its own syntax.
- [docs/trajectory-format.md](docs/trajectory-format.md) describes the file.

## 4. Run

For one file or a folder of files, use the queue:

```
uv run tools/flight_queue.py examples/data/bradykinin-2plus-35Vguard.txt.gz --out examples/out/quickstart.csv --m-da 1060 --natoms 150 --clock-us 0 436
```

- It runs one file per core. The example takes about one minute. The same command again skips the
  finished files and retries those that failed.
- It exits with 0 when every row is `ok`, with 1 when a file failed or none matched, and with 2 when
  the parameters or paths were refused.
- Read the CSV and not only the printed line.
  [docs/batch-columns.md](docs/batch-columns.md) describes every column.
- `--clock-us` is the time window that holds the condition, for any experiment.
- `--drive-axis` is the velocity component along which the confining field oscillates. Its default is
  that of the example, so ask the user for the axis of their device. It changes only the drive-axis
  bimodality.

From Python, the estimate of one flight is as follows. It reads the Parquet file of section 3. Save
it as a script in `examples/out/` and run it with `uv run`:

```python
from pyrometer import data, mc

v_ion, tof, ion_n = data.open_trajectory("examples/out/bradykinin-2plus-35Vguard.parquet")
hc = data.HeatCapacity(150, "peptide")
rec = mc.recorded_pool_report(v_ion, 1060.0, hc, "my-flight", span_us=436.0)
print(rec["T_u"], rec["T_u_ci95"], rec["tier"], rec["systematic_K"])
```

Give `recorded_pool_report` the recorded velocities in recorded order. It applies the time weighting
itself, so do not weight them first. This is a separate Monte Carlo run under another seed label, so
its `T_u` differs from that of the queue by a few kelvin (720.5 against 717.3 K for the example).
Quote the numbers of one run and do not mix two.

The two error bars differ. The interval of the queue is the error within one recording. With
`span_us`, i.e., the duration of the recording in µs, the interval also covers the scatter between
independent recordings and is wider (17.3 against 14.3 K for the example). For a paper, take
the interval with `span_us`, or quote that of the queue and say that it is the error within one
recording.

For time-resolved temperatures use `pyrometer.timeseries.window_report`. For a notebook that shows
each step, use `examples/trajectory-walkthrough.ipynb`.

## 5. Report

Quote, in this order:

1. **`T_u`** with its 95 % interval, its correction tier, and the systematic band of tier 2
   (`dT_sys_lo_K` to `dT_sys_hi_K`). The band is stated beside `T_u` and never applied to it.
2. **`T_u_f`** with `f`, only where `f` was measured for this condition, beside `T_u`.
3. **`T_cm`**, to compare with two-temperature theory.
4. **How the time average was obtained**, once per table: `time_weighted_path` of the record, with
   the sentence that `pyrometer.physics.TIME_WEIGHTED_PATHS` holds for it.
5. **`diagnostics_warning`**, if there is one.

The example is one of the few flights with a measured `f`: it is in
`examples/data/bradykinin-2plus-35Vguard.correction.json`, and the
[quick start](README.md#quick-start) has the command that applies it. A complete line for the
example is therefore: "`T_u` = 717 ± 14 K (95 %, error within one recording; tier 2, with a stated
band of 6 to 13 K that is not applied) and `T_u_f` = 704 ± 14 K (tier 3; measured residual
`f` = 0.0335), `T_cm` = 722 K; time average by weighting the collision records; no diagnostics
warning; the rotation of nitrogen is not modelled." For a flight without a measured `f`, the same
line has no `T_u_f`.

`T_rs`, from the relative-speed method, is only for comparison with published values that used that
method. Print its bias, `T_rs − T_cm`, beside it, and never give it as the temperature of the ion.
`sigma_T_spread_K` is the spread from ion to ion and is not the uncertainty of `T_u`.

[docs/reporting-guide.md](docs/reporting-guide.md) has the full order and a worked example, and
[docs/reported-quantities.md](docs/reported-quantities.md) defines each number. For what to cite,
see [the README](README.md#what-to-cite).

## 6. Caveats that travel with a number

- **Tier 2 or tier 3.** `T_u` is the same quantity on every report, i.e., the tier-2 temperature.
  `T_u_f` exists only where the residual `f` was measured for exactly that ion and condition, in the
  store of the package (`pyrometer.sc.CORRECTIONS`) or in a `.correction.json` file. Never carry an
  `f` to another ion or condition: `pyrometer.mc.apply_tier` does not check for this. To measure
  one, follow [docs/tier3-guide.md](docs/tier3-guide.md). It is a long calculation, and
  its dry run prints the cost first.
- **One tier per table or fit.** One row without a measured `f` puts the whole table at tier 2.
- **Where it was validated.** Every stored `f` was measured in nitrogen at 298 K, for two test ions
  in one device with a coherent radiofrequency drive. None of them applies to another ion, device,
  or condition. Outside that bath a tier-3 record carries a `domain_warning`, which is quoted with
  the number. Nothing checks the drive: under a DC drift the bias of tier 2 rises to several times
  the stated band (`pyrometer.sc.BAND_NOTE`), so ask whether the device moves the ion by a drift
  field.
- **The rotation of nitrogen is not modelled.** If it takes up energy from the ion, `T_u` in nitrogen
  reads high by an amount that was not measured. No tier and no band contains it. State it beside a
  temperature in nitrogen.
- **The diagnostics warning.** It means that the window may pool several conditions or be gated. The
  number is kept and the warning is quoted with it. An empty warning does not prove that the window
  holds one condition, so check the window against the time program of the flight.
- **The width.** The width ratio reported with `T_u` reads near 1 whether or not the internal energy of the
  ion is thermal, so never cite it as evidence that it is. The chronological width is the width of
  its internal-energy distribution ([definition](docs/reported-quantities.md#chronological-width)).
- **Old names.** Code, CSV files, and notes written before the names changed use, e.g., `T_amb_E`
  (now `T_cm`), `T_lsq` (`T_rs`), `ambient_*` (`time_weighted_*`), `ordered_*` (`chronological_*`),
  and `tools/tint_queue.py` (`tools/flight_queue.py`). The old names still work and raise a
  `DeprecationWarning`. The full table is in `src/pyrometer/deprecated.py`. Write new code with the
  new names. One change has no alias: `T_u` on an older tier-3 record was the corrected
  temperature, which is now `T_u_f`.

[docs/glossary.md](docs/glossary.md) defines the words. Use them in what you write for the user.

## For contributors

**Running and checking**

- Run everything with `uv run <path/to/script.py>`, with no flags and no activated environment.
- Run `uv run tools/check_public.py` after a change to `src/pyrometer/`, `examples/`, or `docs/`. It
  needs no data and is seeded. For the full check, first run `uv run tools/bootstrap.py`, which
  enables the checks that need `external/`, and `uv sync --group dev`, which enables the execution
  of the notebooks.
- `examples/` ships with the outputs of the notebooks stripped, and `check_public.py` fails on a
  notebook that has them. After running one, clear its outputs before you commit it. Generated
  files belong in `examples/out/`, which is ignored.

**Files**

- `external/` is read-only. It is the published code of another group, fetched at a pinned commit.
  Never copy it into this repository, edit it, or reformat it. `pyrometer.external` is the only
  module that knows its layout.
- `docs/` is ignored by git, because it also holds copyrighted papers. Each public document is
  re-included by name with one line in `.gitignore`, e.g., `!docs/glossary.md`. A document that
  defines terms uses the heading form that is stated at the top of `docs/glossary.md`.
  `check_public.py` checks that every `pyrometer.*` name, quoted constant, and link in `docs/`
  resolves.
- Line endings are LF in every file (`.gitattributes`). A script that writes a file on Windows must
  ask for them, e.g., `newline="\n"` in Python.
- No file over 5 MiB is committed.

**Commits**

- Run `git config core.hooksPath .githooks` once per clone. The `commit-msg` hook puts the trailer
  in the right form, and the `pre-commit` hook refuses files over 5 MiB.
- A commit message is a statement of the change that can be understood on its own.
- Work done with an AI model carries the trailer `Assisted-by: <model name>`, without an email
  address, and never `Co-Authored-By:`.

**License**

- pyrometer is under the BSD 3-Clause license (`LICENSE`). Code or numbers that are taken from
  elsewhere get an entry in `THIRD-PARTY-NOTICES.md`, with their source and terms.
