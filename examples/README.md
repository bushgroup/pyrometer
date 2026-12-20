# Worked examples

Three notebooks and two real SIMION trajectories. The walkthrough carries one
gzipped recording export the whole way: self-describing Parquet, then three
effective temperatures that disagree, the primary one reported at correction
tier 3. The reporting companion follows `docs/reporting-guide.md` section by
section on both files. The tier-3 notebook follows `docs/tier3-guide.md`:
the driver that measures a correction from a trajectory file, its dry run on
the short shipped file, a toy-size measurement on a synthetic stand-in, and
the stored correction of the 2+ file reported at tier 3.

```bash
uv run tools/bootstrap.py          # once, for sections 7-8 and the companion
uv sync --group dev                # once, to run the notebooks
uv run jupyter lab examples/trajectory-walkthrough.ipynb
```

Sections 1–6 of the walkthrough run in a bare clone with nothing fetched.
Sections 7–8, the companion after its first section, and sections 3–5 of the
tier-3 notebook need the read-only
reference checkout under `external/`, and say so and skip rather than failing
when it is absent.

## What is here

| file | |
|---|---|
| `trajectory-walkthrough.ipynb` | the walkthrough, on the 2+ file. Ships with outputs stripped |
| `reporting-companion.ipynb` | the reporting guide's sections, worked on both files. Ships with outputs stripped |
| `tier3-correction.ipynb` | the tier-3 guide's steps on the 2+ file and a synthetic stand-in: dry run, toy-size measurement, sidecar, report. About 35 s. Ships with outputs stripped |
| `data/bradykinin-2plus-35Vguard.txt.gz` | the 2+ SIMION recording export, 3.9 MiB |
| `data/bradykinin-2plus-35Vguard.condition.json` | what the ion and the instrument were |
| `data/bradykinin-2plus-35Vguard.workbench.json` | what the columns and rows mean |
| `data/bradykinin-2plus-35Vguard.correction.json` | its tier-3 correction, and the diagnostics of the flight it was measured on |
| `data/bradykinin-1plus-35Vguard.txt.gz` | the 1+ SIMION recording export, 3.2 MiB |
| `data/bradykinin-1plus-35Vguard.condition.json` | as above, for the 1+ file |
| `data/bradykinin-1plus-35Vguard.workbench.json` | as above, for the 1+ file |
| `simion/pyrometer_hs1.lua` | the SIMION program that records a flight of your own: one row per collision, carrying the velocity before it, the gas it flew printed, and since version 3 the flight's time stream in a file of its own. `docs/simion-recording-guide.md` says how to use it. Both shipped exports were recorded through version 2, so each row holds the velocity before its collision (`recording_side` `pre` in their condition records; lab record, task 127) and neither has a time stream |

The JSON sidecars are **tracked, and they are the record.** The walkthrough
also builds the condition and workbench blocks inline, field by field,
because typing them out is how you learn which facts a trajectory file cannot
tell you about itself. It then asserts that what it typed agrees with the
tracked pair. A condition record that exists only inside an editable notebook
cell is not a record.

The correction sidecar is the same idea one level up. The 2+ condition is not
an entry of the package's correction store, so it carries its own
measurement beside its trajectory: `pyrometer.sc.load_correction` reads it,
and `pyrometer.mc.tiered_report` takes the result as its `case`. It was
measured on a 4 360 µs flight at the identical condition, not on the shipped
file, for a reason the walkthrough's section 8 explains. Before the file was
allowed to quote tier 3, the measurement was required to agree with the
store's own entry for the same condition, `BK-sweep-35V`, which was measured
on a different flight.

The `.parquet` files the notebooks produce, and the copies they write, land in
`examples/out/`, which is gitignored. Only the sources are tracked: a Parquet
file is derived from its source in seconds, and the conversion is the thing
being taught.

## What it is for

**Primarily, to onboard you onto your own data.** If you have a SIMION
recording export and want a temperature out of it, the walkthrough is the
path, and its section 9 lists the five substitutions that make it yours.
`load_trajectory` resolves keys against data trees you do not have;
`data.open_trajectory(path)` reads a file you do have, and both notebooks use
it for that reason.

**Secondarily, to show why the package exists.** On the 2+ condition:

| | |
|---|---|
| `T_lsq`, the published least-squares Boltzmann fit, on the recorded pool | ≈ 844 K |
| `T_amb_E`, the mean relative kinetic energy | ≈ 722 K |
| `T_u`, the steady-state internal temperature | ≈ 691 K at tier 3, ≈ 709 K at tier 2 |

Three answers to "how hot is this ion", differing by more than their own
sampling noise, because they are three different questions. The first is
fitted on the recorded pool because that is what published values are, so it
is the number to set beside one, never the answer. The same cell shows the
step that is not optional: on the ambient pool the same fit reads ≈ 744 K, so
**+100 K of the first number is pure recording artefact**. A row exists
because a collision happened, and a fast ion collides more often.

The two `T_u` values are the correction tiers at work. Tier 2 states a band
for the known overestimate of the exogenous estimator. Tier 3 removes this
condition's own measured share of it, 18 K here.

**And to show what a width near 1 does not say.** The 1+ file reads a width
ratio as close to 1 as the 2+ file does, and its internal-energy distribution
looks just as canonical, while its drive-axis bimodality reads high. Neither
ratio is the ion's own width: that is the ordered width, which independent
resampling erases. The 1+ file carries no measured correction, so the
companion shows the two side by side, and shows that a table holding both is
a tier-2 table.

## What it is not

Each file is one short flight, at one condition, on one instrument model, from
one realization of a stochastic collision simulation. Specifically:

- **Not a calibration point, and not a benchmark.** Neither file is in
  `pyrometer.data.DATASETS`. A newcomer with their own file has an explicit
  path, not a registry key, which is the other reason they are not
  registered. The 2+ sidecar is not a store entry either: it applies to this
  file's condition and to nothing else.
- **Not a measurement of bradykinin.** Each is a simulation of one, under one
  collision model, at one set of voltages.
- **Not reproducible to the digit.** Windows of the 2+ condition as long as
  this file scatter by about 10 K in `T_amb_E` and `T_u` (lab record,
  task 131), and the least-squares baseline draws its gas partners fresh on
  every call. Re-running moves the numbers above by a kelvin or two; the
  *differences* between them on one pool are much steadier.
- **Not a place to read the drive-axis bimodality off a short pool.** On the
  2+ file's own 436 µs pool that reading is undetermined, the pool being
  shorter than the 3200 µs it was calibrated on: the statistic follows where
  the ion sits, and a pool this short samples the ion's position only a few
  times over, so whether it reads high or low there is down to where the ion
  happened to sit, whatever its event count. The diagnostics in its sidecar
  were taken on ten times the length. The walkthrough shows both.
- **Not safe to extend without re-checking.** The 2+ ion was flown at this
  condition for ten times the file's length without reaching the board. Held
  continuously at its own condition, the 1+ ion reaches the board at around
  4.3 ms, against its 501 µs flight. A longer flight is a new measurement.

## Adapting it

If you have not recorded your flight yet, `docs/simion-recording-guide.md` takes
you from your SIMION workbench to a verified file the walkthrough can start
from. Section 9 of the walkthrough is the checklist. The short version: point
it at your export, write your own `condition` and `workbench` blocks and track them
as files, keep the `full` write profile for anything you are archiving, and
**segment before you fit**. A file holding several conditions fitted as one
manufactures a signature belonging to none of them.

All three notebooks are executed by `uv run tools/check_public.py` whenever
the dev group and `external/` are both present, so none can rot silently. That
check also refuses a notebook committed with execution artefacts in it.
