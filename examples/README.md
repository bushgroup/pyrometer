# Worked examples

Three notebooks and two real SIMION trajectories. The walkthrough carries one
gzipped recording export the whole way: self-describing Parquet, then three
effective temperatures that disagree, the primary one also reported at
correction tier 3. The reporting companion follows `docs/reporting-guide.md` section by
section on both files. The tier-3 notebook follows `docs/tier3-guide.md`:
the driver that measures a correction from a trajectory file, its dry run on
the short shipped file, a toy-size measurement on a synthetic stand-in, and
the stored correction of the 2+ file reported at tier 3.

```bash
uv run tools/bootstrap.py          # once, for sections 7-8 and the companion
uv sync --group dev                # once, to run the notebooks
uv run --with jupyterlab jupyter lab examples/trajectory-walkthrough.ipynb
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
| `reporting-companion.ipynb` | the sections of the reporting guide, worked on both files. Ships with outputs stripped |
| `tier3-correction.ipynb` | the steps of the tier-3 guide on the 2+ file and a synthetic stand-in: dry run, toy-size measurement, sidecar, report. About 35 s. Ships with outputs stripped |
| `data/bradykinin-2plus-35Vguard.txt.gz` | the 2+ SIMION recording export, 3.9 MiB |
| `data/bradykinin-2plus-35Vguard.condition.json` | what the ion and the instrument were |
| `data/bradykinin-2plus-35Vguard.workbench.json` | what the columns and rows mean |
| `data/bradykinin-2plus-35Vguard.correction.json` | its tier-3 correction, i.e., the measured residual `f`, and the diagnostics of the flight it was measured on |
| `data/bradykinin-2plus-35Vguard.this-flight.correction.json` | `f` measured again on the shipped 436 µs flight itself, as written by `tools/tier3_correction.py` with 8 shards. It is the record of the [worked measurement](../docs/tier3-guide.md#a-worked-measurement) of the tier-3 guide and agrees with the file above. Nothing reads it by default |
| `data/bradykinin-1plus-35Vguard.txt.gz` | the 1+ SIMION recording export, 3.2 MiB |
| `data/bradykinin-1plus-35Vguard.condition.json` | as above, for the 1+ file |
| `data/bradykinin-1plus-35Vguard.workbench.json` | as above, for the 1+ file |
| `simion/pyrometer_hs1.lua` | the SIMION program that records a flight of your own: one collision record per collision, carrying the velocity before it, the gas it flew printed, and since version 3 the time stream of the flight in a file of its own. `docs/simion-recording-guide.md` says how to use it. Both shipped exports were recorded through version 2, so each collision record holds the velocity before its collision (`recording_side` `pre` in their condition records) and neither has a time stream |

The JSON sidecars are **tracked, and they are the record.** The walkthrough
also builds the condition and workbench blocks inline, field by field,
because typing them out is how you learn which facts a trajectory file cannot
tell you about itself. It then asserts that what it typed agrees with the
tracked pair. A condition record that exists only inside an editable notebook
cell is not a record.

**The device and the drive of both flights.** The ion sits in one well of a SLIM device whose
traveling wave is held still, so that the well is static and the ion does not drift. The
confining radiofrequency field drives it, along the lateral axis `vy`, which is the default of
`--drive-axis`. This is the coherent drive for which the stored residuals were measured, and no
net drift of the ion remains. The gas is nitrogen, at 3.0 Torr for the 2+ flight and 2.5 Torr for
the 1+ flight; the condition record has no field for the gas temperature, and the package takes
298 K (`pyrometer.T_GAS`).

**Where the 2+ flight sits in the store of the package.** The store holds measured conditions of
this device in two geometries. A name without a prefix, e.g., `BK-sweep-35V`, is of the geometry
of the shipped flights, and a name with the prefix `hold-` is of the geometry of the manuscript.
The shipped 2+ flight is a short flight at the condition of `BK-sweep-35V`, so that is the entry
whose chronological width the notebooks quote for it (`pyrometer.sc.chronological_width`). The
flight itself is not an entry of the store.

The correction sidecar is the same idea one level up. The 2+ condition is not
an entry of the correction store of the package, so it carries its own
measurement beside its trajectory: `pyrometer.sc.load_correction` reads it,
and `pyrometer.mc.tiered_report` takes the result as its `case`. It was
measured on a 4 360 µs flight at the identical condition, not on the shipped
file, for a reason section 8 of the walkthrough explains. Before the file was
allowed to quote tier 3, the measurement was required to agree with the
store entry for the same condition, `BK-sweep-35V`, which was measured
on a different flight.

The sidecar was written before the names of the package followed the manuscript, and data on disk
keeps its keys; `pyrometer.sc.load_correction` reads them under either name. Three of them are
easily misread. `T_u_measured` (705.8 K) is `T_u` of the 4 360 µs flight on which `f` was
measured; it is not `T_u_f` of the shipped file. `shipped_file.T_u_tier2` (717.1 K) is `T_u` of
the shipped file, under the old name of that key, and `bimodality_ambient` is the drive-axis
bimodality, now `bimodality_time_weighted`. For the interval of `T_u`, take that of your own run
and not the one stored under `shipped_file`. `legacy_licensed` records a verdict that the package
no longer uses.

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
| [`T_rs`](../docs/reported-quantities.md#relative-speed-temperature-t_rs), the relative-speed method, i.e., the published least-squares Boltzmann fit, on the recorded pool | ≈ 844 K |
| [`T_cm`](../docs/reported-quantities.md#center-of-mass-temperature-t_cm), the mean relative kinetic energy of the time-weighted pool | ≈ 722 K |
| `T_u`, the steady-state internal temperature (tier 2) | ≈ 720 K |
| [`T_u_f`](../docs/reported-quantities.md#residual-corrected-temperature-t_u_f), `T_u` with the measured residual `f` divided out (tier 3) | ≈ 706 K |

Three answers to "how hot is this ion", computed on one pool, and they differ
because they are three different questions. The first is
fitted on the recorded pool because that is what published values are, so it
is the number to set beside one, never the answer. The same cell shows the
step that is not optional: on the
[time-weighted pool](../docs/glossary.md#time-weighted-pool) the same fit reads
≈ 744 K, so **+100 K of the first number is pure recording artefact**. A
collision record exists because a collision happened, and a fast ion collides
more often.

`T_u` and `T_u_f` are the correction tiers at work. `T_u` is eq 9 of the
manuscript at every tier, and tier 2 states a band for its known overestimate.
Tier 3 divides out the [residual `f`](../docs/glossary.md#residual-f) that was
measured at this condition, which is eq 10, and lowers it by 14 K here.

**And to show what a width near 1 does not say.** The 1+ file reads a width
ratio as close to 1 as the 2+ file does, and its internal-energy distribution
looks just as canonical, whereas its drive-axis bimodality reads high. Both
ratios are the resampled width, a control. The width reported for an ion is the
[chronological width](../docs/reported-quantities.md#chronological-width), for
which the ion is supplied with its own velocities in the order in which they
occurred. No residual was measured for the 1+ file, so the companion shows the
two side by side, and shows that a table holding both is a tier-2 table.

## What it is not

Each file is one short flight, at one condition, on one instrument model, from
one realization of a stochastic collision simulation. Specifically:

- **Not a calibration point, and not a benchmark.** Neither file is in
  `pyrometer.data.DATASETS`. A newcomer with their own file has an explicit
  path, not a registry key, which is the other reason they are not
  registered. The 2+ sidecar is not a store entry either: it applies to the
  condition of this file and to nothing else.
- **Not a measurement of bradykinin.** Each is a simulation of one, under one
  collision model, at one set of voltages.
- **Not reproducible to the digit.** Another flight of this length would
  return different temperatures, and the walkthrough prints a block-bootstrap
  sd of 6.6 K for `T_cm`. The Monte Carlo and the gas partners of the
  relative-speed fit are random too, so the two notebooks differ by up to about
  2 K on the same file. The *differences* between the temperatures on one pool
  are much steadier.
- **Not a place to read the drive-axis bimodality off a short pool.** On the
  436 µs pool of the 2+ file that reading is undetermined, the pool being
  shorter than the 3200 µs it was calibrated on: the statistic follows where
  the ion sits, and a pool this short samples the position of the ion only a few
  times over, so whether it reads high or low there is down to where the ion
  happened to sit, whatever its event count. The diagnostics in its sidecar
  were taken on ten times the length. The walkthrough shows both.
- **Not safe to extend without re-checking.** The 2+ ion was flown at this
  condition for ten times the length of the file without reaching the board, whereas
  the 1+ ion, held continuously at its own condition, reaches it in a flight
  longer than its 501 µs file. A longer flight is a new measurement.

## Adapting it

If you have not recorded your flight yet, `docs/simion-recording-guide.md` takes
you from your SIMION workbench to a verified file the walkthrough can start
from. Section 9 of the walkthrough is the checklist. The short version: point
it at your export, write your own `condition` and `workbench` blocks, track them
as files, keep the `full` write profile for anything you are archiving, and
**segment before you fit**. A file holding several conditions fitted as one
manufactures a signature belonging to none of them.

All three notebooks are executed by `uv run tools/check_public.py` whenever
the dev group and `external/` are both present, so none can rot silently. That
check also refuses a notebook committed with execution artefacts in it.
