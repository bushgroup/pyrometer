# Tier-3 guide

This guide takes a user who has recorded and converted a SIMION flight of their own to a tier-3
[correction](reported-quantities.md#correction-tier) for one condition, i.e., a sidecar file
holding the [residual `f`](glossary.md#residual-f), or to a reasoned stop at tier 2. The residual
is the fraction of the [excess temperature](glossary.md#excess-temperature-δt), `ΔT = T − T_gas`,
by which the `T_u` of that condition (eq 9 of the manuscript) reads high against the
self-consistent model. With it, a report carries the
[residual-corrected temperature `T_u_f`](reported-quantities.md#residual-corrected-temperature-t_u_f)
(eq 10) beside `T_u`, which does not change. The guide says what each step needs, what it
costs, and where the correction has and has not been validated. Its companion notebook,
`examples/tier3-correction.ipynb`, runs every step on the shipped example and on a synthetic
stand-in, at a size that finishes in under a minute.

The guide defines nothing of its own. A word the [glossary](glossary.md) defines links there, and a
quantity [reported-quantities.md](reported-quantities.md) defines links there. What to quote once a
number exists is the subject of the [reporting guide](reporting-guide.md), and recording the flight
is the subject of the [SIMION recording guide](simion-recording-guide.md). "The manuscript" is the
article that defines these quantities, and "the Supporting Information" is the one that accompanies
it.

## Before you start

A tier-3 measurement needs four things, and the driver refuses by name when one is missing,
before any Monte Carlo runs.

1. **A converted trajectory file.** `pyrometer.tier3.measure_trajectory` reads `pyrometer.traj`
   files only, never bare arrays, so that every input carries its own record. The [SIMION
   recording guide](simion-recording-guide.md) takes a workbench to a verified `.parquet` file
   with its condition and workbench blocks. The condition block must carry the ion mass (`m_da`),
   its atom count (`natoms`, for the heat capacity), and the bath gas.
2. **A plateau of one condition.** The plateau is a workbench segment name or a window in µs. Make
   it at least 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`) long where you can. A shorter
   plateau is measured all the same, but its [drive-axis
   bimodality](reported-quantities.md#drive-axis-bimodality-bimodality_time_weighted) is reported
   as undetermined: the reading follows where the ion sits along the drive axis, which decorrelates
   over 45 to 500 µs, so a shorter pool cannot settle it however many collision records it holds.
   The shipped example is 436 µs long and is read this way.
3. **The drive axis and the drive frequency.** These are facts about the instrument model, not
   about the trajectory, and no file of record carries them. Pass them as arguments, or write
   them into the condition block as `drive_axis` and `drive_omega_rad_s`
   (`pyrometer.tier3.DRIVE_AXIS_KEY`, `pyrometer.tier3.DRIVE_OMEGA_KEY`). An argument that
   disagrees with the file is refused.
4. **The heat capacities and the internal-energy model,** fetched once by
   `uv run tools/bootstrap.py` into `external/`, which is read-only reference code.

Budget about forty minutes of one core per condition, after a dry run of about 1.5 min
([The measurement and its cost](#the-measurement-and-its-cost)).

The bath temperature is 298 K (`pyrometer.T_GAS`) unless the file carries `T_gas_K` or the call
passes one.

## The dry run

To see what a measurement would read and cost before paying for it, run the dry run first. It
reads the file over the plateau, estimates `T_u` there, reads the condition's
[diagnostics](reported-quantities.md#diagnostics), prints what the measurement would cost, and
stops without writing anything:

```bash
uv run tools/tier3_correction.py your-flight.parquet --plateau clock \
    --drive-axis vx --drive-hz 9.43e5 --dry-run
```

The same call from Python is `pyrometer.tier3.measure_trajectory(path, "clock",
drive_axis="vx", omega_rad_s=2 * math.pi * 9.43e5, dry_run=True)`, which returns the condition
record (`pyrometer.sc.diagnose_condition`'s, under `condition`), the diagnostics warning if one
fired, an inventory of every input with where it came from (`inputs`, in which `T_u` is eq 9 on the
plateau with its 95 % half-width), and the cost estimate. Read the
inventory before committing an hour of CPU: a wrong mass or a wrong drive frequency shows there and
nowhere later.

The command exits with one of two statuses.

| Exit | Meaning | What to do |
| --- | --- | --- |
| 0 | read, and measured unless `--dry-run` was given | measure (drop `--dry-run`), or report the sidecar |
| 2 | refused by name before anything ran | supply what the reason names, or stop |

The named refusals are `plateau_unknown`, `plateau_empty`, `drive_frequency_unknown`,
`drive_axis_unknown`, `metadata_conflict`, `mass_unknown`, `heat_capacity_unknown`,
`gas_unknown`, and `sidecar_exists` (`pyrometer.tier3.REFUSALS`). Each prints the reason and what
it checked. All of them are about the inputs; none is about the condition.

Nothing the diagnostics read refuses a measurement. The dry run prints the shape class, `Q_het` at
the longest dwell window, and the drive-axis bimodality with its [time-weighted
path](reported-quantities.md#time-weighted-path-time_weighted_path), or "undetermined" on a plateau
shorter than 3200 µs. On shape class `mixture`, or on `Q_het` at the longest dwell window above
0.00225 (`pyrometer.sc.Q_HET_WARN_MAX`), it prints the [diagnostics
warning](reported-quantities.md#diagnostics-warning-diagnostics_warning) and the measurement still
runs: the window may pool conditions or be gated, where the residual can change sign and a
per-condition `f` is not defined (Supporting Information), so a warned number is quoted with the
warning beside it. The drive-axis bimodality fires nothing and is printed without a threshold.

## The measurement and its cost

To measure, drop `--dry-run`. The driver prints the cost before the first run, measures in the bath
the file names, and writes the result beside the trajectory as `<stem>.correction.json`
(`pyrometer.tier3.sidecar_path`). The protocol is that of every correction in the store
(`pyrometer.sc.measure_correction`): the coherent drive of the model is tuned to the measured
`T_cm` of the condition at its own placement, i.e., the drive frequency over the
momentum-relaxation rate, and then eight runs compare the self-consistent model with the exogenous
estimator, i.e., give `f = (T_u − T_sc)/(T_sc − T_gas)`, where `T_sc` is the temperature of the
self-consistent model. Three runs are independent seeds at that placement, two sit at the edges of
the drive target, and three move the placement up a ladder. The seed spread gives `sig_stat` and
the edges and the ladder give `sig_match`. From Python, the same call returns the residual and its
uncertainty as `correction` and the runs behind them as `detail`, where the residual-corrected
temperature of the plateau is `T_u_f` with its standard deviation `sd_T_u_f`.

On one condition of the 2+ bradykinin test ion, the cost is 39.9 min on one core as printed,
measured at 40.4 min end to end. The eight runs take 250.5 s
(`pyrometer.tier3.COST_S_PER_RUN`) each, 33.4 min together, and the amplitude tune takes up to
ten iterations of 38 s (`pyrometer.tier3.COST_S_PER_TUNE_ITER`), 6.3 min. Shards divide the
runs and never the tune: `--n-shards 8 --workers 8` brings the same condition to about 11 min
wall time on eight free physical cores. The dry run costs about 1.5 min per condition with the
estimate of `T_u`, and 0.2 min when a `T_u` is passed in from Python.

These constants were measured on 2+ bradykinin and are not scaled to the ion. For a heavier ion
the printed estimate is a lower bound. The one other measurement on record, on the 6+ ubiquitin
test ion at the same protocol, took 68.5 to 110.7 min per condition on a shared machine, about 42 to
67 min per uncontended core.

**A toy-size result is not reportable.** `run_sizes` cuts the run sizes so that the whole
protocol finishes in seconds, which is how the companion notebook and the test suite exercise
it. A result at any size other than that of the store is stamped in its `source`
(`pyrometer.sc.TOY_SIZE_SOURCE`) and in a `toy_size` key that `pyrometer.sc.Correction.toy_size`
reads. The reporting functions do not read the stamp: a toy-size sidecar reaches tier 3 in
`pyrometer.mc.resolve_tier` like any other, so a script that reports sidecars checks `toy_size`
first.

## Reporting at tier 3

The sidecar is the record of the correction, and it is never overwritten: a second measurement
on the same file is refused as `sidecar_exists` until the first is moved away.
`pyrometer.sc.load_correction` reads it, and the result goes wherever `pyrometer.mc` takes a
`case`:

```python
corr = sc.load_correction("your-flight.correction.json")
rec = mc.apply_tier(T_u, case=corr)                # one condition: T_u, f and T_u_f
rows, res = mc.tiered_report_set(entries)          # a table, one tier for all rows
```

A tier-3 record carries both temperatures under their own names.

| Key | What it is |
| --- | --- |
| `T_u`, `T_u_sd`, `T_u_ci95` | eq 9, the number passed in, with its own error bar; the same at every tier |
| `f` | the residual, from the sidecar or the store |
| `T_u_f`, `T_u_f_sd`, `T_u_f_ci95` | eq 10, `T_gas + (T_u − T_gas)/(1 + f)`, with the error bar of `T_u` divided by `1 + f` |
| `dT_correction_K` | `T_u_f − T_u`, in kelvin |
| `correction_sd_K` | the uncertainty of that correction, from the `sig_stat` and `sig_match` of `f` |
| `tier`, `tier_name` | 3, the tier of `T_u_f` |

`T_u_sd` and `T_u_f_sd` are filled by `pyrometer.mc.recorded_pool_report`, which runs the
estimator; `pyrometer.mc.apply_tier` is handed a finished `T_u` and scales the `T_u_ci95` it is
given. Below tier 3 there is no `f` and no `T_u_f`, i.e., the keys are absent, so a script that reads
`T_u_f` from a condition without a measured residual stops instead of reading `T_u` by mistake.

The reported lines are the ones the [reporting guide](reporting-guide.md#what-to-quote-in-order)
gives: `T_u` with its systematic band, then `T_u_f` with its tier, the correction, and the
uncertainty of the correction in kelvin. A table or fit holds one tier for all of its points, so a
single condition without a measured residual puts the whole table at tier 2, on `T_u`. A warned row
stays at tier 3 and keeps its warning.

A sidecar names the pseudo-atom mass fit it was measured on (`pyrometer.sc.fit_stamp`). The
residual depends on that fit: on the N2 fit of April 2025, which earlier releases used, every
stored `f` read 0.010 to 0.015 higher than on the published fit this release uses. A sidecar
written before the name existed, or one that names another fit, still loads, and
`pyrometer.sc.load_correction` warns (`pyrometer.sc.fit_warning`). Re-measure such a file, or
state its fit beside the temperature.

Note that `pyrometer.mc.apply_tier` does not check which ion a correction was measured on. It
applies a sidecar to any `T_u` it is handed, so a correction stays with the trajectory it was
measured for, and it is never carried to another ion or another condition.

## Where the correction has been validated

Every correction of record was measured in N2 at 298 K. The store holds 78 measured conditions
(`pyrometer.sc.CORRECTIONS`), every one of which reaches tier 3 and none of which fires the
diagnostics warning: 70 of the 2+ bradykinin test ion along one trap guard axis, 42 of them in the
hold region, the geometry of record, covering every volt from 5 to 46 V, and 8 of the 6+ ubiquitin
test ion in the hold region, 5 to 40 V. That bath is the validated domain
(`pyrometer.sc.TIER3_DOMAIN`), and it is checked on gas and `T_gas` only. What `T_u_f` still leaves
is listed in `pyrometer.physics.CORRECTION_TIERS`; it includes the model-class term of `f`, which
is not measured on the 2+ bradykinin axis and is taken there at the nearest model class's size,
0.005 to 0.017 in `f`. On the eight 6+ ubiquitin entries it is measured, and each records it as
`tone_minus_ou` in its diagnostics: −0.0013 to +0.0023.

**Outside that bath the correction is measured, kept at tier 3, and flagged.** A measurement in
another gas or at another `T_gas` prints a warning whatever `verbose` says, raises a `UserWarning`,
prefixes its `source` with `OUT OF DOMAIN`, and writes the verdict into the sidecar, where
`pyrometer.sc.Correction.domain` re-judges it on every load (`pyrometer.sc.domain_verdict`).
Applying a correction at another `T_gas` warns the same way, and `pyrometer.mc.resolve_tier` and
`pyrometer.mc.apply_tier` carry the text as `domain_warning`. The warning means that the `f` comes
from the model alone in that bath and has not been tested against the store or the band. A reader
of such a number is told three things: that it is tier 3 outside the validated domain, the warning
text itself, and that the condition record it rests on is an N2 record. The record is N2 by
construction (`pyrometer.sc.diagnose_condition` reads the pool against N2 at 298 K), so in He the
drive is tuned to an N2-derived target, and a He result is flagged and nothing more.

**The warning does not test the drive.** The model always runs a coherent drive at the frequency
given, and neither the diagnostics nor the warnings test that the real drive is coherent. A
condition driven partly by DC drift, given a drive frequency, passes without comment. That matters,
because the band reads +10 to +11 % (`pyrometer.sc.BAND_NOTE`) of the excess temperature on the
drift arm, whereas it reads +1.5 to +3.1 % (`pyrometer.sc.BAND`) on coherent driving. On a partly
drifting condition, a coherent-model `f` of +2 to +4 % of the excess temperature, as on 2+
bradykinin, can fall short of the drift residual by a factor of 2.5 or more. Whether the drive is
coherent is for the user to state, because nothing in the file says so. The warning does not test
the mass or the heat capacity of the ion either.

## A second test ion

To see how the diagnostics read a second ion, all eight hold-region conditions of the 6+ ubiquitin
test ion, 5 to 40 V, were run through the dry run at the same drive frequency. All eight read a
drive-axis bimodality of 2.5 to 3.0 (Supporting Information), while the shape class and `Q_het` stay well clear of the
warning. The bimodality tracks the placement: 6+ ubiquitin sits at ω/ν_drag of 2.0 to 2.7, whereas
2+ bradykinin sits at 0.77 to 1.14 over the same guards. At this frequency the heavier ion follows
the drive as a near-fixed amplitude oscillation. The reading fires nothing, and the measurement
goes ahead. Each of the eight was then measured by the store's protocol, and they are in the store
as `hold-UBQ-sweep-05V` to `hold-UBQ-sweep-40V`, `f` from +1.66 to +2.99 % of the excess
temperature (Supporting Information): their tier 3 is their own measurement, not 2+ bradykinin's.
Ask `pyrometer.sc.measured_cases` for them with `ion="UBQ"`; its default is the 2+ bradykinin axis.

For a new ion this means four things.

1. **Tier 3 is a measurement on each condition.** It is never carried over from 2+ bradykinin, and
   the band is not the correction of a new ion either.
2. **Run the dry run first.** It reports the placement and the diagnostics in about 1.5 min,
   before any measurement, and a heavy ion at 943 kHz should expect a high drive-axis bimodality.
3. **A condition without a measured `f` is reported at tier 2,** i.e., as `T_u` with the band
   stated as a systematic and not applied, and with no `T_u_f`.
4. **What is untested** is another bath, a drive that is not coherent, another drive frequency,
   and whether `f` transfers between ions; nothing here assumes that it does.

## Stopping at tier 2

Tier 2 is the default for `T_u` and a complete report, not a failure. A condition stops there only
when it has no measured `f`: because a named refusal cannot be cleared, or because you choose not
to measure, as when the drive is not a programmed coherent waveform or the cost is not worth
paying. Report
`T_u` with the [systematic band](reported-quantities.md#systematic-band) beside
it, +1.5 to +3.1 % (`pyrometer.sc.BAND`) of the excess temperature turned into kelvin by
`pyrometer.mc.apply_tier` as `systematic_K`, labelled as a systematic and never subtracted.
On 2+ bradykinin the measured residual lies above the ceiling of the band from a `T_u` of about
580 to 610 K up, so below that the band already bounds what tier 3
would remove, and above it `T_u_f` is the number worth paying for.

## Terms of use

The terms under which this package and the reference code it fetches may be used are stated in
the top-level README, under [Reference code](../README.md#reference-code) and [Development
record and data](../README.md#development-record-and-data). This guide states none of its own.
