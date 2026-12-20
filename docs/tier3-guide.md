# Tier-3 guide

This guide takes a user who has recorded and converted a SIMION flight of their own to a tier-3
[correction](reported-quantities.md#correction-tier) for one condition, i.e., a sidecar file
holding `f`, the share of the excess over the gas temperature by which the tier-2 `T_u` of that
condition reads high, or to a reasoned stop at tier 2. It says what each step needs, what it
costs, and where the correction has and has not been validated. Its companion notebook,
`examples/tier3-correction.ipynb`, runs every step on the shipped example and on a synthetic
stand-in, at a size that finishes in under a minute.

The guide defines nothing of its own. A word the [glossary](glossary.md) defines links there,
and a quantity [reported-quantities.md](reported-quantities.md) defines links there. What to
quote once a number exists is the subject of the [reporting guide](reporting-guide.md), and
recording the flight is the subject of the [SIMION recording guide](simion-recording-guide.md). Values held only in the
development record carry "lab record, task NN". That record is private, and nothing here depends
on reading it.

## Before you start

A tier-3 measurement needs five things, and the driver refuses by name when one is missing,
before any Monte Carlo runs.

1. **A converted trajectory file.** `pyrometer.tier3.measure_trajectory` reads `pyrometer.traj`
   files only, never bare arrays, so that every input carries its own record. The [SIMION
   recording guide](simion-recording-guide.md) takes a workbench to a verified `.parquet` file
   with its condition and workbench blocks. The condition block must carry the ion mass (`m_da`),
   its atom count (`natoms`, for the heat capacity), and the bath gas.
2. **A plateau of one condition at least 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`) long.**
   The plateau is a workbench segment name or a window in µs. The bimodality leg of the licence
   reads where the ion sits along the drive axis, which decorrelates over 45 to 500 µs, so a
   shorter pool cannot decide it however many collisions it holds (lab record, task 107). The
   shipped example is 436 µs long and is refused for exactly this reason.
3. **The drive axis and the drive frequency.** These are facts about the instrument model, not
   about the trajectory, and no file of record carries them. Pass them as arguments, or write
   them into the condition block as `drive_axis` and `drive_omega_rad_s`
   (`pyrometer.tier3.DRIVE_AXIS_KEY`, `pyrometer.tier3.DRIVE_OMEGA_KEY`). An argument that
   disagrees with the file is refused.
4. **The heat capacities and the internal-energy model,** fetched once by
   `uv run tools/bootstrap.py` into `external/`, which is read-only reference code.
5. **About forty minutes of one core per condition,** after a dry run of about 1.5 min
   ([The measurement and its cost](#the-measurement-and-its-cost)).

The bath temperature is 298 K (`pyrometer.T_GAS`) unless the file carries `T_gas_K` or the call
passes one.

## The dry run

To find out whether a condition can reach tier 3 at all, run the dry run first. It reads the
file over the plateau, estimates `T_u` there, takes the [width
licence](reported-quantities.md#width-licence), prints what the measurement would cost, and
stops without writing anything:

```bash
uv run tools/tier3_correction.py your-flight.parquet --plateau clock \
    --drive-axis vx --drive-hz 9.43e5 --dry-run
```

The same call from Python is `pyrometer.tier3.measure_trajectory(path, "clock",
drive_axis="vx", omega_rad_s=2 * math.pi * 9.43e5, dry_run=True)`, which returns the licence, an
inventory of every input with where it came from, and the cost estimate. Read the inventory
before committing an hour of CPU: a wrong mass or a wrong drive frequency shows there and nowhere
later.

The command exits with one of three statuses.

| Exit | Meaning | What to do |
| --- | --- | --- |
| 0 | licensed | measure (drop `--dry-run`) |
| 2 | refused by name before anything ran | supply what the reason names, or stop |
| 3 | read and refused by the licence | report the condition at tier 2 ([Stopping at tier 2](#stopping-at-tier-2)) |

The named refusals are `plateau_unknown`, `plateau_empty`, `plateau_shorter_than_bimodality_floor`,
`drive_frequency_unknown`, `drive_axis_unknown`, `metadata_conflict`, `mass_unknown`,
`heat_capacity_unknown`, `gas_unknown`, and `sidecar_exists` (`pyrometer.tier3.REFUSALS`). Each
prints the reason and what it checked.

A licence refused on a leg is a verdict on the condition, not on the file. The legs are the
[heterogeneity gate](reported-quantities.md#heterogeneity-gate), the [bimodality
gate](reported-quantities.md#bimodality-gate), the shape verdict, and the length of the pool. The
bimodality ceiling is 1.2 (`pyrometer.sc.BIMODALITY_LICENCE_MAX`) on collision rows and 1.23
(`pyrometer.sc.BIMODALITY_LICENCE_MAX_TIME`) on a time stream, and the record states which path
it used. A refused condition is not measured, because a tier-3 number there would be a
correction the evidence does not support. A verdict close to the ceiling can belong to the flight
rather than to the condition, and on the 2+ bradykinin guard axis such verdicts were settled by
replicate flights at the same condition (`pyrometer.sc.ONSET_ZONE_REALIZATION_DEPENDENT`,
`pyrometer.sc.HOLD_REPLICATED`; lab record, tasks 124 and 177).

## The measurement and its cost

To measure, drop `--dry-run`. The driver prints the cost before the first run, measures in the
bath the file names, and writes the result beside the trajectory as
`<stem>.correction.json` (`pyrometer.tier3.sidecar_path`). The protocol is that of every
correction in the store (`pyrometer.sc.measure_correction`): the coherent drive of the model is
tuned to the measured `T_amb_E` of the condition at its own placement, i.e., the drive frequency
over the momentum-relaxation rate, and then eight runs compare the self-consistent model with the
exogenous estimator. Three runs are independent seeds at that placement, two sit at the edges
of the drive target, and three move the placement up a ladder. The seed spread gives `sig_stat`
and the edges and the ladder give `sig_match`.

On one condition of the 2+ bradykinin test ion, the cost is 39.9 min on one core as printed,
measured at 40.4 min end to end (lab record, task 226). The eight runs take 250.5 s
(`pyrometer.tier3.COST_S_PER_RUN`) each, 33.4 min together, and the amplitude tune takes up to
ten iterations of 38 s (`pyrometer.tier3.COST_S_PER_TUNE_ITER`), 6.3 min. Shards divide the
runs and never the tune: `--n-shards 8 --workers 8` brings the same condition to about 11 min
wall time on eight free physical cores. The dry run costs about 1.5 min per condition with the
estimate of `T_u`, and 0.2 min when a `T_u` is passed in from Python.

These constants were measured on 2+ bradykinin and are not scaled to the ion. For a heavier ion
the printed estimate is a lower bound. The one other measurement on record, on the 6+ ubiquitin
test ion at the same protocol, took 68.5 to 110.7 min per condition on a shared machine, about 42 to
67 min per uncontended core (lab record, tasks 206 and 227).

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
rec = mc.apply_tier(T_u_tier2, case=corr)          # one condition
rows, res = mc.tiered_report_set(entries)          # a table, one tier for all rows
```

The reported line is the one the [reporting guide](reporting-guide.md#what-to-quote-in-order)
gives, with the correction, its uncertainty in kelvin, and the tier-2 companion value beside it.
A table or fit holds one tier for all of its points, so a single condition without a licensed
correction puts the whole table at tier 2.

Note that `pyrometer.mc.apply_tier` does not check which ion a correction was measured on. It
applies a sidecar to any `T_u` it is handed, so a correction stays with the trajectory it was
measured for, and it is never carried to another ion or another condition.

## Where the correction has been validated

Every correction of record was measured in N2 at 298 K, on one test ion, 2+ bradykinin, along
one trap guard axis. The store holds 66 measured conditions (`pyrometer.sc.CORRECTIONS`), and
in the hold region, the geometry of record, all 38 from 5 to 42 V are licensed (lab record,
tasks 130, 171, 175, and 177). That bath is the validated domain (`pyrometer.sc.TIER3_DOMAIN`),
and it is checked on gas and `T_gas` only.

**Outside that bath the correction is measured, kept at tier 3, and flagged.** A measurement in
another gas or at another `T_gas` prints a warning whatever `verbose` says, raises a
`UserWarning`, prefixes its `source` with `OUT OF DOMAIN`, and writes the verdict into the
sidecar, where `pyrometer.sc.Correction.domain` re-judges it on every load
(`pyrometer.sc.domain_verdict`). Applying a correction at another `T_gas` warns the same way, and
`pyrometer.mc.resolve_tier` and `pyrometer.mc.apply_tier` carry the text as `domain_warning`.
The warning means that the `f` comes from the model alone in that bath and has not been tested against
the store, the licence, or the band. A reader of such a number is told three things: that it is
tier 3 outside the validated domain, the warning text itself, and that the licence it rests on
is an N2 licence. The licence is N2 by construction (`pyrometer.sc.license_condition` judges the
pool against N2 at 298 K), so in He the drive is tuned to an N2-derived target, and a He result
is flagged and nothing more.

**The warning does not test the drive.** The model always runs a coherent drive at the frequency
given, and neither the licence nor the warning tests that the real drive is coherent. A
condition driven partly by DC drift, given a drive frequency, passes without comment. That
matters, because the band reads +12 to +14 % (`pyrometer.sc.BAND_NOTE`) of the excess on the
drift arm, whereas it reads +2.3 to +4.7 % (`pyrometer.sc.BAND`) on coherent driving. On a
partly drifting condition, a coherent-model `f` of +3 to +5 % of the excess, as on 2+ bradykinin,
can fall short of the drift residual by a factor of three or more (lab record, task 225). Whether
the drive is coherent is for the user to state, because nothing in the file says so. The warning does not
test the mass or the heat capacity of the ion either.

## A second test ion

To test whether the licence reads a second ion the way it reads the first, all eight hold-region
conditions of the 6+ ubiquitin test ion, 5 to 40 V, were run through the dry run at the same drive
frequency (lab record, task 227). All eight are refused on the bimodality leg alone, at 2.5 to
3.0 against a ceiling of 1.2, while the other legs pass with margin. The leg tracks the
placement: 6+ ubiquitin sits at ω/ν_drag of 1.8 to 2.4, whereas 2+ bradykinin sits at 0.67 to
1.04 over the same guards. At this frequency the heavier ion follows the drive as a near-fixed
amplitude oscillation, which is the motion the leg exists to refuse. No condition of any ion but
2+ bradykinin carries a licensed `f`.

For a new ion this means four things.

1. **Tier 3 is a verdict on each condition.** It is never carried over from 2+ bradykinin, and
   the band is not the correction of a new ion either.
2. **Run the dry run first.** It reports the placement and the verdict in about 1.5 min, before
   any measurement, and a heavy ion at 943 kHz should expect a refusal on the bimodality leg.
3. **A refused condition is reported at tier 2,** with the band stated as a systematic and not
   applied.
4. **What is untested** is another bath, a drive that is not coherent, another drive frequency,
   and any licensed ion besides 2+ bradykinin. Whether `f` transfers between licensed ions is
   open, because no second licensed ion exists.

## Stopping at tier 2

Tier 2 is the default for `T_u` and a complete report, not a failure. Stop there when the dry
run refuses the condition, when the plateau cannot be made 3200 µs long at one condition, when
the drive is not a programmed coherent waveform, or when the cost is not worth paying. Report
the uncorrected `T_u` with the [systematic band](reported-quantities.md#systematic-band) beside
it, +2.3 to +4.7 % (`pyrometer.sc.BAND`) of the excess turned into kelvin by
`pyrometer.mc.apply_tier` as `systematic_K`, labelled as a systematic and never subtracted.
Per condition, the measured residual starts to cross the ceiling of the band above about 740 K
of driving (lab record, tasks 130 and 175), so below that the band already bounds what tier 3
would remove, and above it tier 3 is the number worth paying for.

## Terms of use

The terms under which this package and the reference code it fetches may be used are stated in
the top-level README, under [Reference code](../README.md#reference-code) and [Development
record and data](../README.md#development-record-and-data). This guide states none of its own.
