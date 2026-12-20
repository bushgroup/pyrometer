# Reported quantities

This document defines the numbers pyrometer reports for a simulated ion: what each one is, how to
quote it, and under what condition it means what it says. It is the companion to the
[glossary](glossary.md), which defines the words these entries use, and to the
[reporting guide](reporting-guide.md), which says which of these numbers to quote for a given
condition and which caveats travel with them. It is written for a mass spectrometrist who knows
ion activation, drift physics and two-temperature theory and has not seen this project.

## How to read an entry

Each entry has the glossary's shape plus two lines, and a reader can stop after its first line.

1. **One plain sentence**, the part to take away.
2. **The precise definition**, with at most one defining equation.
3. **Not to be confused with**, only where a reader is likely to confuse it with something else.
4. **Where it enters**, the `pyrometer` function, constant or output column that carries it, or a
   statement that it has no public entry point.
5. **Report as**, i.e., the units, the correction tier the number is stated at, and what is
   printed beside it.
6. **Valid when**, the condition under which the number means what it says.

The order runs from the primary quantity and its width, through the comparison columns, to the
shape diagnostics, and ends with the correction tiers, the systematic band and the width licence
that decide how every number above is qualified.

**Heading form.** The glossary's form, unchanged: one `###` heading per quantity, its symbols in
backticks after a comma, other names on an `*Also:*` line immediately below.

**Where a number comes from.** Every measured value quoted here carries its provenance. A value
that a `pyrometer` constant holds is followed directly by that constant's name in parentheses,
optionally with a unit or a percent sign between them, e.g. 1.2 (`pyrometer.sc.BIMODALITY_LICENCE_MAX`).
A range written as "A to B" is compared with a pair, or with the smallest and largest members of
a sequence. A single whole number beside a collection is compared with its length, and a number
beside text or an object is looked for in that text. `tools/check_public.py` reads each such
marker and checks that the prose value still equals the constant at the precision printed, so a
changed constant cannot leave a stale number behind. A value held only in the development record
carries "lab record, task NN". That record is private, and nothing here depends on reading it.

## The primary quantity and its width

### Steady-state internal temperature, `T_u`
*Also:* `T_u_amb`, `T_u_K`, primary quantity

The temperature of the ion's internal energy once the collisions its trajectory records have
driven it to a steady state, and the first number this project reports.

The recorded collisions are reweighted to the [ambient pool](glossary.md#ambient-pool), which
drives a collision-by-collision internal energy update ([exogenous driving](glossary.md#exogenous-driving))
until the ensemble is stationary. The mean internal energy is converted to a temperature through
the ion's caloric curve and then corrected for the recoil that replaying recorded velocities
leaves out. The steady-state mean depends on the driving pool only through its second moment, so
the shape of the speed distribution cancels from `T_u` by construction; what shape does to the
internal energy shows up in its width, `σ_u/σ_B`, below.

**Not to be confused with** the internal temperature of the self-consistent model, which
`pyrometer.timeseries.model_series` names `T_int` and which is the reference a tier-3 correction
moves `T_u` toward, or with `T_amb_E`, its mean-field limit: the two agree within 1 K below about
60 K of driving above the gas temperature, and at CLOCK-level driving `T_u` reads 2 to 3 % of the
excess below `T_amb_E` (lab record, task 14).

**Where it enters:** `pyrometer.mc.steady_state_report` for the tier-2 value,
`pyrometer.mc.tiered_report` for the value stamped with its tier,
`pyrometer.mc.recorded_pool_report` for the value with its error bar, and the `T_u_K`
column of `pyrometer.batch`.

**Report as:** kelvin, with its correction tier, which is tier 2 (`pyrometer.physics.REPORTED["tier_default"]`)
unless a per-condition correction exists. Beside it goes the tier-2 systematic band in kelvin, or
at tier 3 the correction's own uncertainty, and `T_amb_E`. Its statistical uncertainty is the
error bar in the next entry.

**Valid when:** the pool is one segmented condition and the ambient pool it drives from was
reached on one of the two paths the record states (`ambient_path`, [ambient path](#ambient-path-ambient_path)
below): the flight's time stream, or each recorded row being one collision carrying the
pre-collision velocity (`recording_side` `pre`), since the ambient reweighting inverts exactly
that recording rule. On a post-collision file the reweighted `T_u` reads low by the recording
term, 5 to 6 % of the excess over the gas temperature at 1060 Da (lab record, task 127). The
mean does not need the width licence. The systematic band that qualifies it was measured on coherent and Boltzmann-type
driving and does not transfer unchanged to temperature mixtures or to DC drift (see the
systematic band).

### Error bar of `T_u`, `T_u_sd`
*Also:* `T_u_ci95`, `T_u_sd_within`, `T_u_sd_K`, `T_u_ci95_K`, between-recording error, within-recording error, combined error, shard error

The statistical uncertainty of `T_u`: how far independent recordings of the same condition, of
the same length, would scatter, plus the Monte Carlo. The ensemble is run as independent shards
(`pyrometer.shard.N_SHARDS`), each driven from its own contiguous-block bootstrap resample of the
recording, and the spread between shards is split into a recording term and a Monte Carlo term
(`pyrometer.mc.combined_error`). The bootstrap only sees variance inside the recording's own
blocks. A single trapped ion's energy moves back and forth between its lateral and its
board-normal motion in episodes of tens to hundreds of microseconds, and so its ambient `⟨v²⟩`
stays weakly correlated over those times. The recording term is therefore scaled by
`pyrometer.mc.between_factor(span_us, n_blocks)`, which is read off a measured curve of variance
against averaging time (`pyrometer.mc.BETWEEN_CURVE`). In variance the factor is 1.65 for a
436 µs recording in 50 blocks and 1.53 for a 100 µs window in 10. `T_u` itself is the pooled
estimate over all shards. `T_u_ci95` is its 95 % half-width, from a Student t with the degrees of
freedom the two terms carry.

The curve was measured on 34 stationary conditions of the 2+ bradykinin calibrant and then tested
on independent recordings of 6+ ubiquitin, which played no part in setting it. On 8 × 7
recordings of 436 µs the observed scatter of `T_u` was 0.81 of the calibrated variance (the
uncalibrated bootstrap read 1.34), and 95 % intervals covered 0.95 of recordings. On 8 × 32
windows of 100 µs the ratio was 1.15 (uncalibrated, 1.76) (lab record, task 109). Past
640 µs (`pyrometer.mc.BETWEEN_L_MAX_US`) the curve is held at its last value. That is an
assumption, not a measurement, and `between_extrapolated` flags every result that rests on it.

**Not to be confused with** the within-recording error `T_u_sd_within`: the same calculation
without the factor. It understates the scatter between independent recordings, by about 1.3
times in standard deviation at 436 µs and 50 blocks. It is what `recorded_pool_report` returns
when it is not told the recording's duration, and `error_kind` says which of the two a result
carries. Also not to be confused with `σ_T`, a spread across ions, or with the systematic band,
which it does not include.

**Where it enters:** `pyrometer.mc.recorded_pool_report` with `span_us` (`T_u_sd`, `T_u_ci95`,
`T_u_sd_within`, and the split in `error`), and `pyrometer.timeseries.window_report` per window,
at the window's own length. The `T_u_sd_K`, `T_u_ci95_K`, `T_u_sd_rec_K` and `T_u_sd_mc_K`
columns of `pyrometer.batch` are still the within-recording error, and are named as such where
quoted.

**Report as:** kelvin, beside `T_u`. Pass the recording's duration, and say so when
`between_extrapolated` is set. At tier 3 it is scaled with the excess and does not include the
correction's own uncertainty, which is quoted separately.

**Valid when:** the recording is one segmented condition, with the same conditions as `T_u`, on
the device the curve was measured on. The curve covers two ions and one travelling-wave device
with guard electrodes, in 3 Torr N₂; another device or pressure needs its own. The factor is
taken as known and uniform across conditions. On the calibrant the slowest exchanges, and the
largest factors, were at the weakest guard voltages, a trend the uniform curve does not follow.
The error reads high where the recording's own noise is below one shard's Monte Carlo noise, which
happens on long recordings of weakly driven ions, and it is then conservative.

### Internal temperature spread, `σ_T`
*Also:* `sigma_T`, `sigma_T_spread_K`, ion-to-ion spread

How far the internal temperature differs from one ion to the next in the steady-state ensemble.

`σ_T = σ_u / C(T)`, the standard deviation of the steady-state internal energy over the simulated
ensemble divided by the ion's [heat capacity](glossary.md#heat-capacity-ct) at the steady-state
temperature. It is a physical spread with no counterpart in a least-squares fit. Unlike `T_u`, it
inherits the heat capacity's uncertainty directly: the within-class spread of the peptide profile
is 13 % at 500 K (lab record, task 14).

**Not to be confused with** a standard error of `T_u`. It describes the ensemble, not how well its
mean is known.

**Where it enters:** `pyrometer.mc.steady_state_report`, `pyrometer.mc.tiered_report`, and the
`sigma_T_spread_K` column of `pyrometer.batch`.

**Report as:** kelvin, labelled as a spread, beside `T_u`, with the heat-capacity profile named.
A tier-3 correction shifts the mean only, so `σ_T` is the same at either tier.

**Valid when:** the condition holds the width licence. `σ_T` is a width claim, and on an exposed
condition the true spread is wider than the exogenous one.

### Canonical width, `σ_u/σ_B`
*Also:* `sig_ratio`, `sigma_u/sigma_Boltzmann`, `σ_u`, `σ_B`

Whether the ion's internal energy, driven by independently resampled velocities, is spread as a
thermal ensemble at `T_u` would be spread; 1 means it is. This is the **i.i.d. width**: on every
real condition measured it reads 1 by construction, and the width the ion has under its own
time-ordered driving is the [ordered width](#ordered-width) below (lab record, task 125).

The standard deviation of the steady-state internal energy, `σ_u`, divided by the width of a
[canonical distribution](glossary.md#canonical-distribution) at the same temperature,
`σ_B = √(k_B T² c(T))`. Read the canonical band as ±0.015, which is how far repeat runs at
different ensemble sizes and random streams scatter (lab record, task 14). The single-run
[noise floor](glossary.md#noise-floor) of the ratio is 1.5 % (lab record, task 17).

**Not to be confused with** a measured true width. The exogenous estimator that produces it reads
0.990 to 1.011 on model pools whose true width is 1.21 to 1.85 (lab record, tasks 54 and 56), and
0.99 to 1.01 on the very pools whose ordered width is 1.4 to 2.1 (lab record, task 125), so a value
near 1 says the driving pool's shape is reproducible and nothing about the ion's own width; the
licence certifies it as the i.i.d. width. Also distinct from `sig_ratio_folded`, the phase-locked
width that `pyrometer.timeseries.ordered_width_report` gives on a programmed periodic drive.

**Where it enters:** `pyrometer.mc.steady_state_report` and `pyrometer.mc.tiered_report` (as
`sig_ratio`), from `pyrometer.data.HeatCapacity.sigma_canonical`. The batch queue does not report
it.

**Report as:** dimensionless, beside `T_u`, with the canonical band stated and the licence verdict
beside it. On an exposed condition it is an estimator reading and is either omitted or labelled as
one.

**Valid when:** the condition holds the width licence, both gates, on a deterministic drive. It is
certified by the gates and not by where the drive frequency sits against the collision rates.
Whether a separate frequency condition survives beside the gates is being re-derived (lab record,
task 102), and until it is settled no placement condition is stated here.

### Ordered width
*Also:* ordered driving, `pyrometer.sc.ORDERED_WIDTHS`, `width`, `floor`

The width of the ion's internal energy under its own time-ordered driving, which independent
resampling erases.

`σ_u/σ_B` at the raw mean for an ensemble of independent ions moved in the workbench's own
potential arrays by SIMION's hard-sphere dynamics, each ion's internal energy updated at the
condition's own collision rate on its current velocity with a plain Maxwell–Boltzmann partner,
i.e., the exogenous update carried in time (lab record, task 125). The instrument has nothing to
tune: its recorded-rule pool lands within 5.6 K of every licence row's `T_amb_E` on 27 conditions,
it reproduces the pooled bimodality, positional spreads and envelope statistics of the eight-fold
replicated conditions, and at zero field it reads the gas temperature within 1.1 K at a width of
1.00. On the 2+ bradykinin guard axis it reads 1.435 ± 0.063 at 5 V rising to 2.001 ± 0.222 at
43 V and 2.0 to 2.1 through the onset zone, 1.600 ± 0.108 at the resting condition, while the
exogenous estimator and a shuffled-ordering control read 0.98 to 1.01 on the same pools; the
inflation is the ordering alone and shows no step at either licence boundary.

The same quantity can be read off a flight's [time stream](glossary.md#time-stream-row_is) without
re-simulating anything: the update fired at the file's own collision rate on the time-sampled
velocity, replicas sharing the one ion's drive, pooled uniformly in time over the plateau
(`pyrometer.timeseries.ordered_width_report` with the time stream, its `sig_ratio_pooled`). On the
five conditions of the two-stream pilot that reading reproduces the instrument above inside its
uncertainty, 1.713 against 1.695 ± 0.125 at 15 V, 1.943 against 1.939 ± 0.201 at 35 V, 2.099
against 2.069 ± 0.25 at 50 V and 1.548 against 1.546 ± 0.206 for ubiquitin at 25 V, and the entry
carries it as `time_stream` with its across-flight standard error. The collision stream driven one
update per recorded row reads 0.04 to 0.12 wider, because that drive is rate-weighted; it is not
the ordered width (lab record, tasks 134 and 138).

**Not to be confused with** the i.i.d. width above, which the width licence certifies, or with
`sig_ratio_folded`, which is phase-locked at a programmed period, or with the collision-stream
replay's `sig_ratio_pooled_naive`. The ordered mean sits 1 to 7 K
above the exogenous `T_u` (0.3 to 0.8 % of the excess), so no reported temperature moves with it.

**Where it enters:** `pyrometer.sc.ORDERED_WIDTHS`, `pyrometer.sc.ordered_width`,
`pyrometer.sc.ORDERED_WIDTH_NOTE`; on a flight with a time stream,
`pyrometer.timeseries.ordered_width_report`.

**Report as:** `width ± unc` beside the i.i.d. width wherever the condition has an accepted entry
(20 of 27); where it has none, the entry's `floor` with its verdict. The uncertainty is the
three-seed scatter in quadrature with the collision-rate, span and integrator rungs. A
time-stream reading is quoted as such, with its path stated.

**Valid when:** the entry is `accepted`: at most 0.5 % of the model's ions reached an electrode in
2 ms, the shuffled control is inside 1 ± 0.03, and the pooled-reference gates on shape and position
pass. The instrument carries no recoil feedback from the internal state to the velocity (its pure-
tone width agrees with the self-consistent stepper's to 5 %), and its board-normal spread is 7 to
10 % wider than the record's, 20 % at 70 V.

## Comparison columns

### Ambient path, `ambient_path`
*Also:* time-stream path, de-weighting path, reweighting path

Which of the two records of a flight an ambient number was read from, stated with the number.

Every ambient quantity, meaning `T_u`'s driver, `T_amb_E`, the bimodality gate and the ordered
replay's drive, is a mean over the [ambient pool](glossary.md#ambient-pool), and a flight gives
that pool two ways. On the **time stream** path the flight's companion file is read and the mean
is a plain mean over the sampled velocities, each row weighted by the `ticks` it stands for; the
sample is the velocity the step flew with, which makes it the time average, and nothing is
reweighted. On the **de-weighted collision stream** path, the only path a flight without a
companion allows and the path every file of record has taken so far, the recorded collisions are
reweighted by the inverse of the hard-sphere recording rate, which inverts the recording rule
exactly for any velocity distribution given one row per collision carrying the pre-collision
velocity, at a cost of a few percent of effective sample size and with the flown gas inside the
weight. The two are the same number: paired over 54 flights the time-stream `T_amb_E` minus the
reweighted one is consistent with zero at every condition and never more than 0.03 % of `T_amb_E`
in central value, and `T_u` follows its pool one for one (lab record, tasks 134 and 138). What
differs is what a reader must be told, and that sentence is held per path in
`pyrometer.physics.AMBIENT_PATHS`. Two things are path-dependent in their calibration rather than
their value: the bimodality gate's ceiling, which is a different constant on each path (see the
bimodality gate), and the ordered width, which the time stream gives as the pooled width of the
replay and the collision stream gives only as a rate-weighted reading (see the ordered width).

**Not to be confused with** the correction tier, which says what has been removed from a
temperature; the path says where its pool came from, and a number carries both.

**Where it enters:** `pyrometer.physics.ambient_source` chooses the pool; the `ambient_path`
key of `pyrometer.sc.license_condition`, `pyrometer.mc.recorded_pool_report`,
`pyrometer.timeseries.window_report` (per window and in its settings),
`pyrometer.timeseries.segment_gate` and `pyrometer.sc.condition_clock`; `drive_path` on the
ordered-replay records; the `ambient_path` and `n_time_rows` columns of `pyrometer.batch`.

**Report as:** once per table or fit, in words: "ambient means on the time stream" or "ambient
means by reweighting the recorded pool", with the corresponding sentence of
`pyrometer.physics.AMBIENT_PATHS` where the method is described. A table mixes paths only with
each row's path stated.

**Valid when:** on the time stream, the companion is the same flight's (`pyrometer.traj.pair`
checks the tie before anything is read) and its `dt` is small against the ion's motion, 0.05 µs
in the project's own sets; on the de-weighting path, as for `T_amb_E`. The shape diagnostics,
`dT_coll`'s collision leg, the event rate and `T_lsq` are not ambient quantities and stay on the
collision stream on both paths.

### Ambient mean-energy temperature, `T_amb_E`
*Also:* `T_amb_E_K`, `T_amb_E_sd_K`, comparability column

The temperature that the ion's mean kinetic energy relative to the gas corresponds to, taken on
the ambient pool, and the column that makes a result comparable with two-temperature theory.

`T_amb_E = μ⟨s²⟩_amb / (3k_B)`, with `μ` the ion–gas reduced mass and the mean taken over the
ambient pool. It is what two-temperature theory and Wannier's treatment mean by an effective
temperature, and it is the internal temperature's [mean-field](glossary.md#mean-field-update) limit.
It lives at tier 1 (`pyrometer.physics.CORRECTION_TIERS[1].level`), the reweighted pool with nothing
modelled downstream.

**Not to be confused with** the other two quantities that carry Wannier's name (see
[effective temperature](glossary.md#effective-temperature)), or with the same second moment taken
on the recorded pool, `T_pipe_E` in the code, which estimates no ensemble temperature: it is
`T_amb_E` plus the recording bias.

**Where it enters:** `pyrometer.physics.T_mean_energy`, `pyrometer.sc.T_amb_E_from_v2`, and
`pyrometer.sc.license_condition`, which returns it with its contiguous-block bootstrap standard
deviation and the path it was read on; the `T_amb_E_K`, `T_amb_E_sd_K` and `ambient_path`
columns of `pyrometer.batch`.

**Report as:** kelvin, tier 1, always beside `T_u`, with its block-bootstrap standard deviation,
which is a within-recording error and understates the scatter between independent recordings by
about 1.3 times at 436 µs and 50 blocks (see the error bar of `T_u`, whose calibration it does
not carry), and with its [ambient path](#ambient-path-ambient_path) stated once per table.

**Valid when:** the pool is one segmented condition and the ambient pool was reached on a
stated path: a plain `ticks`-weighted mean over the flight's time stream, or the recorded pool
reweighted to ambient, its rows carrying the pre-collision velocity (`recording_side` `pre`).
The two paths give the same number: paired over 54 flights of two ions the time stream's value
minus the reweighted value is consistent with zero at every condition and never more than
0.03 % of `T_amb_E` in central value (lab record, task 134). On a post-collision recording,
which is what SIMION's marker recording of the stock hard-sphere program writes, the reweighting
operator returns a value low by the energy the ion has on average just lost to the gas: 5 to
6 % of the excess over the gas temperature at 1060 Da and 0.7 % at 8600 Da, a closed-form
property of the collision kernel and the masses, the same on coherent and Boltzmann-type
driving (lab record, task 127). Such a value is not `T_amb_E`; it is quoted with that term
stated. It is blind to distribution shape by construction, which is what makes it the right
comparison column and the wrong primary.

### Least-squares temperature, `T_lsq`
*Also:* `T_rs`, relative-speed temperature, relative-speed method, least-squares Boltzmann fit, published fit

The temperature of the Maxwell–Boltzmann curve that best fits the relative-speed distribution,
i.e., the published method, kept so a number can be set beside prior work.

`pyrometer.physics.lsq_baseline` fits a [Maxwell–Boltzmann speed distribution](glossary.md#maxwellboltzmann-speed-distribution)
to the histogram of relative speeds on a fixed grid, transcribed from the published pipeline. It
models no internal energy. On the recorded pool it carries the one-sided recording bias: on
pre-collision files and the 4000 m s⁻¹ grid, `T_lsq − T_amb_E` is +4.6 K at 5 V guard, +24 K
(6+ ubiquitin, hold region) to +31 K (1+ bradykinin, stock potential arrays) at 25 V guard at the
published conditions, and +337 K (`pyrometer.physics.CORRECTION_TIERS[0].leaves`) at the hardest
real condition measured, in the hold region, against +319 K in the stock potential arrays (lab
record, tasks 141 and 175). Two properties of the fit matter at the kelvin level. Its default grid stops at
2000 m s⁻¹, which drops the tail of a hot condition and reads `T_lsq` 11.5 K high at 1422 K (lab
record, task 30); `pyrometer.metric.assess` always fits on that grid.
Its thermal gas partners are a random draw, which in the unseeded published code gives a
run-to-run standard deviation of 0.35 to 0.53 K (lab record, task 07); `lsq_baseline` seeds it.

**Not to be confused with** a temperature of the ion's internal energy, or with the kinetics term
"continuity column" in the glossary, which names a survival-yield column
([recorded definition](glossary.md#recorded-definition)).

**Where it enters:** `pyrometer.physics.lsq_baseline`, `pyrometer.physics.lsq_grid`.

**Report as:** a continuity column, fitted on the recorded pool as published values are, with
its recording bias `T_lsq − T_amb_E` stated beside it and the fit grid named (lab record,
task 104). Published values are fits on post-collision rows, the stock program's marker
recording; on a pre-collision file the same fit reads higher by 1.3 to 1.4 times the
recording term at 1060 Da, so the column is the fit on the file's own rows, and a comparison
with a published number names the recording side of each (lab record, task 127). It is never the answer and never goes beside a shape claim. It is the only reported
quantity taken from the recorded pool: published values are recorded-pool fits, and the column
exists to be set beside them. The same fit on the ambient pool matches no published number and
adds little to `T_amb_E`; where one is shown, label it as a comparison.

**Valid when:** the grid covers the tail, i.e., a fit extended to 4000 m s⁻¹ above about 1000 K
(lab record, task 30), and the value is compared only with values fitted on the same pool.

## Shape diagnostics

### Shape excess, `excess_K`
*Also:* fractional shape excess, fourth-moment excess, shape of the recorded pool, `K_null`, `Q_shape`, `γ_s`, `β_null`

How far the relative-speed distribution's tails depart from those of a Boltzmann distribution
drawn on the same pool, and the shape number conditions are compared on.

`excess_K = (K − K_null) / (5/3)`, where `K` is the [fourth-moment ratio](glossary.md#fourth-moment-ratio-k)
of the recorded pool and `K_null` the same statistic on a Maxwellian ion that would have produced
that pool, drawn through the same recording rule, so the recording bias cancels between the two.
Negative is tail-deficient, the signature of a coherent drive; positive is tail-heavy, the
signature of a temperature mixture. For a locally Maxwellian mixture it equals `CV_T²` exactly,
which splits it into a part explained by wander in time, `Q_het`, and the instantaneous remainder,
`Q_shape = excess_K − Q_het`.

**Not to be confused with** [the excess](glossary.md#the-excess), a temperature above the gas
temperature, or with the key `excess_K` in the record `pyrometer.mc.apply_tier` returns, which is
`T_u` minus the gas temperature in kelvin.

**Where it enters:** `pyrometer.metric.assess`.

**Report as:** dimensionless and signed, with the metric settings it was computed at. It carries
no measured quantity in its denominator, which is why it is the comparison statistic: along a
physically smooth voltage axis it scatters by 1.6 %, against 5.5 % for `dT_coll` and 11.4 % for
`Z_K` (lab record, task 23).

**Valid when:** computed on the recorded pool of one segmented condition, not on a pool that has
already been reweighted.

### Shape significance, `Z_K`
*Also:* Z-score, shape verdict, `boltzmann`, `coherent`, `mixture`, `Z_γ`

The shape excess in units of its own measured noise floor, which says whether a departure from
Boltzmann stands above its noise and which way it points.

`Z_K` is the fourth-moment difference `K − K_null` divided by its noise floor, measured on the same
pool by resampling contiguous blocks of events together with the gas draw. A correctly calibrated
`Z_K` on a true null reads 0 ± 1; on real near-thermal hold windows it read −0.08 ± 0.73 (lab
record, task 23). `pyrometer.metric.classify` turns it into a verdict: `boltzmann` inside ±3,
otherwise `coherent` if negative and `mixture` if positive.

**Not to be confused with** a precise number. Its denominator is itself measured, so it
reproduces to 11 to 15 % run to run on one pool, and to 16.6 and 18.5 % across independent pools
on two ions (lab record, task 23), and the noise floor shrinks as the pool grows, so pools of
different size are not comparable.

**Where it enters:** `pyrometer.metric.assess`, `pyrometer.metric.classify`.

**Report as:** sign and order of magnitude only, with the settings it was computed at. Compare
conditions on `excess_K`.

**Valid when:** off the tail-heavy branch. On a gated temperature mixture `Z_K` falls as the
mixture deepens, and `classify` has returned `boltzmann` on the deepest gate in both recordings
of the gated set, at an `excess_K` of +0.086 and +0.087 (lab record, tasks 35 and 151), so there
not even its sign is safe.

### Collision-ensemble difference, `dT_coll`
*Also:* `T_coll_E`

The same shape signal in kelvin: the temperature of the collision-weighted ensemble minus that of
the ambient one.

`dT_coll = T_coll_E − T_amb_E`, where `T_coll_E = μ⟨s²⟩_coll / ((3 + x)k_B)` is the mean relative
energy of the correctly collision-weighted ensemble and `x` the hard-sphere fraction of the
collision rate. It is exactly zero on any Maxwellian ambient distribution, at any temperature and
ion mass, and its null is flat to ±0.1 K (lab record, task 08). Its sign follows the mechanism, as
`excess_K`'s does, and does not depend on the cross-section model, whereas its magnitude does.

**Where it enters:** `pyrometer.metric.assess`, and `pyrometer.physics.REPORTED["shape_diagnostic"]`.

**Report as:** kelvin, signed. Sub-kelvin differences need one shared gas draw between the two
temperatures (common random numbers), which `metric.assess` uses.

**Valid when:** computed on the recorded pool of one segmented condition, with the collision
cross-section model stated.

### Heterogeneity statistic, `Q_het`
*Also:* `Q_het(τ)`, heterogeneity spectrum

How much the ion's local temperature wanders from one time window to the next, after sampling
noise is removed.

`Q_het(τ)` is the squared coefficient of variation of the local temperature over tumbling
[windows](glossary.md#window) of length `τ`, with the sampling part of the between-window variance
estimated from each window's half-difference. That estimator books every fluctuation faster than
about half a window as noise, so it is blind to variation inside a window and errs toward
reporting too little heterogeneity. Read across a ladder of window lengths it separates a slow
wander (decaying over tens to hundreds of µs) from a condition change inside the file (flat) and
from no wander at all (zero).

**Not to be confused with** evidence that the drive is deterministic: a white-noise drive wanders
on a timescale far below the dwell windows and reads a low `Q_het` there (see the width licence).

**Where it enters:** `pyrometer.metric.heterogeneity`, `pyrometer.metric.heterogeneity_spectrum`,
and `pyrometer.metric.assess` when given a window.

**Report as:** dimensionless, with the window length it was taken at, or as a spectrum over
window lengths.

**Valid when:** the trajectory holds one ion. It windows on time of flight alone, so on a pool of
several ions it would add between-ion spread to the wander in time. At least three windows must
fit in the segment.

### Temperature heterogeneity, `CV_T`
*Also:* `CV_T²`, coefficient of variation of the local temperature

The spread of the ion's local temperature over time, as a fraction of its mean.

For a pool that is locally Maxwellian at a temperature that varies, `K = (5/3)(1 + CV_T²)`
exactly, so `Q_het` measured at a window is `CV_T²` at that timescale. Canonical internal width
breaks at `CV_T` of about 0.15 to 0.2 in both bath gases (lab record, task 17), i.e., at `Q_het`
of 0.0225 (`pyrometer.sc.Q_HET_WIDTH_THRESHOLD`) and above.

**Where it enters:** no function returns it by name. `pyrometer.metric.heterogeneity` returns its
square at a window, and `pyrometer.benchmark.mixture_ambient` takes it as the synthetic mixture's
parameter.

**Report as:** through `Q_het`, with the window.

**Valid when:** the pool is locally Maxwellian, which is the premise of the identity.

### Rate-matching temperature, `T_rate`
*Also:* `T_rate(E0)`

The temperature at which a thermal ensemble would dissociate at the same mean rate as the ion's
actual internal-energy distribution, at a stated threshold energy.

`T_rate(E0)` is the temperature at which a canonical distribution reproduces the ensemble-mean
microcanonical rate `⟨k(E)⟩` of the steady-state distribution, with the same RRKM rate model on
both sides so that every prefactor cancels. On a canonical distribution it equals `T_u`, and on a
wider one it sits above it by an amount that grows with the threshold. Across 13 Boltzmann and
coherent conditions it agreed with `T_u` to within −0.65 to +0.28 K at the lower of the two
Eyring terms the calibrant's measured dissociation kinetics carries, and to within 1.41 K at the
higher, which is the bound it is quoted at (lab record, tasks 16 and 148).

**Not to be confused with** `T_u`, which is a mean and says nothing about the tail a rate is
sensitive to.

**Where it enters:** no public entry point (lab record, task 16).

**Report as:** kelvin, with its threshold energy, its rate model and its effective sample size.
Rows with an effective sample size below 50 are not usable (lab record, task 16). Quote
`T_rate − T_u` beside `σ_u/σ_B` wherever a width is quoted and a barrier is known.

**Valid when:** read as a statement about the estimator's tail, since it is computed on the same
exogenous distribution `σ_u/σ_B` is. As a statement about the ion it needs the width licence.

## Tiers, band and licence

### Correction tier
*Also:* tier, `tier`, `tier_name`, one-tier rule, tier 3, per-condition correction, `f`

A label on every reported temperature saying which known errors have been removed from it.

Four rungs, each naming what it removes and what it leaves (`pyrometer.physics.CORRECTION_TIERS`).
Tier 0 is the recorded pool as the file writes it, and is prohibited for any reported
temperature. Tier 1 reweights the pool to ambient, removing the recording rule exactly; `T_amb_E`
lives here. Tier 2 adds the exogenous Monte Carlo and its recoil correction, and leaves the
exogenous-driving residual standing as the systematic band; it is the default for `T_u`. Tier 3
divides that residual out at the condition itself, `T_gas + (T_u − T_gas)/(1 + f)`, with `f`
measured against the self-consistent model at exactly that condition. The store holds 66 measured conditions (`pyrometer.sc.CORRECTIONS`),
all on one 2+ bradykinin trap guard axis flown in two geometries, every one on pre-collision
recordings. In the hold region, the geometry of record, whose case names begin `hold-`, 38 cover
every volt from 5 to 42 V; `f` runs from +3.08 to +4.80 % of the excess and is worth −3.2 to −22.3 K,
and all 38 are licensed and reach tier 3. One of them, 39 V, is licensed by replication rather than
by its own plateau: one of its two plateaus read above the bimodality ceiling, and four replicated
32 ms flights at that condition settled it under the same rule that decides the stock onset zone
(`pyrometer.sc.HOLD_REPLICATED`; lab record, tasks 171, 175 and 177). In the
stock potential arrays, 28 run from +3.75 to +5.10 % and are worth −3.4 to −36.5 K (lab record,
tasks 70 and 130). Eighteen of those, 5 to 42 V, are licensed and reach tier 3;
the ten between 43 and 65 V keep their measurement and not their licence, because replication
showed that the width licence's verdict there belongs to the draw rather than to the condition
(`pyrometer.sc.ONSET_ZONE_REALIZATION_DEPENDENT`, lab record, tasks 124 and 130), and `pyrometer.mc.resolve_tier`
returns tier 2 for them with that reason named. A condition outside the store can carry its
own measurement in a sidecar file read by `pyrometer.sc.load_correction`, passed as the `case`
wherever a store key is accepted; its recorded licence is the licence of record. How to measure
one, what it costs, and when to stop at tier 2 instead are the subject of the
[tier-3 guide](tier3-guide.md). A table or fit uses one tier for all of its points or none, because a slope reads the difference between points
and a correction applied to some points but not others moves it.

**Not to be confused with** an uncertainty. A tier says which errors are gone, and the band or the
correction's own uncertainty says how large what remains is.

**Where it enters:** `pyrometer.physics.CORRECTION_TIERS`, `pyrometer.physics.tier`,
`pyrometer.mc.tiered_report`, `pyrometer.mc.apply_tier`, `pyrometer.mc.resolve_tier`,
`pyrometer.mc.tiered_report_set`, `pyrometer.sc.correction`, `pyrometer.sc.load_correction`,
`pyrometer.sc.TIER3_DOMAIN`, `pyrometer.sc.domain_verdict`; the `tier`, `tier_name` and
`domain_warning` columns of `pyrometer.batch`.

**Report as:** the tier number and name beside every temperature, and one tier stated once for a
whole table or fit. An internal temperature is tier 2 at least, by construction.

**Valid when:** tier 3 needs both the width licence and a measurement for exactly this condition,
in the store or in the condition's own sidecar, and an explicit request for a tier a member of a
set cannot reach is refused rather than quietly downgraded. Time-resolved reports stop at tier 2 (`pyrometer.timeseries.TIER_CAP`),
because every stored correction was measured at steady state. Every correction was also measured
in N2 at 298 K, and that bath is tier 3's validated domain (`pyrometer.sc.TIER3_DOMAIN`). A
correction measured in another gas or at another `T_gas` (`pyrometer.sc.measure_correction` takes
both), or applied at another `T_gas`, is still reported at tier 3, with a warning: it is printed
when measured, written into the sidecar, carried in `pyrometer.mc.resolve_tier`'s per-case record
and reason and in the report's `domain_warning`, and raised once per call. Quote the warning beside
the number. The guard checks the bath only; it does not test the drive, whose band reads several
times wider on DC drift than on coherent driving (Systematic band, below), nor the ion's mass or
heat capacity, so a tier-3 number without a warning is still only as good as its licence.

### Systematic band
*Also:* the band, pooled band, tier-2 systematic, `dT_sys_lo_K`, `dT_sys_hi_K`

How much `T_u` is known to read high where no per-condition correction exists, stated beside it
rather than removed.

At tier 2, `T_u` overestimates the self-consistent model's steady state by +2.3 to +4.7 % (`pyrometer.sc.BAND`)
of the excess over the gas temperature, measured on coherent and Boltzmann-type synthetic
conditions at 485 K (`pyrometer.sc.BAND_NOTE`) of driving. In kelvin each end is
`−(T_u − T_gas) f / (1 + f)`, what a correction at that `f` would take off, so both ends are
negative. The band is not universal: it reads −3.1 % (`pyrometer.sc.BAND_NOTE`) on a temperature
mixture and rises to +12 to +14 % (`pyrometer.sc.BAND_NOTE`) on the DC drift arm near its ceiling.
Measured per condition, the residual starts to cross the band's ceiling above about 740 K of
driving in the stock potential arrays and at 785 K, the top of the licensed axis, in the hold
region (lab record, tasks 130 and 175), which is where tier 3 stops being a refinement and becomes
the right number.

**Not to be confused with** an error bar or a confidence interval, or with the signed systematic
of the survival-yield entries in the glossary.

**Where it enters:** `pyrometer.sc.BAND`, `pyrometer.sc.BAND_NOTE`, `pyrometer.mc.apply_tier`
(as `systematic_K`), and the `dT_sys_lo_K` and `dT_sys_hi_K` columns of `pyrometer.batch`.

**Report as:** two negative kelvin values beside a tier-2 `T_u`, labelled as a systematic, never
applied to it. Empty at tier 3, where a measured correction replaces it.

**Valid when:** the drive is coherent or near Boltzmann and below about 740 K of driving. It does
not hold for temperature mixtures or DC drift.

### Width licence
*Also:* licence, licensed, certified, exposed, indeterminate, undetermined, replicate-dependent, licence gates

The test a condition must pass before an internal-energy width near 1 counts as a width.

`pyrometer.sc.license_condition` runs two gates on one segmented condition, the heterogeneity gate
on the recorded pool and the bimodality gate on the ambient pool reached on the flight's
[ambient path](#ambient-path-ambient_path), and also refuses a pool whose shape verdict
is `mixture`. A condition passing everything is certified, and its i.i.d. width stands as a width (its
ordered width is a separate measurement, `pyrometer.sc.ORDERED_WIDTHS`; lab record, task 125). A
condition failing a gate is exposed, and its width stands only as an estimator reading until a
self-consistent measurement returns a true width or an indeterminate verdict. Across the 61 real
conditions of the project's benchmark registry the gates exposed 23. In the hold region, the
geometry of record, all 38 conditions flown on the 2+ bradykinin guard axis from 5 to 42 V are
licensed, 39 V by replication after one of its two plateaus was refused (lab record, tasks 171, 175
and 177); the onset zone above 42 V has not been gated there. In the stock potential arrays, on that axis's 34
conditions, 18 are licensed, 5 to 42 V, one is refused, 70 V, the fourteen from 43 to 55 V and at
65 V are undetermined because the verdict there is realization-dependent, and 60 V, refused on one
recording and licensed on another, is undetermined and unreplicated (lab record, tasks 54, 70, 124
and 130). Both gates presuppose a
deterministic drive and neither tests for one: a white-noise drive passes both at a true width of
1.50 to 1.54 in nitrogen (lab record, task 60). The licence is a condition on the second moment,
so the mean-valued temperatures do not move with it.

**Not to be confused with** a [gated guard](glossary.md#gated-guard) or the acquisition gate of the
kinetics entries.

**Where it enters:** `pyrometer.sc.license_condition`, `pyrometer.timeseries.segment_gate`, and the
`licensed` and `failing_gates` columns of `pyrometer.batch`.

**Report as:** licensed or not, with the failing gates named, beside any width or spread and
beside any tier-3 temperature.

**Valid when:** evaluated once per segmented condition, on one ion's trajectory, from a drive
known to be a programmed deterministic waveform. A segment too short for three of the longest
dwell windows, about 150 µs (lab record, task 98), leaves the heterogeneity gate undetermined
rather than failed, and a segment shorter than 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`)
leaves the bimodality gate undetermined, so the licence refuses it on its
`pool_spans_calibration_duration` reason (lab record, task 107). A single realization near the
onset of the bimodal regime is a single draw: on the 2+ bradykinin guard axis, replicated eight
times per volt from 44 to 55 V and at 65 V with 30 ms flights, the fraction of 3200 µs windows
above the ceiling rises smoothly from 0.14 to 0.47 with no step where the single-plateau verdicts
had changed sign, and realizations at one condition differ only by the scatter of their own
windows, so the licence's verdict there is undetermined rather than licensed or refused
(`pyrometer.sc.ONSET_ZONE_REALIZATION_DEPENDENT`, lab record, task 124).

### Heterogeneity gate
*Also:* `Q_het` gate

The licence's first gate: the local temperature must not wander on the timescales the ion's
internal energy can follow.

At the longest [dwell window](glossary.md#window), `Q_het` must sit at or below 0.00225 (`pyrometer.sc.Q_HET_LICENCE_MAX`),
an order of magnitude below the 0.0225 (`pyrometer.sc.Q_HET_WIDTH_THRESHOLD`) edge where canonical
width breaks, and it must decay across the dwell windows, which start at 8 µs (`pyrometer.sc.DWELL_MIN_US`)
on a ladder of 0.9 to 50 µs (`pyrometer.sc.DWELL_TAUS_US`).

**Not to be confused with** the whole licence. It cannot see internal energy following variation
inside the drive period, or a modulation of the drive envelope faster than the internal relaxation
time, and a condition can pass it at a true width well above 1.

**Where it enters:** `pyrometer.sc.license_condition` (its `Q_het_below_licence` and
`Q_het_decays_over_dwell_windows` reasons), `pyrometer.metric.heterogeneity_spectrum`.

**Report as:** the value at the longest dwell window beside its ceiling, and whether it decays.

**Valid when:** as for `Q_het`: one ion, and a segment long enough for the dwell windows.

### Bimodality gate
*Also:* ambient bimodality, `bimodality_ambient`

The licence's second gate: the velocity component along the drive axis, on the ambient pool, must
not be bimodal.

The side-to-centre density ratio of the [driven component](glossary.md#drive) on the ambient pool
must sit at or below its ceiling. A thermal component reads 1, and
licensed real pools read 1.00 to 1.19 (lab record, task 70), whereas a deterministic oscillation
that holds the ion near a fixed speed piles density at the turning points and reads well above the
ceiling (lab record, task 53). It catches the channels the heterogeneity gate cannot see.

The ceiling depends on the [ambient path](#ambient-path-ambient_path), because the statistic is
the maximum of a 61-bin histogram over its centre and that maximum is biased upward by bin noise,
which depends on how many rows the histogram was built from. On the de-weighting path the ratio is
read off a weighted resample of the recorded pool, repeat evaluations on one pool agree to 0.02
(lab record, task 53), and the ceiling is 1.2 (`pyrometer.sc.BIMODALITY_LICENCE_MAX`), the value
every verdict of record was judged against. On the time stream, which at its 0.05 µs interval
holds a tenth of the rows of a 3200 µs plateau's recording, the same statistic reads higher: on
54 paired flights of the two calibrants, by 0.005 where the resample reads exactly 1 and by about
0.03 at the ceiling's own level, where a ceiling of 1.2 would have refused two 70 V flights the
resample passes. The time stream's ceiling is therefore 1.23 (`pyrometer.sc.BIMODALITY_LICENCE_MAX_TIME`),
the collision stream's plus that offset, under which the two streams' verdicts agree on every one
of the 54 flights (lab record, task 138). `pyrometer.sc.bimodality_ceiling` gives the ceiling for a
path, and every licence record states the one it applied.

The ratio is a property of the pool's duration, not of its event count. The micromotion amplitude
follows where the ion sits, and the ion's position along the drive axis decorrelates over 45 to
500 µs, so a short pool sees a near-fixed amplitude and reads bimodal however many events it holds,
while a whole plateau thinned to a tenth of its events keeps its value (lab record, task 107). The
gate is therefore read only on a pool of at least 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`),
the plateau length its ceiling was set on; a shorter pool leaves it undetermined.

**Where it enters:** `pyrometer.sc.bimodality`, `pyrometer.sc.bimodality_ceiling`,
`pyrometer.sc.license_condition` (its `no_bimodal_driven_component` and
`pool_spans_calibration_duration` reasons, and `gates["max_bimodality"]`),
`pyrometer.timeseries.segment_gate`.

**Report as:** the ratio beside its ceiling, with the drive axis named, the pool's duration, and
the stream it was read on.

**Valid when:** the drive axis is known from the geometry, which a trajectory file does not
record, the pool spans the floor, and the reading is judged against the ceiling of its own
stream: the time-stream ceiling is calibrated for a 0.05 µs interval on a 3200 µs plateau, from
four flights at the level that matters, and a coarser interval would need its own. Near the onset of the bimodal regime the ratio on one
realization scatters across the ceiling at every pool length flown, so a verdict there is one
realization's, not the condition's (lab record, task 107); on the 2+ bradykinin guard axis that
zone is 44 to 65 V, measured by eight-fold replication, and the store carries it as undetermined
(lab record, task 124).
