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
shape diagnostics, and ends with the correction tiers, the systematic band and the condition
diagnostics that qualify every number above.

**Heading form.** The glossary's form, unchanged: one `###` heading per quantity, its symbols in
backticks after a comma, other names on an `*Also:*` line immediately below.

**Where a number comes from.** Every measured value quoted here carries its provenance. A value
that a `pyrometer` constant holds is followed directly by that constant's name in parentheses,
optionally with a unit or a percent sign between them, e.g. 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`).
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
moves `T_u` toward, or with `T_amb_E`, its mean-field limit: `T_u` reads below `T_amb_E` by a
small fraction of the excess that grows slowly with the driving, 0.3 % on average at 60 to
150 K of excess and 0.9 % above 450 K (lab record, tasks 23 and 241).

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
mean makes no claim about the width, and no diagnostic moves it. The systematic band that qualifies it was measured on coherent and Boltzmann-type
driving and does not transfer unchanged to temperature mixtures or to DC drift (see the
systematic band). In nitrogen, no tier and no band covers the
[rotation of the gas](glossary.md#rotation-of-nitrogen), which is neither modelled nor measured.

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

**Valid when:** read as the spread of the exogenous ensemble, which is what it is, and not as the
ion's own width. It comes from the same independently resampled driving as the i.i.d. width
below, and under its own time-ordered driving the ion's internal energy is wider, by the
[ordered width](#ordered-width).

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
[noise floor](glossary.md#noise-floor) of the ratio is 1.4 % (lab record, task 17).

**Not to be confused with** a measured true width. The exogenous estimator that produces it reads
0.985 to 1.008 on model pools whose true width is 1.23 to 1.96 (lab record, tasks 56 and 241), and
0.98 to 1.00 on the very pools whose ordered width is 1.3 to 2.2 (lab record, task 125), so a value
near 1 says the driving pool's shape is reproducible and is not evidence of a canonical width.
Also distinct from `sig_ratio_folded`, the phase-locked
width that `pyrometer.timeseries.ordered_width_report` gives on a programmed periodic drive.

**Where it enters:** `pyrometer.mc.steady_state_report` and `pyrometer.mc.tiered_report` (as
`sig_ratio`), from `pyrometer.data.HeatCapacity.sigma_canonical`. The batch queue does not report
it.

**Report as:** dimensionless, labelled as the i.i.d. width, with the canonical band stated and the
condition's drive-axis bimodality beside it as a diagnostic. It is a control on the estimator, and
the ion's width is the ordered width below; quote that where the condition has an entry.

**Valid when:** read as a statement about the exogenous estimator on this pool. No reading of it,
and no diagnostic beside it, makes it a statement about the ion's own width (lab record, task 230).

### Ordered width
*Also:* ordered driving, `pyrometer.sc.ORDERED_WIDTHS`, `width`, `floor`

The width of the ion's internal energy under its own time-ordered driving, which independent
resampling erases.

`σ_u/σ_B` at the raw mean for an ensemble of independent ions moved in the workbench's own
potential arrays by SIMION's hard-sphere dynamics, each ion's internal energy updated at the
condition's own collision rate on its current velocity with a plain Maxwell–Boltzmann partner,
i.e., the exogenous update carried in time (lab record, task 125). The instrument has nothing to
tune: its recorded-rule pool lands within 5.6 K of every benchmark row's `T_amb_E` on 27 conditions,
it reproduces the pooled bimodality, positional spreads and envelope statistics of the eight-fold
replicated conditions, and at zero field it reads the gas temperature within 1.1 K at a width of
1.00. On the 2+ bradykinin guard axis it reads 1.453 ± 0.065 at 5 V rising to 2.064 ± 0.229 at
43 V and 2.1 to 2.2 through the onset zone, 1.629 ± 0.111 at the resting condition, while the
exogenous estimator and a shuffled-ordering control read 0.97 to 1.00 on the same pools; the
inflation is the ordering alone and shows no step between the arm and the onset zone.

The same quantity can be read off a flight's [time stream](glossary.md#time-stream-row_is) without
re-simulating anything: the update fired at the file's own collision rate on the time-sampled
velocity, replicas sharing the one ion's drive, pooled uniformly in time over the plateau
(`pyrometer.timeseries.ordered_width_report` with the time stream, its `sig_ratio_pooled`). On the
five conditions of the two-stream pilot that reading reproduces the instrument above inside its
uncertainty, 1.752 against 1.731 ± 0.129 at 15 V, 2.002 against 1.997 ± 0.207 at 35 V, 2.168
against 2.133 ± 0.254 at 50 V and 1.579 against 1.576 ± 0.214 for ubiquitin at 25 V, and the entry
carries it as `time_stream` with its across-flight standard error. The collision stream driven one
update per recorded row reads 0.01 to 0.12 wider, because that drive is rate-weighted; it is not
the ordered width (lab record, tasks 134, 138 and 241).

The uncertainty quoted with a width is its move when the hard-sphere translation and the internal
coupling are scaled together by 0.7. On the hold region the two were scaled separately, on the same
flights with common random numbers, and each hold entry carries both parts as `split` (lab record,
task 196). For 2+ bradykinin at hold 25 V the width, 1.897 ± 0.186, moves by −0.137 and +0.044
with the internal coupling at 0.7 and 1.1 times its value and by −0.026 and +0.010 with
translation at 0.7 and 1.15 times; the coupling's lower move is 73 to 83 % of the quoted
uncertainty along the guard axis. For 6+ ubiquitin translation moves the width as much as the
coupling does. The two parts do not add exactly: their sum falls 8 to 15 % short of the combined
move, so the quoted uncertainty stays the measured combination.

Each hold entry also carries the range over which the internal coupling may differ from the
model's value, as `bracket` (lab record, task 239). Its lower edge is 0.7 times the model's value.
Its upper edge is full translational accommodation, 2`k` per collision against the model's
(3/2)`χk`, which is 1.35 to 1.37 times the model's value by case. The 2`k` does not depend on
which pseudo-atom fit is used; the multiple does, through the `χ` it is divided by. The width's
move at the upper edge was flown on the same flights, not extrapolated: +0.157 at hold 25 V beside
the −0.137 of the lower edge, and +0.050 at 5 V rising to +0.237 at 46 V. For 2+ bradykinin that
upper move is 0.81 to 0.97 of the quoted uncertainty, and for 6+ ubiquitin 0.46 to 0.67 of it. The
bracket changes neither the quoted uncertainty nor the split.

**Not to be confused with** the i.i.d. width above, a control on the estimator, or with
`sig_ratio_folded`, which is phase-locked at a programmed period, or with the collision-stream
replay's `sig_ratio_pooled_naive`. On the 2+ bradykinin guard axis the ordered mean sits 1 to 4 K
above the exogenous `T_u` (0.3 to 0.6 % of the excess from 25 V up, 1.6 % at 5 V), so no reported
temperature moves with it.

**Where it enters:** `pyrometer.sc.ORDERED_WIDTHS`, `pyrometer.sc.ordered_width`,
`pyrometer.sc.ORDERED_WIDTH_SPLIT`, `pyrometer.sc.ORDERED_WIDTH_BRACKET`,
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

Every ambient quantity, meaning `T_u`'s driver, `T_amb_E`, the drive-axis bimodality and the ordered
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
their value: the drive-axis bimodality, which reads a little higher on the time stream (see the
[drive-axis bimodality](#drive-axis-bimodality-bimodality_ambient)), and the ordered width, which the time stream gives as the pooled width of the
replay and the collision stream gives only as a rate-weighted reading (see the ordered width).

**Not to be confused with** the correction tier, which says what has been removed from a
temperature; the path says where its pool came from, and a number carries both.

**Where it enters:** `pyrometer.physics.ambient_source` chooses the pool; the `ambient_path`
key of `pyrometer.sc.diagnose_condition`'s diagnostics, `pyrometer.mc.recorded_pool_report`,
`pyrometer.timeseries.window_report` (per window and in its settings),
`pyrometer.timeseries.segment_diagnostics` and `pyrometer.sc.condition_clock`; `drive_path` on the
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
`pyrometer.sc.diagnose_condition`, which returns it with its contiguous-block bootstrap standard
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
*Also:* Z-score, shape class, `shape_class`, shape verdict, `boltzmann`, `coherent`, `mixture`, `Z_γ`

The shape excess in units of its own measured noise floor, which says whether a departure from
Boltzmann stands above its noise and which way it points.

`Z_K` is the fourth-moment difference `K − K_null` divided by its noise floor, measured on the same
pool by resampling contiguous blocks of events together with the gas draw. A correctly calibrated
`Z_K` on a true null reads 0 ± 1; on real near-thermal hold windows it read −0.08 ± 0.73 (lab
record, task 23). `pyrometer.metric.classify` turns it into a shape class: `boltzmann` inside ±3,
otherwise `coherent` if negative and `mixture` if positive. The shape class is one of the
[diagnostics](#diagnostics), and `mixture` fires the diagnostics warning.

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
on a timescale far below the dwell windows and reads a low `Q_het` there (lab record, task 60).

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
coherent conditions it agreed with `T_u` to within −0.75 to +0.26 K at the lower of the two
Eyring terms the calibrant's measured dissociation kinetics carries, and to within 1.57 K at the
higher, which is the bound it is quoted at (lab record, tasks 16 and 148).

**Not to be confused with** `T_u`, which is a mean and says nothing about the tail a rate is
sensitive to.

**Where it enters:** no public entry point (lab record, task 16).

**Report as:** kelvin, with its threshold energy, its rate model and its effective sample size.
Rows with an effective sample size below 50 are not usable (lab record, task 16). Quote
`T_rate − T_u` beside `σ_u/σ_B` wherever a width is quoted and a barrier is known.

**Valid when:** read as a statement about the estimator's tail, since it is computed on the same
exogenous distribution `σ_u/σ_B` is. It is not a statement about the ion's own tail, which under
time-ordered driving is wider (the [ordered width](#ordered-width)).

## Tiers, band and diagnostics

### Correction tier
*Also:* tier, `tier`, `tier_name`, one-tier rule, tier 3, per-condition correction, `f`

A label on every reported temperature saying which known errors have been removed from it.

Four rungs, each naming what it removes and what it leaves (`pyrometer.physics.CORRECTION_TIERS`).
Tier 0 is the recorded pool as the file writes it, and is prohibited for any reported
temperature. Tier 1 reweights the pool to ambient, removing the recording rule exactly; `T_amb_E`
lives here. Tier 2 adds the exogenous Monte Carlo and its recoil correction, and leaves the
exogenous-driving residual standing as the systematic band; it is the default for `T_u`. Tier 3
divides that residual out at the condition itself, `T_gas + (T_u − T_gas)/(1 + f)`, with `f`
measured against the self-consistent model at exactly that condition. The store holds 78 measured conditions (`pyrometer.sc.CORRECTIONS`),
70 on one 2+ bradykinin trap guard axis flown in two geometries and 8 of the 6+ ubiquitin test
ion, every one on pre-collision recordings, and every one reaches tier 3. In the hold region, the geometry of record, whose case
names begin `hold-`, 42 cover every volt from 5 to 46 V; `f` runs from +2.13 to +3.72 % of the
excess and is worth −2.4 to −19.7 K. Those from 43 to 46 V lie in the onset zone of the drive-axis
bimodality, and each stores the mean `f` of two realizations (lab record, tasks 171, 175, 177 and
190). In the stock potential arrays, 28 from 5 to 65 V run from +2.31 to +3.95 % and are worth
−2.1 to −29.4 K (lab record, tasks 70 and 130). The eight of the 6+ ubiquitin test ion, 5 to 40 V in 5 V steps in the hold region, run from +1.66 to +2.99 % and are worth −1.1 to −7.7 K (lab record, task 206). Every one was measured on the published pseudo-atom mass fit (Green and Prell, 2026), which
`pyrometer.sc.CORRECTIONS_FIT` names (lab record, task 241); the ubiquitin names carry the ion (`hold-UBQ-sweep-25V`, read by `pyrometer.sc.ion_of`), and `pyrometer.sc.measured_cases` returns the 2+ bradykinin axis unless another ion is asked for. `pyrometer.mc.resolve_tier` gives tier 3 to any
case with a measured `f`, with the reason "measured", and tier 2 only where none exists, with the
reason "no measured correction" (lab record, task 230). A condition outside the store can carry its
own measurement in a sidecar file read by `pyrometer.sc.load_correction`, passed as the `case`
wherever a store key is accepted; its diagnostics are judged on load exactly as a store entry's
are. How to measure
one, what it costs, and when to stop at tier 2 instead are the subject of the
[tier-3 guide](tier3-guide.md). A table or fit uses one tier for all of its points or none, because a slope reads the difference between points
and a correction applied to some points but not others moves it.

**Not to be confused with** an uncertainty. A tier says which errors are gone, and the band or the
correction's own uncertainty says how large what remains is.

**Where it enters:** `pyrometer.physics.CORRECTION_TIERS`, `pyrometer.physics.tier`,
`pyrometer.mc.tiered_report`, `pyrometer.mc.apply_tier`, `pyrometer.mc.resolve_tier`,
`pyrometer.mc.tiered_report_set`, `pyrometer.sc.correction`, `pyrometer.sc.load_correction`,
`pyrometer.sc.TIER3_DOMAIN`, `pyrometer.sc.domain_verdict`, `pyrometer.sc.diagnostics_warning`;
the `tier`, `tier_name`, `domain_warning` and `diagnostics_warning` columns of `pyrometer.batch`.

**Report as:** the tier number and name beside every temperature, and one tier stated once for a
whole table or fit. An internal temperature is tier 2 at least, by construction.

**Valid when:** tier 3 needs a measurement for exactly this condition, in the store or in the
condition's own sidecar, and an explicit request for a tier a member of a set cannot reach is
refused rather than quietly downgraded. What tier 3 leaves includes the model-class term of `f`,
how far `f` moves between the model's drive classes (`|tone − ou|`): at most 0.003 on the 6+
ubiquitin test ion in the hold region, the tone high by 0.005
to 0.017 on the 1+ arm class, and not measured on the 2+ bradykinin axis, where no surrogate is
accepted, so the nearest class's size, 0.005 to 0.017, stands for it there (`pyrometer.physics.CORRECTION_TIERS[3].leaves`; lab record, tasks 56 and 230).
Tiers 2 and 3 both leave a term that no tier removes: the speed at which the fit of the
pseudo-atom mass is read. The fit is the published one (Green and Prell 2026), read as its
authors' code reads it, at the speed of the ion in the frame of the gas. There
`T_u` sits 0.8 to 1.0 % (`pyrometer.physics.CORRECTION_TIERS[2].leaves`) of the excess below its
value at a constant mass. The self-consistent model reads the same fit at the same argument and is
lowered more, by 2.2 to 3.1 % (`pyrometer.physics.CORRECTION_TIERS[2].leaves`) of the excess where
the estimator, on the model's own pools, is lowered by 0.4 to 1.1 % (`pyrometer.physics.CORRECTION_TIERS[2].leaves`),
so `f` contains the
term: with the mass held constant in both models `f` falls from 0.026–0.036 to 0.008–0.017, and a
tier-3 temperature would be 2.2 to 3.1 % (`pyrometer.physics.CORRECTION_TIERS[3].leaves`) of the excess higher. The reason is that the fit enters
the balance of the self-consistent model twice: in the energy exchanged per collision, as in the
estimator, and in the rate at which collisions are accepted. With the fit read at the collision
speed in both models a tier-3 temperature is 6.8 to 9.4 K (`pyrometer.physics.CORRECTION_TIERS[3].leaves`) lower, but that model reads 7.7 K
below the bath at zero field, so the collision speed is not an alternative reading of the fit
(`pyrometer.physics.CORRECTION_TIERS[3].leaves`; lab record, tasks 197, 237 and 238).
A condition whose shape class is `mixture`, or whose `Q_het` at the longest dwell window lies
above 0.00225 (`pyrometer.sc.Q_HET_WARN_MAX`), keeps tier 3 and carries the
[diagnostics warning](#diagnostics-warning-diagnostics_warning). Time-resolved reports stop at tier 2 (`pyrometer.timeseries.TIER_CAP`),
because every stored correction was measured at steady state. Every correction was also measured
in N2 at 298 K, and that bath is tier 3's validated domain (`pyrometer.sc.TIER3_DOMAIN`). A
correction measured in another gas or at another `T_gas` (`pyrometer.sc.measure_correction` takes
both), or applied at another `T_gas`, is still reported at tier 3, with a warning: it is printed
when measured, written into the sidecar, carried in `pyrometer.mc.resolve_tier`'s per-case record
and reason and in the report's `domain_warning`, and raised once per call. Quote the warning beside
the number. The guard checks the bath only; it does not test the drive, whose band reads several
times wider on DC drift than on coherent driving (Systematic band, below), nor the ion's mass or
heat capacity, so a tier-3 number without a warning is still only as good as the drive model it
was measured with.

### Systematic band
*Also:* the band, pooled band, tier-2 systematic, `dT_sys_lo_K`, `dT_sys_hi_K`

How much `T_u` is known to read high where no per-condition correction exists, stated beside it
rather than removed.

At tier 2, `T_u` overestimates the self-consistent model's steady state by +1.5 to +3.1 % (`pyrometer.sc.BAND`)
of the excess over the gas temperature, measured on coherent and Boltzmann-type synthetic
conditions at 485 K (`pyrometer.sc.BAND_NOTE`) of driving. In kelvin each end is
`−(T_u − T_gas) f / (1 + f)`, what a correction at that `f` would take off, so both ends are
negative. The band is not universal: it reads −3.0 % (`pyrometer.sc.BAND_NOTE`) on a temperature
mixture and rises to +10 to +11 % (`pyrometer.sc.BAND_NOTE`) on the DC drift arm near its ceiling.
It was measured on the published pseudo-atom mass fit; numbers reported before that fit was adopted
used the fit of April 2025, on which the band read +2.3 to +4.7 % (`pyrometer.sc.BAND_NOTE`).
Measured per condition on 2+ bradykinin, the residual lies above the band's ceiling at every stored
guard voltage from 25 V up in the stock potential arrays, and at 22, 23 and every volt from 27 V up in the
hold region, i.e., from a `T_u` of about 580 to 610 K. That is 46 of the 78 stored conditions, 36 of
them by more than the correction's own uncertainty and none by more than 3.1 times it; the eight
6+ ubiquitin conditions all lie below the ceiling (`pyrometer.sc.CORRECTIONS`; lab record, task 241). Above that `T_u` tier 3
stops being a refinement and becomes the right number.

**Not to be confused with** an error bar or a confidence interval, or with the signed systematic
of the survival-yield entries in the glossary.

**Where it enters:** `pyrometer.sc.BAND`, `pyrometer.sc.BAND_NOTE`, `pyrometer.mc.apply_tier`
(as `systematic_K`), and the `dT_sys_lo_K` and `dT_sys_hi_K` columns of `pyrometer.batch`.

**Report as:** two negative kelvin values beside a tier-2 `T_u`, labelled as a systematic, never
applied to it. Empty at tier 3, where a measured correction replaces it.

**Valid when:** the drive is coherent or near Boltzmann and `T_u` is below about 580 K. It does
not hold for temperature mixtures or DC drift.

### Diagnostics
*Also:* condition diagnostics, `diagnostics`, `correction_diagnostics`, condition record, `legacy_licensed`

What one segmented condition's recorded pool says about its drive, reported beside its numbers and
gating none of them.

`pyrometer.sc.diagnose_condition` reads one segmented condition and returns, beside the drive
target `T_amb_E` with its block-bootstrap standard deviation and the placement `ω/ν_drag`, a
`diagnostics` block: the shape class (`pyrometer.metric.classify`, see `Z_K`), `Q_het` at the
dwell windows and whether it decays across them, the
[drive-axis bimodality](#drive-axis-bimodality-bimodality_ambient) on the ambient and on the
recorded pool with whether it is undetermined, the pool's span, its
[ambient path](#ambient-path-ambient_path) and the drive axis. Two of the readings can fire the one
[diagnostics warning](#diagnostics-warning-diagnostics_warning); nothing in the block refuses a
tier, a width or a spread. A stored or sidecar correction carries the block it was measured with
(the `diagnostics` of `pyrometer.sc.Correction`), and a tier-3 report carries it as `correction_diagnostics`.
Until lab record, task 231, these readings were the legs of a pass/fail width licence that decided
whether a condition could carry tier 3 and whether its width could be quoted; a file written then
still loads, its verdict kept as `legacy_licensed` and read by nothing (lab record, task 230).
Across the 78 stored conditions no entry fires the warning: every shape class is `boltzmann` or
`coherent`, and the largest `Q_het` at the longest dwell window is 0.57 of the warning's threshold.

**Not to be confused with** a test that the drive is deterministic. None of the readings is one: a
white-noise drive reads unremarkably on `Q_het` and on the bimodality at a true internal width of
1.60 to 1.66 in nitrogen (lab record, task 60). None of them touches the mean-valued temperatures
either.

**Where it enters:** `pyrometer.sc.diagnose_condition`, `pyrometer.sc.Correction` (its
`diagnostics`), `pyrometer.mc.tiered_report` (as `correction_diagnostics`),
`pyrometer.timeseries.segment_diagnostics`, and the `shape_class`, `Q_het_longest_window`,
`bimodality_ambient`, `bimodality_undetermined` and `diagnostics_warning` columns of
`pyrometer.batch`.

**Report as:** the shape class, `Q_het` at the longest dwell window, and the drive-axis bimodality
with its pool span and path, beside any width or spread and beside any tier-3 temperature, with the
warning quoted if one fired.

**Valid when:** read once per segmented condition, on one ion's trajectory. A segment too short for
three of the longest dwell windows, about 150 µs (lab record, task 98), leaves `Q_het` unread
there, and a segment shorter than 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`) leaves the
bimodality undetermined; neither stops a measurement.

### Dwell-window heterogeneity, `Q_het_longest_window`
*Also:* `Q_het_dwell`, `Q_het_dwell_max`, `Q_het_decays`

`Q_het` read on the windows the ion's internal energy can follow, the diagnostic of a temperature
that wanders within the condition.

The [heterogeneity statistic](#heterogeneity-statistic-q_het) taken on a ladder of 0.9 to 50 µs
(`pyrometer.sc.DWELL_TAUS_US`), of which the windows from 8 µs (`pyrometer.sc.DWELL_MIN_US`) up are
the dwell windows, 8, 20 and 50 µs. The value at the longest of them fires the diagnostics warning
above 0.00225 (`pyrometer.sc.Q_HET_WARN_MAX`), an order of magnitude below the 0.0225
(`pyrometer.sc.Q_HET_WIDTH_THRESHOLD`) edge where canonical width breaks. Whether it decays across
the dwell windows is reported and triggers nothing.

**Not to be confused with** the whole of the diagnostics. It cannot see internal energy following
variation inside the drive period, or a modulation of the drive envelope faster than the internal
relaxation time, which is what the drive-axis bimodality reads.

**Where it enters:** `pyrometer.sc.diagnose_condition` (its diagnostics' `Q_het_dwell`,
`Q_het_dwell_max`, `Q_het_longest_window` and `Q_het_decays`),
`pyrometer.metric.heterogeneity_spectrum`.

**Report as:** the value at the longest dwell window, and whether it decays.

**Valid when:** as for `Q_het`: one ion, and a segment long enough for the dwell windows.

### Drive-axis bimodality, `bimodality_ambient`
*Also:* ambient bimodality, `bimodality_recorded`, `bimodality_undetermined`

Whether the velocity component along the drive axis, on the ambient pool, is split into two peaks,
the sign of an ion held near a fixed speed by its drive.

The side-to-centre density ratio of the [driven component](glossary.md#drive) on the ambient pool
(`pyrometer.sc.bimodality`). A thermal component reads 1, and the 70 stored 2+ bradykinin conditions read 1.00
to 1.48, whereas a deterministic oscillation that holds the ion near a fixed speed piles density
at the turning points and reads well above 1 (lab record, task 53), as the eight stored 6+
ubiquitin conditions do, at 2.49 to 3.03 (lab record, task 206). It sees the channel `Q_het`
cannot: internal energy following the drive period itself. It is a diagnostic and fires nothing,
and no threshold is printed beside it; the values once used as ceilings, and their calibration, are
in the lab record (tasks 53, 57, 107 and 138).

The statistic is the maximum of a 61-bin histogram over its centre, and that maximum is biased
upward by bin noise, which depends on how many rows the histogram was built from, so the reading
depends on the [ambient path](#ambient-path-ambient_path). On the de-weighting path it is read off
a weighted resample of the recorded pool, and repeat evaluations on one pool agree to 0.02 (lab
record, task 53). On the time stream, which at its 0.05 µs interval holds a tenth of the rows of a
3200 µs plateau's recording, the same statistic reads higher: on 54 paired flights of the two
calibrants, by 0.005 where the resample reads exactly 1 and by about 0.03 near 1.2 (lab record,
task 138).

The ratio is a property of the pool's duration, not of its event count. The micromotion amplitude
follows where the ion sits, and the ion's position along the drive axis decorrelates over 45 to
500 µs, so a short pool sees a near-fixed amplitude and reads bimodal however many events it holds,
while a whole plateau thinned to a tenth of its events keeps its value (lab record, task 107). A
pool shorter than 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`), the plateau length the reading
was calibrated on, is marked undetermined. Near the onset of the bimodal regime a single
realization is a single draw: on the 2+ bradykinin guard axis, replicated with 30 ms flights from
43 to 55 V and at 65 V, the median reading rises from 1.00 to 1.15 with no step, and
realizations at one condition differ only by the scatter of their own windows; the replicated
readings are kept as data (`pyrometer.sc.BIMODALITY_REPLICATIONS`; lab record, tasks 124, 130 and
177).

**Where it enters:** `pyrometer.sc.bimodality`, `pyrometer.sc.diagnose_condition` (its
diagnostics' `bimodality_ambient`, `bimodality_recorded` and `bimodality_undetermined`),
`pyrometer.timeseries.segment_diagnostics`, which stamps the segment's reading on every window.

**Report as:** the ratio, with the drive axis named, the pool's duration, and the stream it was
read on, and "undetermined" on a pool shorter than 3200 µs.

**Valid when:** the drive axis is known from the geometry, which a trajectory file does not record,
and the pool spans 3200 µs. Readings are comparable only on the same stream at the same interval.

### Diagnostics warning, `diagnostics_warning`
*Also:* the warning

One sentence that a number carries when its window may pool conditions or be gated.

`pyrometer.sc.diagnostics_warning` fires on shape class `mixture`, or on `Q_het` at the longest
dwell window above 0.00225 (`pyrometer.sc.Q_HET_WARN_MAX`). Either says that the window may pool
conditions or be gated, where the tier-2 residual can change sign and a per-condition `f` is not
defined. It is a warning, never a refusal: tier 3 is kept, in the same way as for the domain
warning (lab record, tasks 225 and 230). A stored or sidecar correction judges it on load
(`pyrometer.sc.Correction.diagnostics_warning`), `pyrometer.mc.resolve_tier` carries it per case,
and `pyrometer.mc.apply_tier` stamps it on its record as `diagnostics_warning`. On the gated set of
record both triggers fire on all three files, with `Q_het` at 50 µs 7 to 61 times the threshold,
and no store entry fires (lab record, task 231). A `Q_het` that could not be read does not fire,
and the bimodality, the decay of `Q_het` and the pool's span trigger nothing.

**Not to be confused with** the domain warning, which says that a correction was measured or
applied outside the validated domain (`pyrometer.sc.TIER3_DOMAIN`), N2 at 298 K.

**Where it enters:** `pyrometer.sc.diagnostics_warning`, `pyrometer.sc.diagnose_condition` (as
`warning`), `pyrometer.sc.Correction.diagnostics_warning`, `pyrometer.mc.resolve_tier`,
`pyrometer.mc.apply_tier`, and the `diagnostics_warning` column of `pyrometer.batch`.

**Report as:** the warning text, whole, beside the number it qualifies.

**Valid when:** judged on one segmented condition; on a deliberately pooled window it is the
expected reading, not a fault of the file.
