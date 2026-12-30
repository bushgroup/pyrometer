# Reported quantities

This document defines the numbers pyrometer reports for a simulated ion: what each one is, how to
quote it, and under what condition it means what it says. The terms and symbols are those of the
manuscript that describes the package, cited here as "the manuscript". It is the companion to the
[glossary](glossary.md), which defines the words these entries use, and to the [reporting
guide](reporting-guide.md), which says which of these numbers to quote for a given condition and
which caveats travel with them. It is written for a mass spectrometrist who knows ion activation,
drift physics, and two-temperature theory and has not seen this project.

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

The order runs from the primary quantity, its residual-corrected form, and the widths, through the
comparison columns, to the shape diagnostics, and ends with the correction tiers, the systematic
band, and the condition diagnostics that qualify every number above.

**Heading form.** The glossary's form, unchanged: one `###` heading per quantity, its symbols in
backticks after a comma, other names on an `*Also:*` line immediately below.

**Where a number comes from.** A value that a `pyrometer` constant holds is followed directly by
the name of that constant in parentheses, optionally with a unit or a percent sign between them,
e.g. 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`). A range written as "A to B" is compared with
a pair, or with the smallest and largest members of a sequence. A single whole number beside a
collection is compared with its length, and a number beside text or an object is looked for in that
text. `tools/check_public.py` reads each such marker and checks that the prose value still equals
the constant at the precision printed, so a changed constant cannot leave a stale number behind. A
value that the manuscript or its Supporting Information carries cites it. Any other value was
measured during the development of the package and is stated without a citation.

## The primary quantity and its width

### Steady-state internal temperature, `T_u`
*Also:* `T_u_amb`, `T_u_K`, primary quantity

The temperature of the internal energy of the ion once the collisions its trajectory records have
driven it to a steady state, and the first number reported.

`T_u = U⁻¹(⟨u⟩_ss) / (1 + m_g/m_i)`, which is eq 9 of the manuscript, at every correction tier.
Velocities drawn from the [time-weighted pool](glossary.md#time-weighted-pool) drive a
collision-by-collision internal-energy update ([exogenous driving](glossary.md#exogenous-driving))
until the ensemble is stationary. The mean internal energy, `⟨u⟩_ss`, is converted to a temperature
through the caloric curve of the ion, `U(T)`, and divided by the recoil factor, which corrects for
the recoil that imposed velocities leave out. The steady-state mean depends on the velocities of
the ion through their mean-square speed, so the shape of the speed distribution cancels from `T_u`;
what shape does to the internal energy shows up in its width, `σ_u/σ_B`, below.

**Not to be confused with** the [residual-corrected
temperature](#residual-corrected-temperature-t_u_f) `T_u_f`, which is `T_u` with the measured
residual `f` divided out; with the internal temperature of the self-consistent model, which
`pyrometer.timeseries.model_series` names `T_int`; or with `T_cm`, its mean-field limit. `T_u`
reads below `T_cm` by a small fraction of the excess temperature, about 1 % (the manuscript), which
grows slowly with the driving, from 0.3 % on average at an excess temperature of 60 to 150 K to
0.9 % above 450 K.

**Where it enters:** `pyrometer.mc.steady_state_report` for the value itself,
`pyrometer.mc.tiered_report` for the record stamped with its tier,
`pyrometer.mc.recorded_pool_report` for the value with its error bar, and the `T_u_K` column of
`pyrometer.batch`. The key `T_u` means the same quantity in every record. In records written before
the package took the terms of the manuscript, `T_u` at tier 3 was the corrected value, now `T_u_f`,
and this quantity was `T_u_tier2`.

**Report as:** kelvin, stated at tier 2 (`pyrometer.physics.REPORTED["tier_default"]`), with
its error bar (next entry), `σ_T`, and `T_cm`. Beside it goes what is left in it: `T_u_f` and `f`
where the residual was measured at this condition, and otherwise the systematic band in kelvin.

**Valid when:** the pool is one segmented condition and the time average it drives from was reached
on one of the two paths the record states (`time_weighted_path`, [time-weighted
path](#time-weighted-path-time_weighted_path) below): the time stream of the flight, or collision
records that each carry the pre-collision velocity (`recording_side` `pre`), since the time weights
invert exactly that recording rule. On a post-collision file the reweighted `T_u` reads low by the
recording term, 5 to 6 % of the excess temperature at 1060 Da (Supporting Information). The mean
makes no claim about the width, and no diagnostic moves it. The systematic band that qualifies it
was measured on coherent and Boltzmann-type driving and does not transfer unchanged to temperature
mixtures or to DC drift (see the [systematic band](#systematic-band)). In nitrogen, no tier and no
band covers the [rotation of the gas](glossary.md#rotation-of-nitrogen), which is neither modelled
nor measured.

### Error bar of `T_u`, `T_u_sd`
*Also:* `T_u_ci95`, `T_u_sd_within`, `T_u_ci95_within`, `T_u_sd_K`, `T_u_ci95_K`, block-bootstrap interval, between-recording error, within-recording error, combined error, shard error

The statistical uncertainty of `T_u`: how far independent recordings of the same condition, of the
same length, would scatter, plus the Monte Carlo. The ensemble is run as independent shards
(`pyrometer.shard.N_SHARDS`), each driven from its own contiguous-block bootstrap resample of the
recording, and the spread between shards is split into a recording term and a Monte Carlo term
(`pyrometer.mc.combined_error`). The bootstrap only sees variance inside the recording's own
blocks. A single trapped ion's energy moves back and forth between its lateral and its board-normal
motion in episodes of tens to hundreds of microseconds, and so the time average `⟨v²⟩` stays weakly
correlated over those times. The recording term is therefore scaled by
`pyrometer.mc.between_factor(span_us, n_blocks)`, which is read off a measured curve of variance
against averaging time (`pyrometer.mc.BETWEEN_CURVE`). In variance the factor is 1.65 for a 436 µs
recording in 50 blocks and 1.53 for a 100 µs window in 10. `T_u` itself is the pooled estimate over
all shards. `T_u_ci95` is its 95 % half-width, from a Student t with the degrees of freedom the two
terms carry.

The curve was measured on 34 stationary conditions of the 2+ bradykinin test ion and then tested on
independent recordings of 6+ ubiquitin, which played no part in setting it. On 8 × 7 recordings of
436 µs the observed scatter of `T_u` was 0.81 of the calibrated variance (the uncalibrated
bootstrap read 1.34), and 95 % intervals covered 0.95 of recordings. On 8 × 32 windows of 100 µs
the ratio was 1.15 (uncalibrated, 1.76). Past 640 µs (`pyrometer.mc.BETWEEN_L_MAX_US`) the curve is
held at its last value. That is an assumption, not a measurement, and `between_extrapolated` flags
every result that rests on it.

**Not to be confused with** the within-recording error `T_u_sd_within`: the same calculation
without the factor. It understates the scatter between independent recordings, by a factor of about
1.3 in standard deviation at 436 µs and 50 blocks (Supporting Information). It is what
`recorded_pool_report` returns when it is not told the duration of the recording, and `error_kind`
says which of the two a result carries. Also not to be confused with `T_u_f_sd`, the error bar of
`T_u_f`, with `σ_T`, a spread across ions, or with the systematic band, which it does not include.

**Where it enters:** `pyrometer.mc.recorded_pool_report` with `span_us` (`T_u_sd`, `T_u_ci95`,
`T_u_sd_within`, and the split in `error`), and `pyrometer.timeseries.window_report` per window,
at the window's own length. The `T_u_sd_K`, `T_u_ci95_K`, `T_u_sd_rec_K`, and `T_u_sd_mc_K`
columns of `pyrometer.batch` are still the within-recording error, and are named as such where
quoted.

**Report as:** kelvin, beside `T_u`, at every tier. Pass the duration of the recording, and say so
when `between_extrapolated` is set. It belongs to `T_u` alone and is never scaled. Where a residual
was measured, `T_u_f` carries its own pair, `T_u_f_sd` and `T_u_f_ci95`.

**Valid when:** the recording is one segmented condition, with the same conditions as `T_u`, on
the device the curve was measured on. The curve covers two ions and one travelling-wave device
with guard electrodes, in 3 Torr N₂; another device or pressure needs its own. The factor is
taken as known and uniform across conditions. On 2+ bradykinin the slowest exchanges, and the
largest factors, were at the weakest guard voltages, a trend the uniform curve does not follow.
The error reads high where the recording's own noise is below one shard's Monte Carlo noise, which
happens on long recordings of weakly driven ions, and it is then conservative.

### Residual-corrected temperature, `T_u_f`
*Also:* tier-3 temperature, corrected `T_u`, `T_u_corrected`, `T_u_f_sd`, `T_u_f_ci95`, `f`

`T_u` with the residual of imposed velocities divided out, where that residual was measured at the
same condition.

`T_u_f = T_gas + (T_u − T_gas)/(1 + f)`, which is eq 10 of the manuscript. The
[residual](glossary.md#residual-f) `f` is how far `T_u` reads above the temperature of the
self-consistent model, as a fraction of the excess temperature of that model. A tier-3 record
carries `T_u_f` and `f` beside `T_u`, which stays eq 9, and `dT_correction_K` is `T_u_f − T_u`.
`T_u_f_sd` and `T_u_f_ci95` are `T_u_sd` and `T_u_ci95` divided by `1 + f`, because the residual
scales the excess temperature. On the stored conditions `T_u_f` is 1.1 to 29.4 K
(`pyrometer.physics.CORRECTION_TIERS[3].removes`) below `T_u`.

**Not to be confused with** `T_u`, or with the temperature of the self-consistent model itself:
`T_u_f` starts from the recorded velocities of the condition, and the model supplies only `f`.

**Where it enters:** `pyrometer.mc.apply_tier`, `pyrometer.mc.tiered_report`, and
`pyrometer.mc.recorded_pool_report`, which add `T_u_f`, `f`, `T_u_f_sd`, and `T_u_f_ci95` to a
record only at tier 3; `pyrometer.sc.Correction.apply`. Below tier 3 the keys are absent. The rows
of `pyrometer.batch` are all tier 2 and do not carry it.

**Report as:** kelvin, tier 3, with `f`, `T_u_f_sd` or `T_u_f_ci95`, and the uncertainty of the
correction (`correction_sd_K`), which the error bar does not include, and beside the `T_u` it was
obtained from. A table or fit uses `T_u_f` for all of its points or for none. In the manuscript it
is the temperature axis of the rates.

**Valid when:** `f` was measured for exactly this condition, in the store or in its own sidecar,
and inside the validated domain, N2 at 298 K; outside it the number carries the domain warning. It
inherits every condition of `T_u`, and what tier 3 leaves (see the [correction
tier](#correction-tier)) is still in it.

### Internal temperature spread, `σ_T`
*Also:* `sigma_T`, `sigma_T_spread_K`, ion-to-ion spread

How far the internal temperature differs from one ion to the next in the steady-state ensemble.

`σ_T = σ_u / C(T)`, the standard deviation of the steady-state internal energy over the simulated
ensemble divided by the [heat capacity](glossary.md#heat-capacity-ct) of the ion at the
steady-state temperature. It is a physical spread with no counterpart in the relative-speed method.
Unlike `T_u`, it inherits the uncertainty of the heat capacity directly: the within-class spread of
the peptide profile is 13 % at 500 K.

**Not to be confused with** a standard error of `T_u`. It describes the ensemble, not how well its
mean is known.

**Where it enters:** `pyrometer.mc.steady_state_report`, `pyrometer.mc.tiered_report`, and the
`sigma_T_spread_K` column of `pyrometer.batch`.

**Report as:** kelvin, labelled as a spread, beside `T_u`, with the heat-capacity profile named.
Tier 3 corrects the mean only, so `σ_T` is the same at either tier.

**Valid when:** read as the spread of the exogenous ensemble, which is what it is, and not as the
width of the ion. It comes from the same independently resampled driving as the resampled width
below, and under its own time-ordered drive the internal energy of the ion is wider, by the
[chronological width](#chronological-width).

### Width ratio, `σ_u/σ_B`
*Also:* `sig_ratio`, `sigma_u/sigma_Boltzmann`, `σ_u`, resampled width, i.i.d. width, canonical width `σ_u/σ_B`

The standard deviation of the internal energy of the ion relative to that of a thermal ensemble
with the same mean; 1 means that the ensemble is as narrow as a canonical one.

`σ_u` is the standard deviation of the steady-state internal energy, and `σ_B = √(k_B T² c(T))` is
the [canonical width](glossary.md#canonical-width-σ_b), i.e., that of a [canonical
distribution](glossary.md#canonical-distribution) at the same temperature. The ratio depends on how
the internal-energy model is supplied with velocities. `sig_ratio` is the **resampled width**: the
recorded velocities are resampled independently, as they are for `T_u`, so the input has the
recorded distribution and no time structure. It is a control, and it reads near 1 on every real
condition measured, 0.971 to 1.015 with a mean of 0.992 on the flights of the manuscript. The width
under the time-ordered drive of the ion itself is the [chronological width](#chronological-width)
below. Read the canonical band as ±0.015, which is how far repeat runs at different ensemble sizes
and random streams scatter. The single-run [noise floor](glossary.md#noise-floor) of the ratio is
1.4 % (Supporting Information).

**Not to be confused with** a measured true width. The exogenous estimator that produces it reads
0.985 to 1.008 on model pools whose true width is 1.23 to 1.96 (true widths in the Supporting
Information), and 0.98 to 1.00 on the very pools whose chronological width is 1.3 to 2.2, so a
resampled width near 1 says that the shape of the recorded pool does not reach the internal energy
and is not evidence of a canonical width. Also distinct from `σ_B` itself, which is the canonical
width, and from `sig_ratio_folded`, the phase-locked width that
`pyrometer.timeseries.chronological_width_report` gives on a programmed periodic drive.

**Where it enters:** `pyrometer.mc.steady_state_report` and `pyrometer.mc.tiered_report` (as
`sig_ratio`), from `pyrometer.data.HeatCapacity.sigma_canonical`. The batch queue does not report
it.

**Report as:** dimensionless, labelled as the resampled width, with the canonical band stated and
the drive-axis bimodality of the condition beside it as a diagnostic. It is a control on the
estimator, and the width of the ion is the chronological width below; quote that where the
condition has an entry.

**Valid when:** read as a statement about the exogenous estimator on this pool. No reading of it,
and no diagnostic beside it, makes it a statement about the width of the ion.

### Chronological width
*Also:* ordered width, ordered driving, `pyrometer.sc.CHRONOLOGICAL_WIDTHS`, `width`, `floor`

The width ratio of the ion when it is supplied with its own velocities in the order in which they
occurred, which independent resampling erases, and the width that is reported for the ion.

`σ_u/σ_B` from a [chronological replay](glossary.md#chronological-replay), at the mean before the
recoil correction: an ensemble of independent ions is moved in the potential arrays of the
workbench by the hard-sphere dynamics of SIMION, and the internal energy of each ion is updated at
the collision rate of the condition on its current velocity with a plain Maxwell–Boltzmann partner,
i.e., the exogenous update carried in time. The replay has nothing to tune. Its recorded-rule pool
lands within 5.6 K of the `T_cm` of every benchmark condition, on 27 conditions, it reproduces the
pooled bimodality, positional spreads, and envelope statistics of the eight-fold replicated
conditions, and at zero field it reads the gas temperature within 1.1 K at a width of 1.00. For 2+
bradykinin in the hold region it reads 1.44 ± 0.06 at 5 V and rises to 2.01 ± 0.22 at 35 V, whereas
the shuffled control on the same conditions reads 0.991 to 1.000 (the manuscript). In the stock
potential arrays it reads 1.453 ± 0.065 at 5 V, 2.064 ± 0.229 at 43 V, 2.1 to 2.2 through the onset
zone, and 1.629 ± 0.111 at the resting condition (Supporting Information). The additional width is
due to the time ordering alone, and it shows no step on entering the onset zone.

The same quantity can be read off the [time stream](glossary.md#time-stream-row_is) of a flight
without simulating anything again, by the [chronological replay of one
flight](glossary.md#chronological-replay-of-one-flight): the update is fired at the collision rate
of the file on the time-sampled velocity, the members of the ensemble share the drive of the one
ion, and the result is pooled uniformly in time over the plateau
(`pyrometer.timeseries.chronological_width_report` with the time stream, its `sig_ratio_pooled`).
On the five conditions that were recorded both ways that reading reproduces the chronological
replay inside its uncertainty, 1.752 against 1.731 ± 0.129 at 15 V, 2.002 against 1.997 ± 0.207 at
35 V, 2.168 against 2.133 ± 0.254 at 50 V, and 1.579 against 1.576 ± 0.214 for ubiquitin at 25 V,
and the entry carries it as `time_stream` with its across-flight standard error. The collision
records driven one update per record read 0.01 to 0.12 wider, because that drive is rate-weighted;
that reading is not the chronological width.

The uncertainty quoted with a width is its move when the hard-sphere translation and the internal
coupling are scaled together by 0.7. In the hold region the two were scaled separately, on the same
flights with common random numbers, and each hold entry carries both parts as `split`. For 2+
bradykinin at 25 V in the hold region the width, 1.897 ± 0.186, moves by −0.137 and +0.044 with the
internal coupling at 0.7 and 1.1 times its value and by −0.026 and +0.010 with translation at 0.7
and 1.15 times; the lower move of the coupling is 73 to 83 % of the quoted uncertainty along the
guard axis. For 6+ ubiquitin translation moves the width as much as the coupling does. The two
parts do not add exactly: their sum falls 8 to 15 % short of the combined move, so the quoted
uncertainty stays the measured combination.

Each hold entry also carries the range over which the internal coupling may differ from the value
of the model, as `bracket` (Supporting Information). Its lower edge is 0.7 times the value of the
model. Its upper edge is full translational accommodation, 2`k` per collision against the (3/2)`χk`
of the model, which is 1.35 to 1.37 times the value of the model by case. The 2`k` does not depend
on which pseudo-atom fit is used; the multiple does, through the `χ` it is divided by. The move of
the width at the upper edge was simulated on the same flights, not extrapolated: +0.157 at 25 V
beside the −0.137 of the lower edge, and +0.050 at 5 V rising to +0.237 at 46 V. For 2+ bradykinin
that upper move is 0.81 to 0.97 of the quoted uncertainty, and for 6+ ubiquitin 0.46 to 0.67 of it.
The bracket changes neither the quoted uncertainty nor the split.

**Not to be confused with** the resampled width above, a control on the estimator, with
`sig_ratio_folded`, which is phase-locked at a programmed period, or with `sig_ratio_pooled_naive`,
the pooled reading of a replay of collision records. On the 2+ bradykinin guard axis in the stock
potential arrays the mean of the replay sits 1 to 4 K above `T_u` (0.3 to 0.6 % of the excess
temperature from 25 V up, 1.6 % at 5 V), so no reported temperature moves with it.

**Where it enters:** `pyrometer.sc.CHRONOLOGICAL_WIDTHS`, `pyrometer.sc.chronological_width`,
`pyrometer.sc.CHRONOLOGICAL_WIDTH_SPLIT`, `pyrometer.sc.CHRONOLOGICAL_WIDTH_BRACKET`,
`pyrometer.sc.CHRONOLOGICAL_WIDTH_NOTE`; on a flight with a time stream,
`pyrometer.timeseries.chronological_width_report`.

**Report as:** `width ± unc` beside the resampled width (`resampled`) wherever the condition has an
accepted entry (20 of 27 in the stock potential arrays and 31 of 31 in the hold region); where it
has none, the `floor` of the entry with its verdict. The uncertainty is the three-seed scatter in
quadrature with the collision-rate, span, and integrator rungs. A time-stream reading is quoted as
such, with its path stated.

**Valid when:** the entry is `accepted`: at most 0.5 % of the model's ions reached an electrode in
2 ms, the shuffled control is inside 1 ± 0.03, and the pooled-reference gates on shape and position
pass. The replay carries no recoil feedback from the internal state to the velocity (its pure-tone
width agrees with that of the self-consistent model to 5 %), and in the stock potential arrays its
spread normal to the boards is 7 to 10 % wider than that of the flights, 20 % at 70 V.

## Comparison columns

### Time-weighted path, `time_weighted_path`
*Also:* ambient path, `ambient_path`, time-stream path, de-weighting path, reweighting path

Which of the two records of a flight a time average was read from, stated with the number.

Every time average, meaning the driver of `T_u`, `T_cm`, the drive-axis bimodality, and the drive
of the chronological replay of one flight, is a mean over the [time-weighted
pool](glossary.md#time-weighted-pool), and a flight gives that pool two ways. On the **time
stream** path the companion file of the flight is read and the mean is a plain mean over the
sampled velocities, each row weighted by the `ticks` it stands for; the sample is the velocity the
step flew with, which makes it the time average, and nothing is reweighted. On the **de-weighted
collision stream** path, the only path a flight without a companion allows, the collision records
are reweighted by the inverse of the hard-sphere recording rate, which inverts the recording rule
exactly for any velocity distribution given one record per collision carrying the pre-collision
velocity, at a cost of a few percent of effective sample size and with the flown gas inside the
weight. The two are the same number: paired over 54 flights the time-stream `T_cm` minus the
reweighted one is within 0.03 % of `T_cm` in central value at every condition (Supporting
Information), and `T_u` follows its pool one for one. What differs is what a reader must be told,
and that sentence is held per path in `pyrometer.physics.TIME_WEIGHTED_PATHS`. Two things are
path-dependent in their calibration rather than their value: the drive-axis bimodality, which reads
a little higher on the time stream (see the [drive-axis
bimodality](#drive-axis-bimodality-bimodality_time_weighted)), and the [chronological
width](#chronological-width), which the time stream gives as the pooled width of the replay and the
collision stream gives only as a rate-weighted reading.

**Not to be confused with** the correction tier, which says what has been removed from a
temperature; the path says where its pool came from, and a number carries both.

**Where it enters:** `pyrometer.physics.time_weighted_source` chooses the pool; the
`time_weighted_path` key of `pyrometer.sc.diagnose_condition`'s diagnostics,
`pyrometer.mc.recorded_pool_report`, `pyrometer.timeseries.window_report` (per window and in its
settings), `pyrometer.timeseries.segment_diagnostics` and `pyrometer.sc.condition_clock`;
`drive_path` on the records of the chronological replay of one flight; the `time_weighted_path` and
`n_time_rows` columns of `pyrometer.batch`.

**Report as:** once per table or fit, in words: "time averages on the time stream" or "time
averages by reweighting the recorded pool", with the corresponding sentence of
`pyrometer.physics.TIME_WEIGHTED_PATHS` where the method is described. A table mixes paths only
with the path of each row stated.

**Valid when:** on the time stream, the companion is that of the same flight (`pyrometer.traj.pair`
checks the tie before anything is read) and its `dt` is small against the motion of the ion,
0.05 µs in the data sets of this project; on the de-weighting path, as for `T_cm`. The shape
diagnostics, the collision leg of `dT_coll`, the event rate, and `T_rs` are not time averages and
stay on the collision stream on both paths.

### Center-of-mass temperature, `T_cm`
*Also:* ambient mean-energy temperature, `T_amb_E`, `T_cm_K`, `T_cm_sd_K`, comparability column

The temperature of the mean relative kinetic energy of collisions in the center-of-mass frame,
taken on the time-weighted pool, and the column that makes a result comparable with two-temperature
theory.

`T_cm = μ⟨s²⟩ / (3k_B)`, which is eq 8 of the manuscript, with `μ` the ion–gas reduced mass and the
mean a time average. It is what two-temperature theory and the treatment of Wannier mean by an
effective temperature, and it is the [mean-field](glossary.md#mean-field-update) limit of the
internal temperature. It lives at tier 1 (`pyrometer.physics.CORRECTION_TIERS[1].level`), the
reweighted pool with nothing modelled downstream.

**Not to be confused with** the other two quantities that carry Wannier's name (see
[effective temperature](glossary.md#effective-temperature)), or with the same second moment taken
on the recorded pool, `T_pipe_E` in the code, which estimates no ensemble temperature: it is
`T_cm` plus the recording bias.

**Where it enters:** `pyrometer.physics.T_mean_energy`, `pyrometer.sc.T_cm_from_v2`, and
`pyrometer.sc.diagnose_condition`, which returns it with its contiguous-block bootstrap standard
deviation and the path it was read on; the `T_cm_K`, `T_cm_sd_K`, and `time_weighted_path`
columns of `pyrometer.batch`.

**Report as:** kelvin, tier 1, always beside `T_u`, with its block-bootstrap standard deviation,
which is a within-recording error and understates the scatter between independent recordings by
about 1.3 times at 436 µs and 50 blocks (see the [error bar of `T_u`](#error-bar-of-t_u-t_u_sd),
whose calibration it does not carry), and with its [time-weighted
path](#time-weighted-path-time_weighted_path) stated once per table.

**Valid when:** the pool is one segmented condition and the time average was reached on a stated
path: a plain `ticks`-weighted mean over the time stream of the flight, or the time-weighted pool,
its collision records carrying the pre-collision velocity (`recording_side` `pre`). The two paths
give the same number to 0.03 % of `T_cm` ([time-weighted
path](#time-weighted-path-time_weighted_path)). On a post-collision recording, which is what the
marker recording of SIMION with the stock hard-sphere program writes, the reweighting returns a
value low by the energy the ion has on average just lost to the gas: 5 to 6 % of the excess
temperature at 1060 Da (Supporting Information) and 0.7 % at 8600 Da, a closed-form property of the
collision kernel and the masses, the same on coherent and Boltzmann-type driving. Such a value is
not `T_cm`; it is quoted with that term stated. `T_cm` is blind to distribution shape by
construction, which is what makes it the right comparison column and the wrong primary.

### Relative-speed temperature, `T_rs`
*Also:* `T_lsq`, least-squares temperature, relative-speed method, least-squares Boltzmann fit, published fit, continuity column

The temperature of the relative-speed method, i.e., of the Maxwell–Boltzmann curve that best fits
the relative-speed distribution, kept so a number can be set beside prior work.

`pyrometer.physics.relative_speed_fit` fits a [Maxwell–Boltzmann speed
distribution](glossary.md#maxwellboltzmann-speed-distribution) by least squares to the histogram of
relative speeds on a fixed grid, transcribed from the published pipeline. It models no internal
energy. On the recorded pool it carries the one-sided recording bias: on pre-collision files and
the 4000 m s⁻¹ grid, `T_rs − T_cm` is +4.6 K for 6+ ubiquitin at 5 V guard and +24 K at 25 V guard,
both in the hold region (Supporting Information), +31 K for 1+ bradykinin at 25 V guard in the
stock potential arrays, and +337 K (`pyrometer.physics.CORRECTION_TIERS[0].leaves`) at the hardest
real condition measured, in the hold region, against +319 K in the stock potential arrays. Two
properties of the fit matter at the kelvin level. Its default grid stops at 2000 m s⁻¹, which drops
the tail of a hot condition and reads `T_rs` 11.5 K high at 1422 K; `pyrometer.metric.assess`
always fits on that grid. Its thermal gas partners are a random draw, which in the unseeded
published code gives a run-to-run standard deviation of 0.35 to 0.53 K; `relative_speed_fit` seeds
it.

**Not to be confused with** a temperature of the internal energy of the ion.

**Where it enters:** `pyrometer.physics.relative_speed_fit`,
`pyrometer.physics.relative_speed_grid`.

**Report as:** a column for continuity with published values, fitted on the recorded pool as they
are, with its recording bias `T_rs − T_cm` stated beside it and the fit grid named. Published
values are fits on post-collision records, the marker recording of the stock program; on a
pre-collision file the same fit reads higher by 1.3 to 1.4 times the recording term at 1060 Da, so
the column is the fit on the collision records of the file itself, and a comparison with a
published number names the recording side of each. It is never the answer and never goes beside a
shape claim. It is the only reported temperature taken from the recorded pool, i.e., at tier 0:
published values are recorded-pool fits, and the column exists to be set beside them. The same fit
on the time-weighted pool matches no published number and adds little to `T_cm`; where one is
shown, label it as a comparison.

**Valid when:** the grid covers the tail, i.e., a fit extended to 4000 m s⁻¹ above about 1000 K,
and the value is compared only with values fitted on the same pool.

## Shape diagnostics

### Shape excess, `excess_K`
*Also:* fractional shape excess, fourth-moment excess, shape of the recorded pool, `γ_s`, `K_null`, `β_null`, `Q_shape`

How far the relative-speed distribution's tails depart from those of a Boltzmann distribution
drawn on the same pool, and the shape number conditions are compared on.

`excess_K = (K − K_null) / (5/3)`, where `K` is the [fourth-moment
ratio](glossary.md#fourth-moment-ratio-k) of the recorded pool and `K_null` the same statistic on a
Maxwellian ion that would have produced that pool, drawn through the same recording rule, so the
recording bias cancels between the two. Negative is tail-deficient, the signature of a coherent
drive; positive is tail-heavy, the signature of a temperature mixture. For a locally Maxwellian
mixture it equals `CV_T²` exactly, which splits it into a part explained by wander in time,
`Q_het`, and the instantaneous remainder, `Q_shape = excess_K − Q_het`.

**Not to be confused with** the [excess temperature](glossary.md#excess-temperature-δt) `ΔT`, a
temperature above the gas temperature, which the record of `pyrometer.mc.apply_tier` carries in
kelvin as `dT_K` and carried as `excess_K` before the package took the terms of the manuscript.

**Where it enters:** `pyrometer.metric.assess`.

**Report as:** dimensionless and signed, with the metric settings it was computed at. It carries no
measured quantity in its denominator, which is why it is the comparison statistic: along a
physically smooth voltage axis it scatters by 1.6 %, against 5.5 % for `dT_coll` and 11.4 % for
`Z_K` (Supporting Information).

**Valid when:** computed on the recorded pool of one segmented condition, not on a pool that has
already been reweighted.

### Shape significance, `Z_K`
*Also:* Z-score, shape class, `shape_class`, shape verdict, `boltzmann`, `coherent`, `mixture`, `Z_γ`

The shape excess in units of its own measured noise floor, which says whether a departure from
Boltzmann stands above its noise and which way it points.

`Z_K` is the fourth-moment difference `K − K_null` divided by its noise floor, measured on the same
pool by resampling contiguous blocks of events together with the gas draw. A correctly calibrated
`Z_K` on a true null reads 0 ± 1; on real near-thermal windows it read −0.08 ± 0.73.
`pyrometer.metric.classify` turns it into a shape class: `boltzmann` inside ±3, otherwise
`coherent` if negative and `mixture` if positive. The shape class is one of the
[diagnostics](#diagnostics), and `mixture` fires the diagnostics warning.

**Not to be confused with** a precise number. Its denominator is itself measured, so it reproduces
to 11 to 15 % run to run on one pool (Supporting Information), and to 16.6 and 18.5 % across
independent pools on two ions, and the noise floor shrinks as the pool grows, so pools of different
size are not comparable.

**Where it enters:** `pyrometer.metric.assess`, `pyrometer.metric.classify`.

**Report as:** sign and order of magnitude only, with the settings it was computed at. Compare
conditions on `excess_K`.

**Valid when:** off the tail-heavy branch. On a gated temperature mixture `Z_K` falls as the
mixture deepens, and `classify` has returned `boltzmann` on the deepest gate in both recordings
of the gated set, at an `excess_K` of +0.086 and +0.087, so there
not even its sign is safe.

### Collision-ensemble difference, `dT_coll`
*Also:* `T_coll_E`

The same shape signal in kelvin: the temperature of the collision-weighted ensemble minus that of
the time average.

`dT_coll = T_coll_E − T_cm`, where `T_coll_E = μ⟨s²⟩_coll / ((3 + x)k_B)` is the mean relative
energy of the correctly collision-weighted ensemble and `x` the hard-sphere fraction of the
collision rate. It is exactly zero on any Maxwellian velocity distribution, at any temperature and
ion mass, and its null is flat to ±0.1 K. Its sign follows the mechanism, as `excess_K`'s does, and
does not depend on the cross-section model, whereas its magnitude does.

**Where it enters:** `pyrometer.metric.assess`, and
`pyrometer.physics.REPORTED["shape_diagnostic"]`.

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
on a timescale far below the dwell windows and reads a low `Q_het` there.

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

For a pool that is locally Maxwellian at a temperature that varies, `K = (5/3)(1 + CV_T²)` exactly,
so `Q_het` measured at a window is `CV_T²` at that timescale. The resampled width departs from 1 at
`CV_T` of about 0.15 in nitrogen and 0.2 in helium (Supporting Information), i.e., at `Q_het` of
0.0225 (`pyrometer.sc.Q_HET_WIDTH_THRESHOLD`) and above.

**Where it enters:** no function returns it by name. `pyrometer.metric.heterogeneity` returns its
square at a window, and `pyrometer.benchmark.mixture_time_weighted` takes it as the synthetic
mixture's parameter.

**Report as:** through `Q_het`, with the window.

**Valid when:** the pool is locally Maxwellian, which is the premise of the identity.

### Rate price
*Also:* `T_rate`, `T_rate(E0)`, rate-matching temperature, `T_rate − T_u`

How much hotter a thermal ensemble would have to be to dissociate at the same mean rate as the
internal-energy distribution of the ion, for a stated barrier, and an upper bound.

The rate price is a temperature difference, `T_rate − T̄`, where `T̄` is the mean temperature of
the distribution and `T_rate`, its rate-matching temperature, is the temperature at which a
canonical distribution reproduces its mean microcanonical rate `⟨k(E)⟩`. The same RRKM rate model
stands on both sides, so that every prefactor cancels. It is zero on a canonical distribution, and
on a wider one it is positive and grows with the barrier. For the chronological distribution of 2+
bradykinin it is 16 to 68 K, depending on the barrier, whereas for 6+ ubiquitin it is 2 to 10 K
(the manuscript). It is an upper bound because it is paid in full only if dissociation follows the
internal energy of the ion at each instant. On the resampled distribution, a control, `T_rate` is
within 1.57 K of the mean on 13 conditions (Supporting Information).

**Not to be confused with** a correction. It moves no reported temperature and has no correction
tier, and `T_u` states the mean of the distribution and not the tail that a rate is sensitive to.

**Where it enters:** no public entry point.

**Report as:** kelvin, as a difference and an upper bound, with its barrier, its rate model, and
the distribution it was evaluated on. State it beside a barrier or a width, and add it to no
temperature. A value whose effective sample size is below 50 is not usable (Supporting Information).

**Valid when:** evaluated on the chronological distribution, if it is to say something about the
ion. On the resampled distribution it is a statement about the tail of the estimator.

## Tiers, band and diagnostics

### Correction tier
*Also:* tier, `tier`, `tier_name`, one-tier rule, tier 3, per-condition correction, tier-3 correction

A label on every reported temperature saying which known errors have been removed from it.

Four rungs, each naming what it removes and what it leaves (`pyrometer.physics.CORRECTION_TIERS`).
They are the temperatures of the relative-speed method and of eqs 8, 9, and 10 of the manuscript.

Tier 0 is the recorded pool as the file writes it. It is prohibited for any reported temperature
but `T_rs`, which is stated with its bias. Tier 1, named `ambient` in the code, weights the pool to
the time average, removing the recording rule exactly; `T_cm` lives here. Tier 2 adds the
internal-energy model and its recoil correction, and leaves the [residual](glossary.md#residual-f)
of imposed velocities standing as the systematic band; `T_u` lives here. Tier 3 divides that
residual out at the condition itself, `T_u_f = T_gas + (T_u − T_gas)/(1 + f)`, with `f` measured
against the self-consistent model at exactly that condition. The stamp on a record, `tier`, is the
highest tier the record reaches: at 3 it carries `T_u_f` and `f` beside a `T_u` that is still the
tier-2 temperature, and at 2 it carries `T_u` and the band.

The store holds 78 measured conditions (`pyrometer.sc.CORRECTIONS`), 70 on one 2+ bradykinin trap
guard axis simulated in two geometries and 8 of the 6+ ubiquitin test ion, every one on
pre-collision recordings, and every one reaches tier 3. In the hold region, the geometry of record,
whose case names begin `hold-`, 42 cover every volt from 5 to 46 V; `f` runs from +2.13 to +3.72 %
of the excess temperature, and `T_u_f` is 2.4 to 19.7 K below `T_u` (Supporting Information). Those
from 43 to 46 V lie in the onset zone of the drive-axis bimodality, and each stores the mean `f` of
two realizations. In the stock potential arrays, 28 from 5 to 65 V run from +2.31 to +3.95 % and
are worth −2.1 to −29.4 K. The eight of the 6+ ubiquitin test ion, 5 to 40 V in 5 V steps in the
hold region, run from +1.66 to +2.99 % and are worth −1.1 to −7.7 K. Every one was measured on the
published pseudo-atom mass fit (Green and Prell, 2026), which `pyrometer.sc.CORRECTIONS_FIT` names;
the ubiquitin names carry the ion (`hold-UBQ-sweep-25V`, read by `pyrometer.sc.ion_of`), and
`pyrometer.sc.measured_cases` returns the 2+ bradykinin axis unless another ion is asked for.

`pyrometer.mc.resolve_tier` gives tier 3 to any case with a measured `f`, with the reason
"measured", and tier 2 only where none exists, with the reason "no measured correction". A
condition outside the store can carry its own measurement in a sidecar file read by
`pyrometer.sc.load_correction`, passed as the `case` wherever a store key is accepted; its
diagnostics are judged on load exactly as those of a store entry are. How to measure one, what it
costs, and when to stop at tier 2 instead are the subject of the [tier-3 guide](tier3-guide.md). A
table or fit uses one tier for all of its points or none, because a slope reads the difference
between points and a correction applied to some points but not others moves it.

**Not to be confused with** an uncertainty. A tier says which errors are gone, and the band or the
uncertainty of the correction says how large what remains is.

**Where it enters:** `pyrometer.physics.CORRECTION_TIERS`, `pyrometer.physics.tier`,
`pyrometer.mc.tiered_report`, `pyrometer.mc.apply_tier`, `pyrometer.mc.resolve_tier`,
`pyrometer.mc.tiered_report_set`, `pyrometer.sc.correction`, `pyrometer.sc.load_correction`,
`pyrometer.sc.TIER3_DOMAIN`, `pyrometer.sc.domain_verdict`, `pyrometer.sc.diagnostics_warning`;
the `tier`, `tier_name`, `domain_warning`, and `diagnostics_warning` columns of `pyrometer.batch`.

**Report as:** the tier number and name beside every temperature, i.e., tier 2 beside `T_u` and
tier 3 beside `T_u_f`, and one tier stated once for a whole table or fit. An internal temperature
is tier 2 at least, by construction.

**Valid when:** tier 3 needs a measurement for exactly this condition, in the store or in the
sidecar of the condition, and an explicit request for a tier a member of a set cannot reach is
refused rather than quietly downgraded. What tier 3 leaves includes the model-class term of `f`,
how far `f` moves between the drive classes of the model (`|tone − ou|`): at most 0.003 on the 6+
ubiquitin test ion in the hold region, the tone high by 0.005 to 0.017 on the 1+ arm class, and not
measured on the 2+ bradykinin axis, where no surrogate is accepted, so the size for the nearest
class, 0.005 to 0.017, stands for it there (`pyrometer.physics.CORRECTION_TIERS[3].leaves`).

Tiers 2 and 3 both leave a term that no tier removes: the speed at which the fit of the pseudo-atom
mass is read (Supporting Information). The fit is the published one (Green and Prell, 2026), read
as the code of its authors reads it, at the speed of the ion in the frame of the gas. There `T_u`
sits 0.8 to 1.0 % (`pyrometer.physics.CORRECTION_TIERS[2].leaves`) of the excess temperature below
its value at a constant mass. The self-consistent model reads the same fit at the same argument and
is lowered more, by 2.2 to 3.1 % (`pyrometer.physics.CORRECTION_TIERS[2].leaves`) of the excess
temperature where the estimator, on the pools of the model itself, is lowered by 0.4 to 1.1 %
(`pyrometer.physics.CORRECTION_TIERS[2].leaves`), so `f` contains the term: with the mass held
constant in both models `f` falls from 0.026–0.036 to 0.008–0.017, and `T_u_f` would be 2.2 to
3.1 % (`pyrometer.physics.CORRECTION_TIERS[3].leaves`) of the excess temperature higher. The reason
is that the fit enters the balance of the self-consistent model twice: in the energy exchanged per
collision, as in the estimator, and in the rate at which collisions are accepted. With the fit read
at the collision speed in both models `T_u_f` is 6.8 to 9.4 K
(`pyrometer.physics.CORRECTION_TIERS[3].leaves`) lower, but that model reads 7.7 K below the bath
at zero field, so the collision speed is not an alternative reading of the fit
(`pyrometer.physics.CORRECTION_TIERS[3].leaves`).

A condition whose shape class is `mixture`, or whose `Q_het` at the longest dwell window lies above
0.00225 (`pyrometer.sc.Q_HET_WARN_MAX`), keeps tier 3 and carries the [diagnostics
warning](#diagnostics-warning-diagnostics_warning). Time-resolved reports stop at tier 2
(`pyrometer.timeseries.TIER_CAP`), because every stored correction was measured at steady state.

Every stored correction was measured in N2 at 298 K, and that bath is the validated domain
(`pyrometer.sc.TIER3_DOMAIN`) of tier 3. A correction measured in another gas or at another `T_gas`
(`pyrometer.sc.measure_correction` takes both), or applied at another `T_gas`, is still reported at
tier 3, with a warning: it is printed when measured, written into the sidecar, carried in the
per-case record and reason of `pyrometer.mc.resolve_tier` and in the `domain_warning` of the
report, and raised once per call. Quote the warning beside the number. The guard checks the bath
only; it does not test the drive, whose residual reads several times larger on DC drift than on
coherent driving (see the [systematic band](#systematic-band)), nor the mass or heat capacity of
the ion, so a `T_u_f` without a warning is still only as good as the drive model its `f` was
measured with.

### Systematic band
*Also:* the band, pooled band, tier-2 systematic, `dT_sys_lo_K`, `dT_sys_hi_K`

How much `T_u` is known to read high where no residual was measured at the condition, stated beside
it rather than removed.

The band is the range of the [residual](glossary.md#residual-f) `f` over a set of model conditions:
`T_u` overestimates the steady state of the self-consistent model by +1.5 to +3.1 %
(`pyrometer.sc.BAND`) of the excess temperature, measured on coherent and Boltzmann-type synthetic
conditions at 485 K (`pyrometer.sc.BAND_NOTE`) of driving. In kelvin each end is
`−(T_u − T_gas) f / (1 + f)`, i.e., `T_u_f − T_u` at that `f`, so both ends are negative. The band
is not universal: it reads −3.0 % (`pyrometer.sc.BAND_NOTE`) on a temperature mixture and rises to
+10 to +11 % (`pyrometer.sc.BAND_NOTE`) on the DC drift arm near its ceiling. It was measured on
the published pseudo-atom mass fit; numbers reported before that fit was adopted used the fit of
April 2025, on which the band read +2.3 to +4.7 % (`pyrometer.sc.BAND_NOTE`).

Measured per condition on 2+ bradykinin, `f` lies above the ceiling of the band at every stored
guard voltage from 25 V up in the stock potential arrays, and at 22, 23, and every volt from 27 V
up in the hold region, i.e., from a `T_u` of about 580 to 610 K. That is 46 of the 78 stored
conditions, 36 of them by more than the uncertainty of the correction itself and none by more than
3.1 times it; the eight 6+ ubiquitin conditions all lie below the ceiling
(`pyrometer.sc.CORRECTIONS`). Above that `T_u`, tier 3 stops being a refinement and `T_u_f` is the
number to use.

**Not to be confused with** an error bar or a confidence interval, or with the uncertainty of a
measured `f`.

**Where it enters:** `pyrometer.sc.BAND`, `pyrometer.sc.BAND_NOTE`, `pyrometer.mc.apply_tier`
(as `systematic_K`), and the `dT_sys_lo_K` and `dT_sys_hi_K` columns of `pyrometer.batch`.

**Report as:** two negative kelvin values beside `T_u` on a tier-2 record, labelled as a
systematic, never applied to it. A tier-3 record carries none (`systematic_K` is `None`): the
measured `f` says how high `T_u` reads there, and `T_u_f` has it divided out.

**Valid when:** the drive is coherent or near Boltzmann and `T_u` is below about 580 K. It does
not hold for temperature mixtures or DC drift.

### Diagnostics
*Also:* condition diagnostics, `diagnostics`, `correction_diagnostics`, condition record, `legacy_licensed`

What one segmented condition's recorded pool says about its drive, reported beside its numbers and
gating none of them.

`pyrometer.sc.diagnose_condition` reads one segmented condition and returns, beside the drive
target `T_cm` with its block-bootstrap standard deviation and the placement `ω/ν_drag`, a
`diagnostics` block: the shape class (`pyrometer.metric.classify`, see `Z_K`), `Q_het` at the dwell
windows and whether it decays across them, the [drive-axis
bimodality](#drive-axis-bimodality-bimodality_time_weighted) on the time-weighted and on the
recorded pool with whether it is undetermined, the span of the pool, its [time-weighted
path](#time-weighted-path-time_weighted_path), and the drive axis. Two of the readings can fire the
one [diagnostics warning](#diagnostics-warning-diagnostics_warning); nothing in the block refuses a
tier, a width, or a spread. A stored or sidecar correction carries the block it was measured with
(the `diagnostics` of `pyrometer.sc.Correction`), and a tier-3 report carries it as
`correction_diagnostics`. In earlier versions these readings were the legs of a pass/fail width
licence that decided whether a condition could carry tier 3 and whether its width could be quoted;
a file written then still loads, its verdict kept as `legacy_licensed` and read by nothing. Across
the 78 stored conditions no entry fires the warning: every shape class is `boltzmann` or
`coherent`, and the largest `Q_het` at the longest dwell window is 0.57 of the threshold of the
warning.

**Not to be confused with** a test that the drive is deterministic. None of the readings is one: a
white-noise drive reads unremarkably on `Q_het` and on the bimodality at a true width ratio of 1.60
to 1.66 in nitrogen. None of them touches the mean-valued temperatures either.

**Where it enters:** `pyrometer.sc.diagnose_condition`, `pyrometer.sc.Correction` (its
`diagnostics`), `pyrometer.mc.tiered_report` (as `correction_diagnostics`),
`pyrometer.timeseries.segment_diagnostics`, and the `shape_class`, `Q_het_longest_window`,
`bimodality_time_weighted`, `bimodality_undetermined`, and `diagnostics_warning` columns of
`pyrometer.batch`.

**Report as:** the shape class, `Q_het` at the longest dwell window, and the drive-axis bimodality
with its pool span and path, beside any width or spread and beside any tier-3 temperature, with the
warning quoted if one fired.

**Valid when:** read once per segmented condition, on one ion's trajectory. A segment too short for
three of the longest dwell windows, about 150 µs, leaves `Q_het` unread
there, and a segment shorter than 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`) leaves the
bimodality undetermined; neither stops a measurement.

### Dwell-window heterogeneity, `Q_het_longest_window`
*Also:* `Q_het_dwell`, `Q_het_dwell_max`, `Q_het_decays`

`Q_het` read on the windows the ion's internal energy can follow, the diagnostic of a temperature
that wanders within the condition.

The [heterogeneity statistic](#heterogeneity-statistic-q_het) taken on a ladder of 0.9 to 50 µs
(`pyrometer.sc.DWELL_TAUS_US`), of which the windows from 8 µs (`pyrometer.sc.DWELL_MIN_US`) up are
the dwell windows, 8, 20, and 50 µs. The value at the longest of them fires the diagnostics warning
above 0.00225 (`pyrometer.sc.Q_HET_WARN_MAX`), an order of magnitude below the 0.0225
(`pyrometer.sc.Q_HET_WIDTH_THRESHOLD`) edge where the resampled width departs from 1. Whether it
decays across the dwell windows is reported and triggers nothing.

**Not to be confused with** the whole of the diagnostics. It cannot see internal energy following
variation inside the drive period, or a modulation of the drive envelope faster than the internal
relaxation time, which is what the drive-axis bimodality reads.

**Where it enters:** `pyrometer.sc.diagnose_condition` (its diagnostics' `Q_het_dwell`,
`Q_het_dwell_max`, `Q_het_longest_window`, and `Q_het_decays`),
`pyrometer.metric.heterogeneity_spectrum`.

**Report as:** the value at the longest dwell window, and whether it decays.

**Valid when:** as for `Q_het`: one ion, and a segment long enough for the dwell windows.

### Drive-axis bimodality, `bimodality_time_weighted`
*Also:* `B`, ambient bimodality, `bimodality_ambient`, `bimodality_recorded`, `bimodality_undetermined`

Whether the velocity component along the drive axis, on the time-weighted pool, is split into two
peaks, the sign of an ion held near a fixed speed by its drive.

The side-to-centre density ratio of the [driven component](glossary.md#drive) on the time-weighted
pool (`pyrometer.sc.bimodality`), `B` in the Supporting Information. A thermal component reads 1,
and the 70 stored 2+ bradykinin conditions read 1.00 to 1.48, whereas a deterministic oscillation
that holds the ion near a fixed speed piles density at the turning points and reads well above 1,
as the eight stored 6+ ubiquitin conditions do, at 2.49 to 3.03. It sees the channel `Q_het`
cannot: internal energy following the drive period itself. It is a diagnostic and fires nothing,
and no threshold is printed beside it.

The statistic is the maximum of a 61-bin histogram over its centre, and that maximum is biased
upward by bin noise, which depends on how many rows the histogram was built from, so the reading
depends on the [time-weighted path](#time-weighted-path-time_weighted_path). On the de-weighting
path it is read off a weighted resample of the recorded pool, and repeat evaluations on one pool
agree to 0.02. On the time stream, which at its 0.05 µs interval holds a tenth as many rows as a
3200 µs plateau has collision records, the same statistic reads higher: on 54 paired flights of the
two test ions, by 0.005 where the resample reads exactly 1 and by about 0.03 near 1.2.

The ratio is a property of the duration of the pool, not of its event count. The micromotion
amplitude follows where the ion sits, and the position of the ion along the drive axis decorrelates
over 45 to 500 µs, so a short pool sees a near-fixed amplitude and reads bimodal however many
events it holds, while a whole plateau thinned to a tenth of its events keeps its value. A pool
shorter than 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`), the plateau length the reading was
calibrated on, is marked undetermined. Near the onset of the bimodal regime a single realization is
a single draw: on the 2+ bradykinin guard axis, replicated with 30 ms flights from 43 to 55 V and
at 65 V, the median reading rises from 1.00 to 1.15 with no step, and realizations at one condition
differ only by the scatter of their own windows (Supporting Information); the replicated readings
are kept as data (`pyrometer.sc.BIMODALITY_REPLICATIONS`).

**Where it enters:** `pyrometer.sc.bimodality`, `pyrometer.sc.diagnose_condition` (its
diagnostics' `bimodality_time_weighted`, `bimodality_recorded`, and `bimodality_undetermined`),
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
conditions or be gated, where the residual of `T_u` can change sign and a per-condition `f` is not
defined. It is a warning, never a refusal: tier 3 is kept, in the same way as for the domain
warning. A stored or sidecar correction judges it on load
(`pyrometer.sc.Correction.diagnostics_warning`), `pyrometer.mc.resolve_tier` carries it per case,
and `pyrometer.mc.apply_tier` stamps it on its record as `diagnostics_warning`. On the gated set of
record both triggers fire on all three files, with `Q_het` at 50 µs 7 to 61 times the threshold,
and no store entry fires. A `Q_het` that could not be read does not fire, and the bimodality, the
decay of `Q_het` and the pool's span trigger nothing.

**Not to be confused with** the domain warning, which says that a correction was measured or
applied outside the validated domain (`pyrometer.sc.TIER3_DOMAIN`), N2 at 298 K.

**Where it enters:** `pyrometer.sc.diagnostics_warning`, `pyrometer.sc.diagnose_condition` (as
`warning`), `pyrometer.sc.Correction.diagnostics_warning`, `pyrometer.mc.resolve_tier`,
`pyrometer.mc.apply_tier`, and the `diagnostics_warning` column of `pyrometer.batch`.

**Report as:** the warning text, whole, beside the number it qualifies.

**Valid when:** judged on one segmented condition; on a deliberately pooled window it is the
expected reading, not a fault of the file.
