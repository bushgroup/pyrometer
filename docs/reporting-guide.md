# Reporting guide

This guide says what to quote for one simulated condition, in what order, and which caveats have
to travel with the numbers. Every quantity it names is defined in
[reported-quantities.md](reported-quantities.md), and every word it uses in a sense narrower than
everyday ion mobility usage is defined in the [glossary](glossary.md); this guide defines nothing
of its own. It ends with a worked example that carries one real trajectory from the package's
example notebook through to a reported line. The notebook `examples/reporting-companion.ipynb`
follows this guide section by section on real trajectories.

Values held in a `pyrometer` constant are written with the constant's name beside them, in the
form the reference's header states, and `tools/check_public.py` checks them. "The manuscript" is
the article that defines these quantities, and its equation numbers are the ones cited here; "the
Supporting Information" is the one that accompanies it.

## Before any number

Two things have to be true of the pool before any number below means anything, and neither can be
read off the trajectory file.

1. **One pool is one condition.** An activation sequence fitted whole gives a temperature belonging
   to none of its plateaus and a tail-heavy shape signature that is an artefact of pooling. Segment
   first ([segmentation](glossary.md#segmentation)). `pyrometer.metric.detect_pooling` warns on a
   pooled file, but it misses sequences whose activated plateau is a small fraction of the file, so
   a clean result is not proof.
2. **The time-weighted pool was reached on a known path, and the number says which.** Every
   temperature but `T_rs` starts from the [time-weighted pool](glossary.md#time-weighted-pool),
   i.e., the time average of the flight, and a flight gives it two ways. A flight with a [time
   stream](glossary.md#time-stream-row_is) beside its recording gives it directly: the plain
   `ticks`-weighted mean over the sampled velocities. A flight without one gives it by weighting
   each [collision record](glossary.md#collision-record) by the mean time between collisions at the
   recorded speed, which inverts the recording rule exactly, provided one record is one collision
   carrying the velocity before it. A recording written at fixed time steps, or thinned on export,
   breaks that rule silently. A record written after the collision, which is what SIMION's own
   marker recording of the stock hard-sphere program holds, carries a known bias instead: `T_cm`
   reads low by about `2m_g/m_i` of the excess temperature, with `m_g` and `m_i` the masses of the
   gas and the ion (Supporting Information; [recorded pool](glossary.md#recorded-pool)). The file's
   condition block says which side it holds (`recording_side`) and whether it has a companion.
   Every record this package returns names the path it took in `time_weighted_path`, and the
   sentence that goes with each is `pyrometer.physics.TIME_WEIGHTED_PATHS`; one table or fit reads
   one path, and the path is stated once beside it ([time-weighted
   path](reported-quantities.md#time-weighted-path-time_weighted_path)). The two paths give the
   same `T_cm`: the central difference is below 0.03 % at every condition tested (Supporting
   Information). What differs is what a reader must be told.

## What to quote, in order

For one segmented condition, quote these, in this order.

1. **`T_u`, and `T_u_f` where the residual was measured.** `T_u` is eq 9 of the manuscript at every
   tier: the internal temperature from the time-weighted pool, corrected for recoil. It is the
   primary quantity, and it is always quoted. Beside it goes the tier-2 systematic band as two
   negative kelvin values (`systematic_K`, which a tier-3 record leaves empty; ask
   `pyrometer.mc.apply_tier` for it with `tier=2`). Where the [residual
   `f`](glossary.md#residual-f) of the condition has been measured, also quote
   [`T_u_f`](reported-quantities.md#residual-corrected-temperature-t_u_f), eq 10, which divides `f`
   out and is the better estimate of the internal temperature. Beside `T_u_f` go its tier, the
   correction in kelvin (`dT_correction_K`, which is `T_u_f − T_u`) with its own uncertainty
   (`correction_sd_K`), and the measurement it came from (a store entry, or the condition's own
   sidecar). A condition whose `f` was not measured has no `T_u_f`: the record does not carry the
   key, and `T_u` stands alone at tier 2. Each temperature has its own error bar, `T_u_sd` or
   `T_u_ci95` for `T_u` and `T_u_f_sd` or `T_u_f_ci95` for `T_u_f`, the second pair being the first
   divided by `1 + f`. Take them from `pyrometer.mc.recorded_pool_report` with the recording's
   duration, so that each is the scatter independent recordings of the condition would show plus
   the Monte Carlo, and say when it rests on the held curve past 640 µs, the longest recording to
   which that scatter was calibrated (Supporting Information).
2. **`T_cm`**, eq 8, at tier 1, with its contiguous-block bootstrap standard deviation. It is
   always printed beside `T_u`, because it is the number two-temperature theory and every
   Wannier-type estimate is comparable with.
3. **The width, and the diagnostics beside it.** The width to report for the ion is the
   [chronological width](reported-quantities.md#chronological-width): quote it where
   `pyrometer.sc.CHRONOLOGICAL_WIDTHS` holds an entry for the condition. Every width is stated as
   the [width ratio](reported-quantities.md#width-ratio-σ_uσ_b) `σ_u/σ_B`, i.e., in units of the
   [canonical width `σ_B`](glossary.md#canonical-width-σ_b). Quote the resampled width, the
   `sig_ratio` of every report, only as a control on the estimator, with its single-run [noise
   floor](glossary.md#noise-floor), 1.4 % (Supporting Information), as the scale: a ratio within a
   few noise floors of 1 is read as canonical, which is a statement about the estimator and not
   about the ion. Quote `σ_T` labelled as a spread. Beside them put the condition's
   [diagnostics](reported-quantities.md#diagnostics): its shape class, `Q_het` at the longest dwell
   window, and the drive-axis bimodality with its pool span and path, and the diagnostics warning
   if one fired.
4. **`T_rs`**, the temperature of the relative-speed method, only where a comparison with
   published values of that method is wanted: fitted on the recorded pool, as published values
   are, with its recording bias `T_rs − T_cm` beside it and the fit grid stated. It is the one
   reported temperature taken from the recorded pool, and never the answer.
5. **The shape diagnostics**: `excess_K` for any comparison between conditions, `Z_K` as a sign
   and an order of magnitude only, and `dT_coll` in kelvin.
6. **The [rate price](reported-quantities.md#rate-price)**, where a dissociation threshold is
   known and a width is being quoted. It is a temperature difference in kelvin and an upper bound,
   stated for one barrier, with the threshold energy and the effective sample size beside it.

The batch queue, `pyrometer.batch`, writes one row per file at tier 2. It carries `T_u` with the
band in kelvin and with its within-recording error and the two terms of it, which the queue does
not yet calibrate; `T_cm`; `σ_T`; and the diagnostics with their warning. It carries no `T_u_f`,
no resampled width, and no chronological width. Its columns are listed in
[batch-columns.md](batch-columns.md). A time-resolved trace from `pyrometer.timeseries.window_report`
carries the same items per window, stops at tier 2 (`pyrometer.timeseries.TIER_CAP`), so that it has
no `T_u_f` either, reports the resampled width in every window, and reads the drive-axis
bimodality once per segment rather than per window
(`pyrometer.timeseries.segment_diagnostics`).

## One tier per table or fit

Every temperature states its correction tier, and a table, a figure or a fit states one tier for
all of its points. In practice, a table or fit reads `T_u` at every point or `T_u_f` at every
point, and never `T_u_f` where it exists and `T_u` elsewhere. `pyrometer.mc.tiered_report_set`
enforces this by resolving a whole set to the highest tier every member can reach: at tier 3 every
row carries `T_u_f`, and at tier 2 none does, whereas `T_u` is on every row of either. It refuses
an explicit request for a tier some member cannot reach rather than downgrading that member
quietly. The reason is structural. A fit reads the differences between its points, so a correction
applied at some points and not at others moves the fitted slope by an amount that belongs to the
correction scheme rather than to the ion, and on the kinetics fit where it was measured, mixing the
two schemes moved the fitted barrier enthalpy further than either consistent scheme did
(Supporting Information). So a set with one unmeasured member is a tier-2 set.

## Standing caveats

Five limits travel with every number this package reports. They are stated here in the form a
reader of a paper or a report needs, and the reference entries carry the detail.

**`T_u` reads high, and `T_u_f` is `T_u` with the measured part of that removed.** Against the
self-consistent model, which moves the ion under the drive and lets it recoil at every collision,
`T_u` overestimates the steady-state internal temperature by +1.5 to +3.1 % (`pyrometer.sc.BAND`)
of the excess temperature on coherent and Boltzmann-type driving. That band is quoted beside `T_u`
as a systematic and is never applied to it. Where the residual `f` of a condition has been
measured, tier 3 divides it out and reports the result as `T_u_f`; 78 conditions
(`pyrometer.sc.CORRECTIONS`) carry such a measurement in the package. All of them are of the two
test ions of the manuscript, on its device, and a table or fit holds conditions of one geometry
only (`pyrometer.sc.geometry_of`): `pyrometer.mc.resolve_tier` refuses a set that spans two. A
condition outside the store can carry its own measurement in a sidecar file
(`pyrometer.sc.load_correction`), whose diagnostics are judged on load in the same way; the worked
example below does. A measured `f` is applied wherever it exists. On shape class `mixture`, or on
`Q_het` at the longest dwell window above 0.00225 (`pyrometer.sc.Q_HET_WARN_MAX`), the number keeps
tier 3 and carries the [diagnostics
warning](reported-quantities.md#diagnostics-warning-diagnostics_warning), which is quoted beside
it: the window may pool conditions or be gated, where the residual can change sign and a
per-condition `f` is not defined (Supporting Information). `T_u_f` also leaves the model-class term
of `f`, which was not measured on every condition and is taken elsewhere at the nearest model
class's size, 0.005 to 0.017 (`pyrometer.physics.CORRECTION_TIERS[3].leaves`). A measured residual
can exceed the band's ceiling. For 2+ bradykinin on the device of the manuscript, for example, it
does from a `T_u` of about 580 to 610 K (`pyrometer.physics.CORRECTION_TIERS[3].note`) up, which is
not a limit for another ion or device. Where it does, `T_u_f` is the number to compare with an
internal temperature, and the band beside `T_u` understates its systematic. The band does not hold
on DC drift, where the residual rises to +10 to +11 % (`pyrometer.sc.BAND_NOTE`) near the arm's
ceiling.

**A resampled width near 1 is not evidence of a canonical width.** The [exogenous
estimator](glossary.md#exogenous-driving) resamples the recorded velocities independently, which
removes the time structure of the drive, and it reads close to 1 whether or not the internal energy
is canonical. So the resampled width is quoted only as a control on the estimator, and `σ_T`, which
comes from the same ensemble, only as a spread. The width of the internal-energy distribution of the ion is the chronological
width,
from a [chronological replay](glossary.md#chronological-replay) that supplies each simulated ion
with its own velocities in the order in which they occurred. The two can be far apart: for 2+
bradykinin on the device of the manuscript the chronological width is 1.44 ± 0.06 at the weakest
driving and rises to 2.01 ± 0.22, while the resampled width is 0.971 to 1.015 (the manuscript;
`pyrometer.sc.CHRONOLOGICAL_WIDTHS`, `pyrometer.sc.chronological_width`). Quote the resampled width
only beside the chronological one where that exists. No diagnostic turns the resampled width into
the width of that distribution, and none withholds it: the condition's diagnostics are reported beside it and
gate nothing. They do not test whether the drive is deterministic either: a white-noise drive reads
unremarkably on `Q_het` and on the drive-axis bimodality at a true width of 1.60 to 1.66 in
nitrogen (Supporting Information). Whether the drive is deterministic is known from the instrument,
e.g., from a programmed radiofrequency waveform, and not from a diagnostic reading. The drive-axis
bimodality also needs time, not events: the statistic follows where the ion sits along the drive
axis, and a pool that is short against the time over which that position decorrelates sees a
near-fixed amplitude of the driven motion and reads bimodal however many collision records it holds
(Supporting Information). That time is a property of the device and the ion. The package marks the
reading undetermined on a pool shorter than 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`), a
floor calibrated on 2+ bradykinin on the device of the manuscript, so check on your own flight that
the floor is long enough for yours. Even at that length a reading near the onset of the bimodal
regime belongs to the one realization it was read on, and two flights at the same settings can
disagree (Supporting Information).

**The temperature-mixture branch is real, but only under a gated drive.** A drive that is switched
between two levels, e.g., by a gated guard potential, with a period long against the ion's internal
relaxation time produces a genuine mixture of temperatures. In the example of the Supporting
Information, a guard potential gated on 2+ bradykinin, the resampled width reads 1.013 to 1.108 where
the true internal width is 2.57 to 7.22. The branch is a property of the gate period rather than of
the two levels: the same pair gated fast enough reads coherent. On a
gated condition, report `T_u` and `T_cm`, take the width from
`pyrometer.timeseries.chronological_width_report` at the programmed period, i.e., from a
[chronological replay of one flight](glossary.md#chronological-replay-of-one-flight), driven by the
flight's time stream where it has one, weight the two levels by the time each is held rather than
by their collision counts, and do not read a `Z_K` sign as a verdict. Expect the diagnostics
warning there: it fires on all three gated conditions of that example.

**The collision-rate weighting is removed, never reported.** A trajectory file holds one collision
record per collision, so fast ions are over-represented on the ion side only. Every internal
temperature starts from the time-weighted pool: the flight's time stream where it has one, which
carries no such weighting, or else the recorded pool under the time weights
(`pyrometer.physics.time_weighted_pool`), which remove that weighting exactly for any velocity
distribution. Left in, it reaches +337 K (`pyrometer.physics.CORRECTION_TIERS[0].leaves`)
in `T_rs` at the hardest condition measured, an order of magnitude past
every other error term, and it is correlated with shape, so no single offset corrects a number that
carries it. The one place it appears is beside `T_rs`, as the stated bias of that column, because
the column exists to be compared with published values that carry it too. The shape diagnostics, the
collision-ensemble quantities and `T_rs` stay on the recorded pool whichever path the
time-weighted numbers took: their Maxwellian null is built on that pool.

**The rotation of nitrogen is neither modelled nor measured.** The simulated collisions and the
internal energy model both treat N2 as a structureless sphere. If its rotation takes up energy from
the ion, `T_u` and `T_u_f` in nitrogen read high, by an amount this project has not measured
([rotation of nitrogen](glossary.md#rotation-of-nitrogen)). The self-consistent model makes the
same assumption, so neither the tier-2 band nor a measured `f` contains the term. State it
beside a temperature in nitrogen, and apply it to none.

## A worked example

To show every step above on one real trajectory, the example notebook,
`examples/trajectory-walkthrough.ipynb`, flies a single condition: 2+ bradykinin at 35 V guard with
a 10 V traveling-wave bias, 15 V peak-to-peak wave, 3.0 Torr N₂, one ion, 436 µs, one collision
record per collision, each holding the velocity before its collision. It is the 35 V plateau of a
guard sweep, flown on its own from start to finish. The notebook's section 7 computes the
temperatures and section 8 the diagnostics and the tier. Its last cell in section 8 prints the
condition's reported lines:

```text
T_u      719.7 K  tier 2  systematic -6.2 to -12.7 K
T_u_f    706.0 K  tier 3 (per-condition self-consistent)  correction -13.7 K, sd 0.8 K
T_cm     721.7 K  tier 1  block-bootstrap sd 6.6 K
width    resampled sigma_u/sigma_B 0.978 (a control), sigma_T 42.9 K (a spread); chronological width 2.00 +/- 0.21
shape    excess_K -0.0430  Z_K -15 (coherent)  dT_coll -5.22 K
```

The companion notebook, `examples/reporting-companion.ipynb`, follows this guide's sections in
order on the same file, with the 1+ bradykinin example beside it as a condition that carries no
measured correction and whose drive-axis bimodality reads high. It is the long form of each step
below; its section names are given where they apply.

Read the lines against the order above.

1. **`T_u` is 719.7 K and `T_u_f` is 706.0 K.** `T_u` is printed with the band it carries at
   tier 2, so the line can be set beside a tier-2 table without recomputing anything. `T_u_f`
   exists because the file carries its own measured residual in a sidecar,
   `examples/data/<stem>.correction.json`, which `pyrometer.sc.load_correction` reads and
   `pyrometer.mc.tiered_report` takes as its `case`. The residual is `f` = 0.0335, the fraction of
   the excess temperature by which `T_u` reads high against the self-consistent model; dividing it
   out of the 421.7 K excess temperature gives a `T_u_f` 13.7 K below `T_u`, with a standard
   deviation of the correction of 0.8 K. It was measured on a 4 360 µs flight at this file's
   identical condition, with the same protocol as the store's entry for the same condition,
   `BK-sweep-35V`, which was measured on the sweep's own plateau, and the two agree within their
   statistical uncertainty. The correction is a little larger than the band's upper end allows, as
   it is on every stored 2+ bradykinin condition this hot. The companion's
   tier-3 subsection, under "One tier per table or fit", walks the sidecar field by field and does
   the arithmetic in the open.
2. **`T_cm` is 721.7 ± 6.6 K**, above `T_u`, the ordering expected at this driving level. `T_u`
   is its counterpart for the internal energy, and the two agree within 3 K; `T_u_f` sits 3.7 % of
   the excess temperature below `T_cm`, nearly all of it the correction. This is the
   value `pyrometer.sc.diagnose_condition` computes from the time-weighted second moment, the one
   the batch queue reports; section 7's estimate from a gas draw reads 722.3 K, inside that
   standard deviation. The companion's "`T_u` against `T_cm`" subsection gives the difference four
   ways, including the three quantities that are all called "the Wannier temperature".
3. **The width of the internal-energy distribution of the ion is the chronological width,
   2.00 ± 0.21** at this condition
   (`pyrometer.sc.CHRONOLOGICAL_WIDTHS`). The resampled width, 0.978, is quoted beside it only as a
   control. It lies 0.022 below 1, about 1.6 times the single-run noise floor, so it is read as
   canonical. The resampled width is 1 by construction, and another random stream on
   this file reads 0.981 (the companion), so most of the distance is the Monte Carlo's noise and
   none of it is a property of the ion. `σ_T` = 42.9 K is quoted as a spread of the exogenous
   ensemble. The diagnostics beside them are the ones recorded in the sidecar, taken on the 4 360
   µs flight, not a re-run on this file: shape class `coherent`, `Q_het` at the longest dwell
   window 0.00012, and a drive-axis bimodality of 1.00, so no warning fires. On this file's own 436
   µs pool the bimodality is undetermined, the pool being shorter than 3200 µs: the statistic
   follows the ion's position, which a pool this short samples only a few times over. The full
   plateau of the store's entry for this condition reads 1.00. On this ion and device the position
   decorrelates over 45 to 285 µs (Supporting Information), so 436 µs is not long against it. The
   companion shows both readings, and shows the 1+ example's bimodality reading high at every pool
   size.
4. **`T_rs` is 844.3 K on the recorded pool**, the number to set beside a published value of the
   relative-speed method, with its bias against `T_cm` of +122.0 K stated beside it. Most of that
   is the collision-rate weighting alone: the same fit on the time-weighted pool reads 744.2 K,
   100.1 K lower, and is shown in section 7 for comparison only. At this pool size the fit's random
   gas partners move either value by about 2 K.
5. **The shape is coherent.** `excess_K` is −0.0430, i.e., tail-deficient, the signature of the
   confinement drive; `Z_K` is quoted only to its sign and order of magnitude; `dT_coll` agrees in
   sign.

As a single sentence in a methods or results section, that becomes: "`T_u` = 719.7 K (tier 2;
systematic −6.2 to −12.7 K) and `T_u_f` = 706.0 K (tier 3; `f` = 0.0335, correction
−13.7 ± 0.8 K), with `T_cm` = 721.7 ± 6.6 K; the chronological width is 2.00 ± 0.21 times the
canonical width (resampled control 0.978; exogenous spread `σ_T` = 42.9 K); the
relative-speed distribution is tail-deficient (`excess_K` = −0.043)."

If these lines joined a table with a condition that has no measured residual, every row of that
table would be reported at tier 2, i.e., on `T_u` with no `T_u_f` column, this condition included.
The companion's "All points or none" subsection does exactly that with the 1+ example.

Note that these values come from one realisation of a stochastic collision simulation on a
106 000-event pool. Another flight of the same length would give somewhat different values, which
is what the error bars state, and the example is not a calibration
point for bradykinin.
