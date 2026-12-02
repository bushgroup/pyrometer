# Reporting guide

This guide says what to quote for one simulated condition, in what order, and which caveats have
to travel with the numbers. Every quantity it names is defined in
[reported-quantities.md](reported-quantities.md), and every word it uses in a sense narrower than
everyday ion mobility usage is defined in the [glossary](glossary.md); this guide defines nothing
of its own. It ends with a worked example that carries one real trajectory from the package's
example notebook through to a reported line. The notebook `examples/reporting-companion.ipynb`
follows this guide section by section on real trajectories.

Values held in a `pyrometer` constant are written with the constant's name beside them, in the
form the reference's header states, and `tools/check_public.py` checks them. Values held only in
the development record carry "lab record, task NN". That record is private, and nothing here
depends on reading it.

## Before any number

Two things have to be true of the pool before any number below means anything, and neither can be
read off the trajectory file.

1. **One pool is one condition.** An activation sequence fitted whole gives a temperature
   belonging to none of its plateaus and a tail-heavy shape signature that is an artefact of
   pooling. Segment first ([segmentation](glossary.md#segmentation)). `pyrometer.metric.detect_pooling`
   warns on a pooled file, but it misses sequences whose activated plateau is a small fraction of
   the file, so a clean result is not proof.
2. **The ambient pool was reached on a known path, and the number says which.** Every reported
   number starts from the ambient pool, the ion's velocities as a clock sampling uniformly in
   time sees them, and a flight gives it two ways. A flight with a
   [time stream](glossary.md#time-stream-row_is) beside its recording gives it directly: the
   plain `ticks`-weighted mean over the sampled velocities. A flight without one gives it by
   reweighting the recorded collisions, which inverts the recording rule exactly, provided one
   recorded row is one collision carrying the velocity before it: a recording written at fixed
   time steps, or thinned on export, breaks that rule silently, and a row written after the
   collision, which is what SIMION's own marker recording of the stock hard-sphere program
   holds, carries a known bias instead, 5 to 6 % of the excess over the gas temperature low at
   1060 Da ([recorded pool](glossary.md#recorded-pool)). The file's condition block says which
   side it holds (`recording_side`) and whether it has a companion. Every record this package
   returns names the path it took in `ambient_path`, and the sentence that goes with each is
   `pyrometer.physics.AMBIENT_PATHS`; one table or fit reads one path, and the path is stated
   once beside it ([ambient path](reported-quantities.md#ambient-path-ambient_path)). The two paths give the
   same numbers (lab record, task 134); what differs is what a reader must be told.

## What to quote, in order

For one segmented condition, quote these, in this order.

1. **`T_u` with its correction tier.** At tier 2, the default, put the systematic band beside it
   as two negative kelvin values. At tier 3, put the correction's own uncertainty beside it,
   name the measurement it came from (a store entry, or the condition's own sidecar), and give the
   tier-2 value beside it so the number can still be set beside a tier-2 table. Its error
   bar, `T_u_sd` or `T_u_ci95`, goes here too. Take it from `pyrometer.mc.recorded_pool_report`
   with the recording's duration, so that it is the scatter independent recordings of the
   condition would show plus the Monte Carlo, and say when it rests on the held curve past
   640 µs (lab record, task 109).
2. **`T_amb_E`**, at tier 1, with its contiguous-block bootstrap standard deviation. It is always
   printed beside `T_u`, because it is the number two-temperature theory and every Wannier-type
   estimate is comparable with.
3. **The width licence verdict**, and the failing gates if any. On a licensed condition, quote
   `σ_u/σ_B` as the i.i.d. width with the canonical band of ±0.015 (lab record, task 14), the
   ordered width beside it where `pyrometer.sc.ORDERED_WIDTHS` holds one (lab record, task 125),
   and `σ_T` labelled as a spread. On an exposed condition quote neither as a width.
4. **`T_lsq`**, only where a comparison with published least-squares values is wanted: fitted on
   the recorded pool, as published values are, with its recording bias `T_lsq − T_amb_E` beside
   it and the fit grid stated (lab record, task 104). It is the one reported quantity taken from
   the recorded pool, and never the answer.
5. **The shape diagnostics**: `excess_K` for any comparison between conditions, `Z_K` as a sign
   and an order of magnitude only, and `dT_coll` in kelvin.
6. **`T_rate`**, where a dissociation threshold is known and a width is being quoted, with its
   threshold energy and effective sample size.

The batch queue, `pyrometer.batch`, writes one row per file carrying items 1 to 3 except `σ_u/σ_B`,
at tier 2 with the band in kelvin, and with `T_u`'s within-recording error and its two terms,
which the queue does not yet calibrate. A
time-resolved trace from `pyrometer.timeseries.window_report` carries the same items per window,
stops at tier 2 (`pyrometer.timeseries.TIER_CAP`), and takes the licence once per segment rather
than per window.

## One tier per table or fit

Every temperature states its correction tier, and a table, a figure or a fit states one tier for
all of its points. `pyrometer.mc.tiered_report_set` enforces this by resolving a whole set to the
highest tier every member can reach, and refuses an explicit request for a tier some member cannot
reach rather than downgrading that member quietly. The reason is structural. A fit reads the
differences between its points, so a correction applied at some points and not at others moves
the fitted slope by an amount that belongs to the correction scheme rather than to the ion, and on
the kinetics fit where it was measured, mixing the two schemes moved the fitted barrier enthalpy
further than either consistent scheme did (lab record, task 97). So a set with one exposed or
unmeasured member is a tier-2 set.

## Standing caveats

Four limits travel with every number this package reports. They are stated here in the form a
reader of a paper or a report needs, and the reference entries carry the detail.

**`T_u` reads high, and the tier says how much of that is removed.** Against the self-consistent
model, which moves the ion under the drive and lets it recoil at every collision, the tier-2 `T_u`
overestimates the steady-state internal temperature by +2.3 to +4.7 % (`pyrometer.sc.BAND`) of the
excess over the gas temperature on coherent and Boltzmann-type driving. That band is quoted beside
a tier-2 number as a systematic and is never applied to it. Where a condition is licensed and its
own residual has been measured, tier 3 removes it instead; 65 conditions (`pyrometer.sc.CORRECTIONS`)
carry such a measurement, all on one 2+ bradykinin guard axis flown in two geometries: 28 in the
stock potential arrays, and 37 in the hold region (region 5 of SLIMPHONY's boards with both of its
junctions), whose case names begin `hold-`. The geometry is read off the name
(`pyrometer.sc.geometry_of`), and a table or fit holds rows of one geometry only:
`pyrometer.mc.resolve_tier` refuses a set that spans two. A condition outside the store can
carry its own measurement in a sidecar file (`pyrometer.sc.load_correction`), whose recorded
licence is the licence of record in the same way; the worked example below does. Above about 740 K of driving in
the stock potential arrays, and at 785 K in the hold region, the measured residuals start to exceed
the band's ceiling (lab record, tasks 130 and 175), so there a tier-3 number is the right one to
quote and a tier-2 number understates its own systematic. The band does
not hold on DC drift, where the residual rises to +12 to +14 % (`pyrometer.sc.BAND_NOTE`) near the
arm's ceiling.

**A width near 1 is a width only on a licensed condition, and the licence presupposes a
deterministic drive.** The exogenous estimator reads close to 1 whether or not the internal
energy is canonical, so `σ_u/σ_B` and `σ_T` need the width licence, i.e., both of its gates. The
local temperature must not wander at the dwell windows, at or below 0.00225 (`pyrometer.sc.Q_HET_LICENCE_MAX`)
and decaying, and the driven velocity component on the ambient pool must not be bimodal, at or
below 1.2 (`pyrometer.sc.BIMODALITY_LICENCE_MAX`). Neither gate alone certifies a condition, and
together they still do not test whether the drive is deterministic: a white-noise drive passes
both at a true width of 1.50 to 1.54 in nitrogen (lab record, task 60). For the conditions this
package's corrections cover, stochastic heating is excluded because the drive is a programmed
radiofrequency waveform whose coherent component is measured, not because the gates passed. Note
that the licence is a condition on the second moment only, so `T_u`, `T_amb_E` and the tier-3
corrections do not move when a width is withdrawn. The bimodality gate also needs time, not events:
the statistic follows where the ion sits, and a pool of a few hundred microseconds sees a near-fixed
micromotion amplitude, so 436 µs windows of a condition whose full plateau reads 1.00 cross the
ceiling three times in seven while the same plateau thinned to a tenth of its events does not (lab
record, tasks 105, 107 and 131). The licence therefore refuses any pool shorter than 3200 µs
(`pyrometer.sc.BIMODALITY_MIN_SPAN_US`) as undetermined. Even at that length a verdict near the
onset of the bimodal regime belongs to the one realization it was read on, and two flights at the
same voltages can disagree (lab record, task 107). What the licence certifies is the i.i.d. width:
the ion's own, under its time-ordered driving, is 1.4 to 2.1 across the 2+ bradykinin axis with the
licensed arm included, measured with SIMION's dynamics in the file's own field while the exogenous
estimator reads 1.00 on the same pools (`pyrometer.sc.ORDERED_WIDTHS`, lab record, task 125). Quote
the i.i.d. width only beside the ordered one where it exists.

**The temperature-mixture branch is real, but only under a gated guard.** A guard switched between
two voltages with a period long against the ion's internal relaxation time produces a genuine
mixture of temperatures, and on those conditions the exogenous estimator reads a width of 1.013 to
1.105 where the true internal width is 2.52 to 7.13 (lab record, task 151). No stationary trap
condition in this project reaches that branch, and the branch is a property of the gate period
rather than of the voltages: the same pair of voltages gated fast enough reads coherent. On a
gated condition, report `T_u` and `T_amb_E`, take the width from
`pyrometer.timeseries.ordered_width_report` at the programmed period, driven by the flight's time
stream where it has one, weight the two levels by the time each is held rather than by their
collision counts, and do not read a `Z_K` sign as a verdict.

**The recording bias is removed, never reported.** A trajectory file writes a row when a collision
happens, so fast ions are over-represented on the ion side only. Every reported number starts from
the ambient pool: the flight's time stream where it has one, which carries no such weighting, or
else the recorded pool reweighted to ambient (`pyrometer.physics.ambient_pool`), which removes that
weighting exactly for any velocity distribution. Left in, it reaches +337 K (`pyrometer.physics.CORRECTION_TIERS[0].leaves`)
in `T_lsq` at the hardest real condition measured, in the hold region, an order of magnitude past every other error term, and it
is correlated with shape, so no single offset corrects a number that carries it. The one place it
appears is beside the continuity column `T_lsq`, as that column's stated bias, because the column
exists to be compared with published values that carry it too. The shape diagnostics, the
collision-ensemble quantities and `T_lsq` stay on the recorded pool whichever path the ambient
numbers took: their Maxwellian null is built on that pool.

## A worked example

To show every step above on one real trajectory, the example notebook,
`examples/trajectory-walkthrough.ipynb`, flies a single condition: 2+ bradykinin at 35 V guard with
a 10 V traveling-wave bias, 15 V peak-to-peak wave, 3.0 Torr N₂, one ion, 436 µs, one row per
collision, each row the velocity before its collision. It is the 35 V hold of a guard sweep, flown on its own from start to finish. The
notebook's section 7 computes the temperatures and section 8 the diagnostics, the licence and the
tier. Its last cell in section 8 prints the condition's reported line:

```text
T_u      690.7 K  tier 3 (per-condition self-consistent)  correction -17.9 K, sd 0.9 K  [tier 2: 708.6 K, systematic -9.2 to -18.4 K]
T_amb_E  721.7 K  tier 1  block-bootstrap sd 6.6 K
width    licensed on the 4360 us licence flight: sigma_u/sigma_B 0.984 (band +/-0.015), sigma_T 42.7 K (a spread)
shape    excess_K -0.0430  Z_K -15 (coherent)  dT_coll -5.22 K
```

The companion notebook, `examples/reporting-companion.ipynb`, follows this guide's sections in
order on the same file, with the 1+ bradykinin example beside it as a condition the licence
refuses. It is the long form of each step below; its section names are given where they apply.

Read the line against the order above.

1. **`T_u` is 690.7 K at tier 3, with the correction's own standard deviation of 0.9 K.** The file
   carries its own measured correction in a sidecar, `examples/data/<stem>.correction.json`, which
   `pyrometer.sc.load_correction` reads and `pyrometer.mc.tiered_report` takes as its `case`. The
   correction is `f` = 0.0455, the fraction of the excess over the gas temperature by which the
   tier-2 value reads high against the self-consistent model; dividing it out of the 410.6 K excess
   moves `T_u` by −17.9 K. It was measured on a 4 360 µs flight at this file's identical condition,
   with the same protocol as the store's entry for the same condition, `BK-sweep-35V`, which was
   measured on the sweep's own plateau, and the two agree within their statistical uncertainty
   (lab record, tasks 105, 130 and 131). The tier-2 value, 708.6 K, is printed beside it with the band it would
   carry, so the line can be set beside a tier-2 table without recomputing anything. The companion's
   tier-3 subsection, under "One tier per table or fit", walks the sidecar field by field and does
   the arithmetic in the open.
2. **`T_amb_E` is 721.7 ± 6.6 K**, above `T_u`, the ordering expected at this driving level: the
   internal temperature sits a few percent of the excess below its mean-field limit. This is the
   value the licence computes from the reweighted second moment, the one the batch queue reports;
   section 7's estimate from a gas draw reads 722.3 K, inside that standard deviation. The
   companion's "`T_u` against `T_amb_E`" subsection gives the difference four ways, including the
   three quantities that are all called "the Wannier temperature".
3. **The width is licensed, on the licence of record.** `σ_u/σ_B` = 0.984 is quoted as the i.i.d.
   width, with its canonical band (the i.i.d. width is 1 by construction, so its distance from 1
   here is the Monte Carlo's noise at this ensemble size, not a property of the ion), with the ordered width at this condition beside it,
   1.94 ± 0.20 (`pyrometer.sc.ORDERED_WIDTHS`; lab record, task 125), and `σ_T` = 42.7 K as the ion-to-ion spread. The licence is the one
   recorded in the sidecar, taken on the 4 360 µs flight, not a re-run on this file. On its own
   436 µs pool this file's bimodality gate reads 1.06, under its ceiling of 1.2, and the licence
   refuses the pool all the same, as shorter than its 3200 µs floor: the statistic follows the
   ion's position, which a pool this short samples only a few times over. The same condition's
   full sweep plateau reads 1.00, and 436 µs windows cut from it fail the ceiling three times in
   seven (lab record, tasks 105, 107 and 131). The companion shows both licence records, and shows the
   1+ example refused at every pool size.
4. **`T_lsq` is 844.3 K on the recorded pool**, the number to set beside a published
   least-squares value, with its bias against `T_amb_E` of +122.0 K stated beside it. Most of that
   is the recording rule alone: the same fit on the ambient pool reads 744.2 K, 100.1 K lower, and
   is shown in section 7 for comparison only. At this pool size the fit's random gas partners move
   either value by about 2 K.
5. **The shape is coherent.** `excess_K` is −0.0430, i.e., tail-deficient, the signature of the
   confinement drive; `Z_K` is quoted only to its sign and order of magnitude; `dT_coll` agrees in
   sign.

As a single sentence in a methods or results section, that becomes: "`T_u` = 690.7 K (correction
tier 3; correction −17.9 ± 0.9 K; tier 2: 708.6 K), `T_amb_E` = 721.7 ± 6.6 K; the internal-energy
distribution is canonical in i.i.d. width (`σ_u/σ_B` = 0.984, ordered 1.94 ± 0.20, band ±0.015; `σ_T` = 42.7 K); the
relative-speed distribution is tail-deficient (`excess_K` = −0.043)."

If this line joined a table with a condition that cannot reach tier 3, every row of that table
would be reported at tier 2, this one included. The companion's "All points or none" subsection
does exactly that with the 1+ example.

Note that these values come from one realisation of a stochastic collision simulation on a
106 000-event pool. Windows of the same length cut from a longer flight at this condition scatter
by about 10 K in `T_amb_E` and `T_u` (lab record, task 131), and the example is not a calibration
point for bradykinin.
