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
3. **The width, and the diagnostics beside it.** The ion's own width is the ordered width: quote
   it where `pyrometer.sc.ORDERED_WIDTHS` holds an entry for the condition (lab record, task 125).
   Quote `σ_u/σ_B` only as the i.i.d. width, a control on the estimator, with the canonical band
   of ±0.015 (lab record, task 14), and `σ_T` labelled as a spread. Beside them put the condition's
   [diagnostics](reported-quantities.md#diagnostics): its shape class, `Q_het` at the longest
   dwell window, and the drive-axis bimodality with its pool span and path, and the diagnostics
   warning if one fired.
4. **`T_lsq`**, only where a comparison with published least-squares values is wanted: fitted on
   the recorded pool, as published values are, with its recording bias `T_lsq − T_amb_E` beside
   it and the fit grid stated (lab record, task 104). It is the one reported quantity taken from
   the recorded pool, and never the answer.
5. **The shape diagnostics**: `excess_K` for any comparison between conditions, `Z_K` as a sign
   and an order of magnitude only, and `dT_coll` in kelvin.
6. **`T_rate`**, where a dissociation threshold is known and a width is being quoted, with its
   threshold energy and effective sample size.

The batch queue, `pyrometer.batch`, writes one row per file carrying items 1 to 3 except `σ_u/σ_B` and the ordered width,
at tier 2 with the band in kelvin, with `T_u`'s within-recording error and its two terms,
which the queue does not yet calibrate, and with the diagnostics and their warning. A
time-resolved trace from `pyrometer.timeseries.window_report` carries the same items per window,
stops at tier 2 (`pyrometer.timeseries.TIER_CAP`), reports the i.i.d. width in every window, and
reads the drive-axis bimodality once per segment rather than per window
(`pyrometer.timeseries.segment_diagnostics`).

## One tier per table or fit

Every temperature states its correction tier, and a table, a figure or a fit states one tier for
all of its points. `pyrometer.mc.tiered_report_set` enforces this by resolving a whole set to the
highest tier every member can reach, and refuses an explicit request for a tier some member cannot
reach rather than downgrading that member quietly. The reason is structural. A fit reads the
differences between its points, so a correction applied at some points and not at others moves
the fitted slope by an amount that belongs to the correction scheme rather than to the ion, and on
the kinetics fit where it was measured, mixing the two schemes moved the fitted barrier enthalpy
further than either consistent scheme did (lab record, task 97). So a set with one unmeasured
member is a tier-2 set.

## Standing caveats

Five limits travel with every number this package reports. They are stated here in the form a
reader of a paper or a report needs, and the reference entries carry the detail.

**`T_u` reads high, and the tier says how much of that is removed.** Against the self-consistent
model, which moves the ion under the drive and lets it recoil at every collision, the tier-2 `T_u`
overestimates the steady-state internal temperature by +1.5 to +3.1 % (`pyrometer.sc.BAND`) of the
excess over the gas temperature on coherent and Boltzmann-type driving. That band is quoted beside
a tier-2 number as a systematic and is never applied to it. Where a condition's own residual has
been measured, tier 3 removes it instead; 78 conditions (`pyrometer.sc.CORRECTIONS`)
carry such a measurement. 70 are on one 2+ bradykinin guard axis flown in two geometries: 28 in
the stock potential arrays, and 42 in the hold region (region 5 of SLIMPHONY's boards with both of
its junctions), whose case names begin `hold-`. The other 8 are the 6+ ubiquitin test ion in the
hold region, 5 to 40 V (lab record, task 206), whose names carry the ion (`pyrometer.sc.ion_of`). The geometry is read off the name
(`pyrometer.sc.geometry_of`), and a table or fit holds rows of one geometry only:
`pyrometer.mc.resolve_tier` refuses a set that spans two. A condition outside the store can
carry its own measurement in a sidecar file (`pyrometer.sc.load_correction`), whose diagnostics
are judged on load in the same way; the worked example below does. A measured `f` is applied
wherever it exists. On shape class `mixture`, or on `Q_het` at the longest dwell window above
0.00225 (`pyrometer.sc.Q_HET_WARN_MAX`), the number keeps tier 3 and carries the
[diagnostics warning](reported-quantities.md#diagnostics-warning-diagnostics_warning), which is
quoted beside it: the window may pool conditions or be gated, where the tier-2 residual can
change sign and a per-condition `f` is not defined (lab record, task 230). A tier-3 number also
leaves the model-class term of `f`, which is not measured on the 2+ bradykinin axis and is taken
there at the nearest model class's size, 0.005 to 0.017
(`pyrometer.physics.CORRECTION_TIERS[3].leaves`). On 2+ bradykinin the measured residuals exceed
the band's ceiling from a `T_u` of about 580 to 610 K up, i.e., from 25 V guard in the stock
potential arrays and from 22 V in the hold region
(lab record, task 241), so there a tier-3 number is the right one to
quote and a tier-2 number understates its own systematic. The band does
not hold on DC drift, where the residual rises to +10 to +11 % (`pyrometer.sc.BAND_NOTE`) near the
arm's ceiling.

**A width near 1 from replayed velocities is not evidence of a canonical width.** The exogenous
estimator reads close to 1 whether or not the internal energy is canonical: 0.98 to 1.01 on model
pools whose true width is 1.2 to 2.2 (lab record, tasks 56 and 125). So `σ_u/σ_B` is quoted
only as the i.i.d. width, a control on the estimator, and `σ_T`, which comes from the same
ensemble, only as a spread. The ion's own width, under its time-ordered driving, is the ordered
width, 1.4 to 2.2 across the 2+ bradykinin axis, measured with SIMION's dynamics in the file's own
field while the exogenous estimator reads 0.98 to 1.00 on the same pools (`pyrometer.sc.ORDERED_WIDTHS`,
`pyrometer.sc.ordered_width`; lab record, task 125). Quote the i.i.d. width only beside the ordered
one where it exists. No diagnostic turns the i.i.d. width into the ion's width, and none withholds
it: the condition's diagnostics are reported beside it and gate nothing (lab record, task 230).
They do not test whether the drive is deterministic either: a white-noise drive reads unremarkably
on `Q_het` and on the drive-axis bimodality at a true width of 1.60 to 1.66 in nitrogen (lab
record, task 60). For the conditions this package's corrections cover, stochastic heating is
excluded because the drive is a programmed radiofrequency waveform whose coherent component is
measured, not because of any diagnostic reading. The drive-axis bimodality also needs time, not
events: the statistic follows where the ion sits, and a pool of a few hundred microseconds sees a
near-fixed micromotion amplitude, so 436 µs windows of a condition whose full plateau reads 1.00
read above 1.2 in three of seven while the same plateau thinned to a tenth of its events does not (lab record,
tasks 105, 107 and 131). On a pool shorter than 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`)
the reading is therefore marked undetermined. Even at that length a reading near the onset of the
bimodal regime belongs to the one realization it was read on, and two flights at the same voltages
can disagree (lab record, task 107).

**The temperature-mixture branch is real, but only under a gated guard.** A guard switched between
two voltages with a period long against the ion's internal relaxation time produces a genuine
mixture of temperatures, and on those conditions the exogenous estimator reads a width of 1.013 to
1.108 where the true internal width is 2.57 to 7.22 (lab record, task 151). No stationary trap
condition in this project reaches that branch, and the branch is a property of the gate period
rather than of the voltages: the same pair of voltages gated fast enough reads coherent. On a
gated condition, report `T_u` and `T_amb_E`, take the width from
`pyrometer.timeseries.ordered_width_report` at the programmed period, driven by the flight's time
stream where it has one, weight the two levels by the time each is held rather than by their
collision counts, and do not read a `Z_K` sign as a verdict. Expect the diagnostics warning there:
on the gated set of record it fires on all three files (lab record, task 231).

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

**The rotation of nitrogen is neither modelled nor measured.** The simulated collisions and the
internal energy model both treat N2 as a structureless sphere. If its rotation takes up energy from
the ion, `T_u` in nitrogen reads high, by an amount this project has not measured
([rotation of nitrogen](glossary.md#rotation-of-nitrogen)). The self-consistent model makes the
same assumption, so neither the tier-2 band nor a tier-3 correction contains the term. State it
beside a temperature in nitrogen, and apply it to none.

## A worked example

To show every step above on one real trajectory, the example notebook,
`examples/trajectory-walkthrough.ipynb`, flies a single condition: 2+ bradykinin at 35 V guard with
a 10 V traveling-wave bias, 15 V peak-to-peak wave, 3.0 Torr N₂, one ion, 436 µs, one row per
collision, each row the velocity before its collision. It is the 35 V hold of a guard sweep, flown on its own from start to finish. The
notebook's section 7 computes the temperatures and section 8 the diagnostics and the tier. Its last cell in section 8 prints the condition's reported line:

```text
T_u      706.0 K  tier 3 (per-condition self-consistent)  correction -13.7 K, sd 0.8 K  [tier 2: 719.7 K, systematic -6.2 to -12.7 K]
T_amb_E  721.7 K  tier 1  block-bootstrap sd 6.6 K
width    i.i.d. sigma_u/sigma_B 0.978 (a control), sigma_T 42.9 K (a spread); ordered width 2.00 +/- 0.21
shape    excess_K -0.0430  Z_K -15 (coherent)  dT_coll -5.22 K
```

The companion notebook, `examples/reporting-companion.ipynb`, follows this guide's sections in
order on the same file, with the 1+ bradykinin example beside it as a condition that carries no
measured correction and whose drive-axis bimodality reads high. It is the long form of each step below; its section names are given where they apply.

Read the line against the order above.

1. **`T_u` is 706.0 K at tier 3, with the correction's own standard deviation of 0.8 K.** The file
   carries its own measured correction in a sidecar, `examples/data/<stem>.correction.json`, which
   `pyrometer.sc.load_correction` reads and `pyrometer.mc.tiered_report` takes as its `case`. The
   correction is `f` = 0.0335, the fraction of the excess over the gas temperature by which the
   tier-2 value reads high against the self-consistent model; dividing it out of the 421.7 K excess
   moves `T_u` by −13.7 K. It was measured on a 4 360 µs flight at this file's identical condition,
   with the same protocol as the store's entry for the same condition, `BK-sweep-35V`, which was
   measured on the sweep's own plateau, and the two agree within their statistical uncertainty
   (lab record, tasks 105, 130 and 131). The tier-2 value, 719.7 K, is printed beside it with the band it would
   carry, so the line can be set beside a tier-2 table without recomputing anything. The correction
   is a little larger than the band's upper end allows, as it is on every stored 2+ bradykinin
   condition this hot. The companion's
   tier-3 subsection, under "One tier per table or fit", walks the sidecar field by field and does
   the arithmetic in the open.
2. **`T_amb_E` is 721.7 ± 6.6 K**, above `T_u`, the ordering expected at this driving level: at
   tier 3 the internal temperature sits 3.7 % of the excess below its mean-field limit, nearly all
   of it the correction, and at tier 2 the two agree within 3 K. This is the
   value `pyrometer.sc.diagnose_condition` computes from the reweighted second moment, the one the batch queue reports;
   section 7's estimate from a gas draw reads 722.3 K, inside that standard deviation. The
   companion's "`T_u` against `T_amb_E`" subsection gives the difference four ways, including the
   three quantities that are all called "the Wannier temperature".
3. **The ion's width is the ordered width, 2.00 ± 0.21** at this condition
   (`pyrometer.sc.ORDERED_WIDTHS`; lab record, task 125). `σ_u/σ_B` = 0.978 is quoted beside it
   only as the i.i.d. width, a control, with its canonical band. It lies 0.022 below 1, just outside
   that band and 1.6 times the single-run noise floor. The i.i.d. width is 1 by
   construction, and two other random streams on this file read 0.981 (the companion) and 0.994 (lab
   record, task 131), so most of the distance is the Monte Carlo's noise and none of it is a property
   of the ion. `σ_T` = 42.9 K is quoted as a spread of the exogenous ensemble. The
   diagnostics beside them are the ones recorded in the sidecar, taken on the 4 360 µs flight, not
   a re-run on this file: shape class `coherent`, `Q_het` at the longest dwell window 0.00012, and a
   drive-axis bimodality of 1.00, so no warning fires. On this file's own 436 µs pool the
   bimodality is undetermined, the pool being shorter than 3200 µs: the statistic follows the
   ion's position, which a pool this short samples only a few times over. The same condition's
   full sweep plateau reads 1.00, and 436 µs windows cut from it read above 1.2 in three of seven
   (lab record, tasks 105, 107 and 131). The companion shows both readings, and shows the 1+
   example's bimodality reading high at every pool size.
4. **`T_lsq` is 844.3 K on the recorded pool**, the number to set beside a published
   least-squares value, with its bias against `T_amb_E` of +122.0 K stated beside it. Most of that
   is the recording rule alone: the same fit on the ambient pool reads 744.2 K, 100.1 K lower, and
   is shown in section 7 for comparison only. At this pool size the fit's random gas partners move
   either value by about 2 K.
5. **The shape is coherent.** `excess_K` is −0.0430, i.e., tail-deficient, the signature of the
   confinement drive; `Z_K` is quoted only to its sign and order of magnitude; `dT_coll` agrees in
   sign.

As a single sentence in a methods or results section, that becomes: "`T_u` = 706.0 K (correction
tier 3; correction −13.7 ± 0.8 K; tier 2: 719.7 K), `T_amb_E` = 721.7 ± 6.6 K; the internal-energy
width under time-ordered driving is 2.00 ± 0.21 of canonical (i.i.d. control `σ_u/σ_B` = 0.978,
band ±0.015; exogenous spread `σ_T` = 42.9 K); the relative-speed distribution is tail-deficient
(`excess_K` = −0.043)."

If this line joined a table with a condition that has no measured correction, every row of that table
would be reported at tier 2, this one included. The companion's "All points or none" subsection
does exactly that with the 1+ example.

Note that these values come from one realisation of a stochastic collision simulation on a
106 000-event pool. Windows of the same length cut from a longer flight at this condition scatter
by about 10 K in `T_amb_E` and `T_u` (lab record, task 131), and the example is not a calibration
point for bradykinin.
