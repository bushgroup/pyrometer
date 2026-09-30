# Reporting guide

This guide says what to quote for one simulated condition, in what order, and which caveats have
to travel with the numbers. Every quantity it names is defined in
[reported-quantities.md](reported-quantities.md), and every word it uses in a sense narrower than
everyday ion mobility usage is defined in the [glossary](glossary.md); this guide defines nothing
of its own. It ends with a worked example that carries one real trajectory from the package's
example notebook through to a reported line.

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
2. **One recorded row is one collision.** The ambient reweighting that every reported number
   starts from inverts exactly that recording rule, and a file written at fixed time steps, or
   thinned on export, breaks it silently.

## What to quote, in order

For one segmented condition, quote these, in this order.

1. **`T_u` with its correction tier.** At tier 2, the default, put the systematic band beside it
   as two negative kelvin values. At tier 3, put the correction's own uncertainty beside it and
   name the stored measurement it came from. If a block-bootstrap interval was computed, it goes
   here too.
2. **`T_amb_E`**, at tier 1, with its contiguous-block bootstrap standard deviation. It is always
   printed beside `T_u`, because it is the number two-temperature theory and every Wannier-type
   estimate is comparable with.
3. **The width licence verdict**, and the failing gates if any. On a licensed condition, quote
   `σ_u/σ_B` with the canonical band of ±0.015 (lab record, task 14) and `σ_T` labelled as a
   spread. On an exposed condition quote neither as a width.
4. **`T_lsq`**, only where a comparison with published least-squares values is wanted: fitted on
   the recorded pool, as published values are, with its recording bias `T_lsq − T_amb_E` beside
   it and the fit grid stated (lab record, task 104). It is the one reported quantity taken from
   the recorded pool, and never the answer.
5. **The shape diagnostics**: `excess_K` for any comparison between conditions, `Z_K` as a sign
   and an order of magnitude only, and `dT_coll` in kelvin.
6. **`T_rate`**, where a dissociation threshold is known and a width is being quoted, with its
   threshold energy and effective sample size.

The batch queue, `pyrometer.batch`, writes one row per file carrying items 1 to 3 except `σ_u/σ_B`,
at tier 2 with the band in kelvin, and with no confidence interval: one seeded run per file. A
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
own residual has been measured, tier 3 removes it instead; 28 conditions (`pyrometer.sc.CORRECTIONS`)
carry such a measurement, all on one 2+ bradykinin guard axis. Above about 740 K of driving the
measured residuals start to exceed the band's ceiling (lab record, task 70), so there a tier-3
number is the right one to quote and a tier-2 number understates its own systematic. The band does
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
corrections do not move when a width is withdrawn.

**The temperature-mixture branch is real, but only under a gated guard.** A guard switched between
two voltages with a period long against the ion's internal relaxation time produces a genuine
mixture of temperatures, and on those conditions the exogenous estimator reads a width of 1.007 to
1.095 where the true internal width is 2.77 to 6.78 (lab record, task 35). No stationary trap
condition in this project reaches that branch, and the branch is a property of the gate period
rather than of the voltages: the same pair of voltages gated fast enough reads coherent. On a
gated condition, report `T_u` and `T_amb_E`, take the width from
`pyrometer.timeseries.ordered_width_report` at the programmed period, and do not read a `Z_K` sign
as a verdict.

**The recording bias is removed, never reported.** A trajectory file writes a row when a collision
happens, so fast ions are over-represented on the ion side only. Every reported number starts from
the pool reweighted to ambient (`pyrometer.physics.ambient_pool`), which removes that weighting
exactly for any velocity distribution. Left in, it reaches +307 K (`pyrometer.physics.CORRECTION_TIERS[0].leaves`)
at the hardest real condition measured, an order of magnitude past every other error term, and it
is correlated with shape, so no single offset corrects a number that carries it. The one place it
appears is beside the continuity column `T_lsq`, as that column's stated bias, because the column
exists to be compared with published values that carry it too.

## A worked example

To show every step above on one real trajectory, the example notebook,
`examples/trajectory-walkthrough.ipynb`, flies a single condition: 1+ bradykinin at 35 V guard,
10 V peak-to-peak wave, 2.5 Torr N₂, one ion, 501 µs, one row per collision. The notebook's
section 7 computes the temperatures and section 8 the diagnostics, the licence and the tier. Its
last cell in section 8 prints the condition's reported line:

```text
T_u      539.3 K  tier 2 (recoil-corrected exogenous)  systematic -5.4 to -10.8 K
T_amb_E  546.4 K  tier 1  block-bootstrap sd 5.2 K
width    not licensed: no_bimodal_driven_component (ambient bimodality 1.87, ceiling 1.2)
shape    excess_K -0.0216  Z_K -5 (coherent)  dT_coll -2.38 K
```

Read it line by line against the order above.

1. **`T_u` is 539.3 K at tier 2, with a systematic of −5.4 to −10.8 K.** The file is not in the
   package's registry, so it has no stored correction and cannot reach tier 3 by construction.
   The systematic is the band applied to this condition's excess of 241 K over the gas
   temperature: if the band holds here, the self-consistent temperature sits between 528.5 and
   533.9 K. It is stated, not subtracted.
2. **`T_amb_E` is 546.4 ± 5.2 K**, above `T_u`, which is the ordering expected at this driving
   level: the internal temperature sits a few percent of the excess below its mean-field limit.
   This is the value the licence computes from the reweighted second moment, the one the batch
   queue reports; section 7's estimate from a gas draw reads 547.0 K, inside that standard
   deviation.
3. **The width is not licensed.** Three of the licence's checks pass and the bimodality gate
   fails, at 1.87 against a ceiling of 1.2: the ion's velocity along the confinement axis spends
   its time at the turning points of a coherent oscillation. The notebook's exogenous
   `σ_u/σ_B` reads 0.988, and it is not quoted, because on an exposed condition that number is an
   estimator reading rather than a width. `σ_T` is left out for the same reason.
4. **`T_lsq` is 600.2 K on the recorded pool**, the number to set beside a published
   least-squares value, with its bias against `T_amb_E` of +53.1 K stated beside it. Most of that
   is the recording rule alone: the same fit on the ambient pool reads 552.4 K, 47.8 K lower, and
   is shown in section 7 for comparison only. At this pool size the fit's random gas partners move
   either value by about 2 K.
5. **The shape is coherent.** `excess_K` is −0.0216, i.e., tail-deficient, the signature of the
   confinement drive; `Z_K` is quoted only to its sign and order of magnitude; `dT_coll` agrees in
   sign.

As a single sentence in a methods or results section, that becomes: "`T_u` = 539.3 K (correction
tier 2; systematic −5.4 to −10.8 K), `T_amb_E` = 546.4 ± 5.2 K; the internal-energy width is not
licensed at this condition (ambient bimodality 1.87 > 1.2) and is not reported; the relative-speed
distribution is tail-deficient (`excess_K` = −0.022)."

Note that these values come from one seeded realisation of a stochastic collision simulation on
an 82 000-event pool, so a different seed moves `T_u` by about 0.42 K standard deviation (lab
record, task 98) and the least-squares fit by a few kelvin, and the example is not a calibration
point for bradykinin.
