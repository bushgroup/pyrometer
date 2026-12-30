# Glossary

This glossary defines the words that pyrometer uses. They are the words of the manuscript that
describes it, cited here as "the manuscript", together with those that the package needs and the
manuscript does not. It is written for a mass spectrometrist who knows ion activation, drift
physics, and two-temperature theory and has not seen this project. Several of these words mean
something narrower here than in everyday ion mobility and mass spectrometry usage, and those
entries say so with a "Not to be confused with" line. Where a word has changed, the earlier one is
on the `*Also:*` line of its entry.

The reported quantities (`T_u`, `T_u_f`, `T_cm`, `T_rs`, `σ_T`, the width ratio `σ_u/σ_B`, the
chronological width, `Z_K`, `excess_K`, `dT_coll`, `Q_het`, `CV_T`, the rate price, the correction
tiers, the systematic band, and the condition diagnostics with their one warning) are defined in a
companion document, [reported-quantities.md](reported-quantities.md), and
[reporting-guide.md](reporting-guide.md) says which of them to quote for a given condition and
which caveats travel with them. Where an entry here needs one of the quantities, it names it and
links to its definition there.

## How to read an entry

Each entry has the same shape, and a reader can stop after its first line.

1. **One plain sentence**, the part to take away.
2. **The precise definition**, with at most one defining equation.
3. **Not to be confused with**, only where the word differs from its everyday IM-MS sense.
4. **Where it enters**, the `pyrometer` function, class, or constant through which the idea reaches
   the code, or a statement that it has no public entry point.
5. **Source**, for physics-background entries: one published source, by author, year, and DOI.

The order runs from physics background to the conventions built on it, i.e., recording and
weighting, driving and regimes, estimators, and simulated conditions, and ends with the files of an
acquisition, so the document can be read top to bottom or used to look a word up.

**Heading form.** Every term is one `###` heading. Its symbols, if any, are written in backticks in
the heading itself, after a comma. Other names for the same thing sit on an `*Also:*` line
immediately below the heading, separated by commas, with symbols again in backticks. Any document
added to `docs/` that defines terms uses the same form, so a tool can read what the documents
define from their headings alone. `tools/check_public.py` resolves every `pyrometer.*` name these
documents cite, so a renamed function cannot orphan an entry.

A definition here holds for any instrument. A value measured on one ion and one device is given
only as an example, labelled as such, and cites the manuscript or its Supporting Information. "The
device of the manuscript" is the one simulated there, a traveling-wave structure whose ions are
driven by a raised guard potential.

## Physics background

### Maxwell–Boltzmann speed distribution
*Also:* Maxwellian

The distribution of speeds in a gas at thermal equilibrium at one temperature.

For relative speeds between an ion and a gas particle at temperature `T`, with reduced mass `μ`,
`f_MB(s) = 4πs² (μ/2πk_BT)^(3/2) exp(−μs²/2k_BT)`. Its shape does not depend on `T`, so its
dimensionless moment ratios are fixed numbers, and a departure from them measures non-Boltzmann
shape rather than temperature.

**Where it enters:** `pyrometer.physics.fit_maxwell`, `pyrometer.metric.boltzmann_speeds`, and
`pyrometer.rng.gas_draw` for the thermal gas partners.

**Source:** Mason and McDaniel (1988), [10.1002/3527602852](https://doi.org/10.1002/3527602852).

### Relative speed, `s`, `f(s)`
*Also:* relative speed distribution, lab frame, relative-speed method

The speed of the ion relative to the gas particle it meets, and the distribution of that speed
over many collisions.

`s = |v_ion − v_gas|`, where `v_ion` is the velocity of the ion in the lab frame (the rest frame of
the instrument) at a collision and `v_gas` a velocity drawn from the thermal gas. The
relative-speed method fits a Maxwell–Boltzmann curve to `f(s)` built from simulated trajectories
and reports the temperature of the fit,
[`T_rs`](reported-quantities.md#relative-speed-temperature-t_rs). Which ion velocities enter
`f(s)`, and with what weight, is the subject of the [recorded pool](#recorded-pool), [time-weighted
pool](#time-weighted-pool), and [pipe weighting](#pipe-weighting) entries below.

**Where it enters:** `pyrometer.physics.relative_speed_fit`, `pyrometer.physics.mean_rel_speed`.

**Source:** Allen and Bush (2016),
[10.1007/s13361-016-1479-9](https://doi.org/10.1007/s13361-016-1479-9).

### Effective temperature
*Also:* two-temperature theory, Wannier temperature, Wannier, `v_d`

The temperature a field-driven ion's random motion relative to the gas corresponds to.

In two-temperature theory the ion's mean energy relative to the gas defines it, and for a drift
tube it takes the familiar form `T_eff = T_gas + m_g v_d²/(3k_B)`, with `m_g` the gas mass and
`v_d` the drift velocity. This project uses the term for the temperature of the ion's internal
energy steady state, which is what an activation or dissociation experiment responds to, and keeps
translational estimates as comparison columns.

**Not to be confused with** three distinct quantities that all carry the name of Wannier and can
differ widely on the same trajectory: the drift-velocity form above, which reads close to the gas
temperature for a trapped ion with no net drift; the same expression evaluated with the full
mean-square velocity of the ion on the recorded pool, which still carries the recording bias; and
that expression on the time-weighted pool, which is the center-of-mass temperature
[`T_cm`](reported-quantities.md#center-of-mass-temperature-t_cm), the translational comparison
column reported here. In IM-MS usage "effective temperature" usually means the drift form alone,
or, in rf traps and guides, the treatment of Tolmachev et al. (2004),
[10.1016/j.jasms.2004.07.014](https://doi.org/10.1016/j.jasms.2004.07.014).

**Where it enters:** `pyrometer.physics.wannier_T_drift`, `pyrometer.physics.wannier_T_from_v2`,
`pyrometer.physics.T_mean_energy`.

**Source:** Wannier (1953),
[10.1002/j.1538-7305.1953.tb01426.x](https://doi.org/10.1002/j.1538-7305.1953.tb01426.x).

### Collision rate, `ν_coll`
*Also:* collision frequency, recorded collision rate

How many gas collisions an ion undergoes per second.

For hard spheres the rate at ion speed `|v|` is `ν_HS(|v|) = n σ ⟨|v − v_gas|⟩`, the gas number
density times the collision cross section times the mean relative speed against the thermal gas. It
rises with the ion's speed, which is why a recording with one collision record per collision
over-represents fast ions.

**Not to be confused with** the model's reference hazard `nu_ref`, an internal rate scale of the
self-consistent model whose default is not a physical rate.

**Where it enters:** `pyrometer.physics.record_rate`, `pyrometer.sc.model_rates`,
`pyrometer.sc.nu_ref_from_rate`.

**Source:** Mason and McDaniel (1988), [10.1002/3527602852](https://doi.org/10.1002/3527602852).

### Momentum relaxation rate, `ν_drag`
*Also:* `τ_drag`, momentum relaxation time, drag rate, `m_g`, `m_i`

The rate at which collisions make an ion forget its velocity, slower than the collision rate by
roughly the ratio of the struck mass to the ion mass.

`ν_drag = (2 m_a m_g / ((m_a + m_g) m_i)) ν_coll`, where `m_a` is the pseudo-atom mass, `m_g` the
gas mass, and `m_i` the ion mass, and `τ_drag = 1/ν_drag`. It falls with ion mass, so at fixed
instrument settings a heavier ion is driven more coherently.

**Not to be confused with** the momentum-transfer collision frequency of transport theory, which
uses the gas and ion masses alone; here the gas particle strikes the pseudo-atom and not the whole
ion, so `m_a` takes the place of the ion mass in the reduced mass of the colliding pair, following
the collision model the internal energy is computed with.

**Where it enters:** `pyrometer.sc.model_rates`, which returns the collision rate, the mass factor,
and `ν_drag` together.

**Source:** Prell (2024), [10.1016/j.ijms.2024.117290](https://doi.org/10.1016/j.ijms.2024.117290).

### Internal energy, `u`
*Also:* internal temperature, `T_int`, vibrational energy

The energy stored in the ion's internal degrees of freedom, and the temperature a thermal ion with
that energy would have.

The collision model evolves each ion's internal energy `u` one collision at a time, and a
temperature is read from it through the ion's caloric curve `U(T)`, the integral of its heat
capacity. Only vibration is carried; rotation is assumed to follow it, which the internal
relaxation time entry below justifies. The project's reported internal temperature and its spread
are [`T_u`](reported-quantities.md#steady-state-internal-temperature-t_u) and
[`σ_T`](reported-quantities.md#internal-temperature-spread-σ_t).

**Where it enters:** `pyrometer.mc.simulate`, `pyrometer.mc.steady_state_report`,
`pyrometer.data.HeatCapacity`.

**Source:** Prell (2024), [10.1016/j.ijms.2024.117290](https://doi.org/10.1016/j.ijms.2024.117290).

### Heat capacity, `c(T)`
*Also:* heat-capacity profile, caloric curve, `peptide` profile

How much internal energy it takes to raise the ion's temperature by one Kelvin.

`c(T) = (3N − 6) c_dof(T)` for an ion of `N` atoms, with `c_dof(T)` a class-averaged vibrational
heat capacity per degree of freedom from computed spectra. Every ion here uses the `peptide`
profile. Its integral gives the caloric curve that converts internal energy into temperature, and
the [canonical width](#canonical-width-σ_b) at temperature `T` follows from it.

**Not to be confused with** the `peptide90` profile shipped alongside it in the reference code,
which has no counterpart in the published tables and no documented provenance, and is not used.

**Where it enters:** `pyrometer.data.HeatCapacity`, `pyrometer.data.HeatCapacity.sigma_canonical`,
`pyrometer.batch.HC_PROFILE`.

**Source:** Paris, Green, and Prell (2025),
[10.1021/jasms.5c00008](https://doi.org/10.1021/jasms.5c00008).

### Canonical distribution
*Also:* canonical, Boltzmann distribution, thermal ensemble

The spread of internal energies that an ensemble at one temperature would have.

`P(E) ∝ ρ(E) exp(−E/k_BT)`, with `ρ(E)` the density of vibrational states. Its standard deviation
is the [canonical width](#canonical-width-σ_b), `σ_B`. Here "canonical" is a statement about the
internal-energy distribution of the ion: an ion whose internal energy has that width is described
by a single temperature, whatever the speed distribution driving it looks like. The quantity that
tests this is the [width ratio](reported-quantities.md#width-ratio-σ_uσ_b), `σ_u/σ_B`, taken under
the ion's own time-ordered drive, i.e., the [chronological
width](reported-quantities.md#chronological-width). The width ratio of an independent resample, the
resampled width, is a control.

**Not to be confused with** a Boltzmann speed distribution. The two part company: supplied with
independently resampled velocities, the internal-energy model returns a canonical internal energy
from a driving speed distribution that is visibly non-Boltzmann.

**Where it enters:** `pyrometer.data.HeatCapacity.sigma_canonical`.

**Source:** Paris, Green, and Prell (2025),
[10.1021/jasms.5c00008](https://doi.org/10.1021/jasms.5c00008).

### Canonical width, `σ_B`
*Also:* `sigma_B`, thermal width

The standard deviation of the internal energy of an ensemble at thermal equilibrium at one
temperature.

`σ_B = √(k_B T² c(T))`, with `c(T)` the [heat capacity](#heat-capacity-ct) of the ion. It is the
width of the [canonical distribution](#canonical-distribution), and it is the denominator of the
[width ratio](reported-quantities.md#width-ratio-σ_uσ_b): an ensemble whose standard deviation of
internal energy, `σ_u`, equals `σ_B` at the same mean has a width ratio of 1.

**Not to be confused with** the ratio `σ_u/σ_B`, for which earlier versions of these documents used
the name "canonical width".

**Where it enters:** `pyrometer.data.HeatCapacity.sigma_canonical`.

**Source:** Paris, Green, and Prell (2025),
[10.1021/jasms.5c00008](https://doi.org/10.1021/jasms.5c00008).

### Fourth-moment ratio, `K`
*Also:* kurtosis, tail-heavy, tail-deficient, `β_s`, `β_MB`

A number that says whether a speed distribution has heavier or lighter tails than a thermal one.

`K = ⟨s⁴⟩/⟨s²⟩²`, which is exactly 5/3 for any Maxwell–Boltzmann distribution. Above 5/3 the
distribution is tail-heavy, i.e., it has more fast and slow encounters than thermal at the same
mean energy; below 5/3 it is tail-deficient. The project's shape statistics built on it compare `K`
against a Boltzmann null drawn on the same pool,
[`excess_K`](reported-quantities.md#shape-excess-excess_k) and
[`Z_K`](reported-quantities.md#shape-significance-z_k).

**Where it enters:** `pyrometer.physics.shape_K`, `pyrometer.physics.K_MB`.

**Source:** Mason and McDaniel (1988), [10.1002/3527602852](https://doi.org/10.1002/3527602852).

### Superstatistics
*Also:* mixture of temperatures, temperature wander

A distribution made by averaging thermal distributions over a temperature that itself varies,
which is always wider than a single-temperature distribution with the same mean.

For a mixture of Maxwellians whose local temperature has coefficient of variation `CV_T`,
`K = (5/3)(1 + CV_T²)` exactly, so a mixture can only be tail-heavy. A per-ion energy content that
wanders slowly compared with the collision rate produces this, and so does pooling physically
different conditions into one sample.

**Where it enters:** `pyrometer.metric.heterogeneity`, `pyrometer.benchmark.mixture_time_weighted`.

**Source:** Beck and Cohen (2003),
[10.1016/S0378-4371(03)00019-0](https://doi.org/10.1016/S0378-4371(03)00019-0).

### Internal relaxation time, `τ_int`
*Also:* rotational–vibrational equilibration, `Z_rot`, equilibration time

How quickly collisions bring the ion's internal energy to its steady state after the driving
changes.

`τ_int` is the time constant of an exponential fit to the collision model's own relaxation trace,
and it falls as the pressure rises. For example, the internal temperature of 2+ bradykinin on the
device of the manuscript, at 3 Torr, follows its translational temperature within 2.2 µs (the
manuscript). `Z_rot`, the number of collisions per e-folding of rotational energy, is smaller
still, so treating rotation as following vibration costs nothing measurable.

**Not to be confused with** the lag between a translational and an internal transition read off a
recorded trajectory, a separate measurement that is consistent with zero here, and with the
momentum relaxation time `τ_drag`.

**Where it enters:** `pyrometer.sc.DWELL_MIN_US` and `pyrometer.sc.DWELL_TAUS_US`, which set the
windows the internal energy is taken to follow.

**Source:** Prell (2024), [10.1016/j.ijms.2024.117290](https://doi.org/10.1016/j.ijms.2024.117290).

### Microcanonical rate, `k(E)`
*Also:* RRKM rate, RRK rate

The dissociation rate of an ion with a fixed internal energy `E`.

`k(E) ∝ N‡(E − E₀)/ρ(E)`, the number of transition-state states above the threshold `E₀` over the
density of states of the ion, counted here by the Beyer–Swinehart algorithm (Beyer and Swinehart,
1973, [10.1145/362248.362275](https://doi.org/10.1145/362248.362275)). The project uses it only up
to a constant, inside a ratio in which every prefactor cancels, to ask what temperature a thermal
ensemble would need to dissociate at the rate the actual distribution does.

**Where it enters:** no public entry point. The manuscript uses it for the [rate
price](reported-quantities.md#rate-price) of a width.

**Source:** Marcus (1952), [10.1063/1.1700424](https://doi.org/10.1063/1.1700424).

### Eyring barrier, `ΔH‡`, `ΔS‡`
*Also:* Eyring fit, activation enthalpy, activation entropy, enthalpy of activation, entropy of activation

The activation enthalpy and entropy obtained by fitting measured rate constants against
temperature.

`k = (k_BT/h) exp(ΔS‡/R) exp(−ΔH‡/RT)`, fitted with `T` the reported internal temperature at each
activation condition. One fit uses one correction tier for all of its points, because mixing tiers
biases any quantity read off differences between conditions.

**Where it enters:** `pyrometer.physics.CORRECTION_TIERS` carries the one-tier rule. The fit itself
is the kinetic analysis of the manuscript and has no public entry point.

**Source:** Eyring (1935), [10.1063/1.1749604](https://doi.org/10.1063/1.1749604).

### Survival yield, `SY`
*Also:* `ln SY`, survival fraction

The fraction of precursor ions still intact after activation.

`SY = I_prec / (I_prec + Σ I_products)`. In the manuscript it is read as a function of the [CLOCK
duration](#activation-sequence), i.e., the time for which the guard potential is raised, and the
slope of `ln SY` against that duration gives a first-order rate, so the observable is kinetic
rather than a single-point calibration. Which product channels the sum runs over is stated in the
Supporting Information.

**Not to be confused with** the survival yield of thermometer-ion calibrations, where one yield at
one activation setting is mapped onto an internal-energy or effective-temperature scale.

**Where it enters:** no public entry point. `pyrometer.uimf.UimfFile.window_intensity` integrates
the m/z windows, and the yield arithmetic belongs to the experiment.

**Source:** Gabelica, Karas, and De Pauw (2003),
[10.1021/ac034473a](https://doi.org/10.1021/ac034473a).

### Block bootstrap
*Also:* time-block bootstrap, `n_blocks`

An error bar made by resampling contiguous blocks of a trajectory, so that correlations between
nearby collisions survive the resampling.

The collision records of a trajectory are not independent: consecutive collisions of one ion share
its velocity history. Resampling contiguous time blocks keeps that structure, whereas resampling
individual records treats them as independent and understates the uncertainty. Blocks keep only
correlations shorter than a block, though. The time average `⟨v²⟩` of a single trapped ion can stay
weakly correlated over times longer than a block, so a block bootstrap of one recording still
understates how much independent recordings scatter. `pyrometer.mc.between_factor` scales it to
that scatter (see the [error bar of `T_u`](reported-quantities.md#error-bar-of-t_u-t_u_sd)).

**Not to be confused with** the bootstrap of the published relative-speed fit, which resamples
individual records.

**Where it enters:** `pyrometer.rng.block_bootstrap`, `pyrometer.metric.noise_floor`,
`pyrometer.mc.between_factor`.

**Source:** Künsch (1989), [10.1214/aos/1176347265](https://doi.org/10.1214/aos/1176347265).

## Conventions: recording and weighting

### Collision record
*Also:* row, event, collision row

What the recording program writes at every collision: the time of the collision and the velocity of
the ion before it.

A trajectory file of collisions holds one collision record per collision, and in the file each is
one row. Because an ion that moves fast collides often, the collision records of a flight are not
an even sample of its time.

**Not to be confused with** a row of a [time stream](#time-stream-row_is), which is written at an
interval of flight time and not at a collision, or with a recording program that writes the
velocity after the collision (see `recording_side` in the next entry).

**Where it enters:** `pyrometer.traj.ROW_IS`, whose value `collision` marks a file of them, and
`pyrometer.traj.require_rows`.

### Recorded pool
*Also:* recording rule, recording weighting, collision-weighted pool

The [collision records](#collision-record) of one condition, i.e., the ion velocities that a
trajectory file of collisions (`row_is` `collision`) actually contains.

A simulation that writes a collision record at each collision samples the ion at a rate
proportional to its own collision rate `ν_HS(|v_ion|)`, so fast ions are over-represented. The
weighting is on the ion side only; the gas partner is not recorded. Shape statistics are computed
on this pool, because their Boltzmann null carries the same weighting. Which side of the collision
the recorded velocity is on is a property of the recording program, stated in the condition block
of the file as `recording_side`. `pre`, the velocity the collision rate was evaluated on, is the
pool every reported number is defined on. A record written by the marker recording of SIMION with
the stock hard-sphere program is `post`, the velocity after the collision, and a temperature taken
on such records reads low by the energy the ion has on average just lost to the gas, about
`2m_g/m_i` of its excess temperature (Supporting Information). A file whose condition block has no
`recording_side` is `post`. The [recording guide](simion-recording-guide.md) says how a `pre` file
is written.

**Not to be confused with** the true collision ensemble of transport theory, in which the gas
partner is flux-weighted as well.

**Where it enters:** `pyrometer.physics.record_rate`, `pyrometer.metric.MODES`.

### Pipe weighting
*Also:* the pipe, pipe bias

The published processing chain, which pairs collision-weighted ion velocities with freshly drawn
thermal gas velocities and so biases every temperature fitted from it upward.

The resulting distribution is a hybrid that describes no physical ensemble: the ion side carries
the recording weighting and the gas side does not. The bias is one-sided, grows with driving, and
depends on the shape of the velocity distribution of the ion, so it cannot be treated as a fixed
offset. It reaches hundreds of kelvin at the hardest conditions of the manuscript (Supporting
Information), and it is removed before anything but the comparison column
[`T_rs`](reported-quantities.md#relative-speed-temperature-t_rs) is computed.

**Where it enters:** `pyrometer.physics.pipe_bias_factor`, `pyrometer.physics.pipe_bias_dT`.

### Time-weighted pool
*Also:* ambient pool, ambient reweighting, ambient distribution, time average, time-uniform pool, time-averaged pool

The collision records of one condition, each weighted by the mean time between collisions at the
recorded speed, so that the pool is the time average of the flight.

The recorded pool reweighted by `w ∝ 1/ν_HS(|v_ion|)`, normalized to unit mean. The weight undoes
the recording weighting exactly for any average that does not depend on the history of the ion, and
it assumes nothing about the shape of the velocity distribution. Two-temperature theory refers to
this distribution, and every temperature reported here except `T_rs` is taken from it.

**Not to be confused with** a pool at the ambient, i.e., laboratory or bath-gas, temperature.
"Ambient pool" was the earlier name, and the name of correction tier 1 in the code is still
`ambient`.

**Where it enters:** `pyrometer.physics.time_weights`, `pyrometer.physics.time_weighted_pool`, and
`pyrometer.physics.time_weighted_source`, which hands a consumer the pool and its weights on
whichever of the two [time-weighted
paths](reported-quantities.md#time-weighted-path-time_weighted_path) the flight allows.

### Time stream, `row_is`
*Also:* timestep file, companion file, collision stream

A trajectory file whose rows are the ion's velocity sampled at equal intervals of flight time,
instead of one row per collision.

Every trajectory file states what one of its rows is in the `row_is` of its condition block:
`collision`, the recorded pool, or `timestep`, one row per fixed interval `dt` of flight time. A
time stream is already a time average, its plain mean being the one that the weights of the
[time-weighted pool](#time-weighted-pool) reconstruct from the recorded pool, so it must never be
reweighted. Treated as collisions, it reads `T_cm` and `T_u` low, with nothing to show it. A time
stream is written as a companion file beside the collision file of the same flight, never in place
of it. The recording program `examples/simion/pyrometer_hs1.lua` writes its text at the end of the
first time step that ends at or past each interval, with the velocity that step flew with, and the
converter pairs it with its recording ([recording
guide](simion-recording-guide.md#the-time-stream)). The two files carry one `flight_id` and each
names the other as its `companion`, and a timestep file also states its interval `dt_us` and
carries the weight of each row, `ticks`, the number of intervals the row stands for. The time
average of a quantity is then its `ticks`-weighted plain mean. A condition block with no `row_is`
is `collision`, and one with no `companion` has none. Every reader in the package that hands
velocities to an estimator reads collision records and refuses a `timestep` file, naming the file
and the reader. The pair is opened together, from either file, with the tie checked, and each
consumer of a time average takes the time stream as its `timestep=` argument, reads it when it is
there and reweights the collision records otherwise, naming the path it took ([time-weighted
path](reported-quantities.md#time-weighted-path-time_weighted_path)).

**Not to be confused with** a row written into the recording itself at fixed times, which the
[recording guide](simion-recording-guide.md) forbids: the time stream is a file of its own.

**Where it enters:** `pyrometer.traj.row_is`, `pyrometer.traj.require_rows`,
`pyrometer.traj.StreamMismatch`, `pyrometer.data.open_trajectory`; for the pair,
`pyrometer.traj.tie`, `pyrometer.traj.pair`, `pyrometer.traj.PairMismatch`, and
`pyrometer.data.open_flight`; from the program's text, `pyrometer.traj.from_simion_pair` and
`pyrometer.traj.verify_pair`.

### Importance weights
*Also:* effective sample size

Weights that let an average over one sample stand for the average over another.

For the time-weighted pool the weights are `w ∝ 1/ν_HS(|v_ion|)`, normalised to mean one, and the
effective sample size `(Σw)²/Σw²` says how many unweighted collision records they are worth. They
are exact for averages of the state at one instant and do not apply to a quantity that depends on
the sequence of collisions, such as an internal energy replayed in order.

**Where it enters:** `pyrometer.physics.time_weights`, `pyrometer.physics.effective_sample_size`.

### Excess temperature, `ΔT`
*Also:* the excess, temperature excess, `dT_K`, fraction of the excess

The part of a temperature above the bath-gas temperature.

`ΔT = T − T_gas`. Systematic errors are quoted as fractions of the excess temperature rather than
of the temperature, because the excess temperature is what the driving produces and the only part
an estimator can get wrong: a [residual](#residual-f) `f` maps a reading `T` to
`T_gas + (T − T_gas)/(1 + f)`.

**Not to be confused with** [`excess_K`](reported-quantities.md#shape-excess-excess_k), a shape
statistic, or with excess energy above a dissociation threshold.

**Where it enters:** `pyrometer.mc.apply_tier` (as `dT_K`), `pyrometer.sc.Correction.apply`,
`pyrometer.sc.BAND`.

## Conventions: driving and regimes

### Drive
*Also:* driving, drive axis, driven component, driving level, `ω`

Whatever field motion pushes the ion above the bath-gas temperature: an rf field, a travelling
wave, a guard potential, a static field, or a random force.

The drive is the imposed force on the ion's velocity. The drive axis is the velocity component it
acts on, and the driven component is the ion's velocity along it. A driving level is quoted as the
temperature it achieves rather than as a voltage, so that conditions on different devices compare.

**Not to be confused with** the rf drive voltage or frequency of an ion guide on its own.

**Where it enters:** `pyrometer.sc.CoherentDrive`, `pyrometer.sc.DriftDrive`,
`pyrometer.sc.NoiseDrive`.

### Steady state
*Also:* steady-state, stationary state, fixed-point cancellation

The internal energy distribution the ion settles into when the driving is held constant for long
enough.

The stationary ensemble of the collision-by-collision update, where the mean energy change per
collision is zero. It describes one steady condition, not a transient, and it is reached within a
few internal relaxation times. Because the steady state is pinned where the mean change vanishes,
the mapping between internal energy and temperature cancels out of it.

**Not to be confused with** the steady drift velocity of two-temperature theory, which is a
translational steady state; the two agree in their means, and only the internal one has a width.

**Where it enters:** `pyrometer.mc.simulate`, `pyrometer.mc.steady_state_report`.

### Coherent heating
*Also:* stochastic heating, deterministic drive, white-noise drive

Coherent heating is a deterministic, periodic push the ion cannot relax out of within a cycle;
stochastic heating makes each ion's kinetic energy wander at random.

Under coherent heating every ion follows nearly the same velocity cycle, so its internal energy
sees a nearly steady driving power, which is the condition under which its width is canonical.
Under stochastic heating the mean-square velocity of each ion wanders on the momentum relaxation
timescale, the internal energy tracks the wander, and `σ_u` exceeds the canonical width even when
the pooled speed distribution is exactly Maxwellian. Stochastic heating is superstatistics on the
momentum relaxation timescale.

**Not to be confused with** rf heating in the effective-temperature treatment of ion traps and
guides (Tolmachev et al., 2004,
[10.1016/j.jasms.2004.07.014](https://doi.org/10.1016/j.jasms.2004.07.014)), which gives a mean
temperature and says nothing about the width, or with coherent ion motion in Fourier-transform
instruments.

**Where it enters:** `pyrometer.sc.CoherentDrive`, `pyrometer.sc.NoiseDrive`.

### Drive placement, `ω/ν_drag`
*Also:* `ω/ν_coll`, crossover

The number that decides whether a drive heats coherently: the drive's angular frequency over the
momentum relaxation rate.

Far above 1 the ion cannot relax within a drive period and follows a deterministic cycle; at or
below 1 it relaxes within a period and the heating is stochastic. The transition collapses onto
this group across ion masses, and not onto `ω/ν_coll`, which differs from it by the mass factor.
The trap conditions of the manuscript sit near the crossover rather than far above it, so which
branch a real condition is on is established by measurement, not read off its placement.

**Where it enters:** `pyrometer.sc.model_rates`, `pyrometer.sc.Correction`, which records each
measured condition's placement.

### Coherent branch
*Also:* tail-deficient branch

Conditions whose speed distribution is tail-deficient because a deterministic drive holds the ion
near a fixed speed along one axis.

Every trap condition simulated for the manuscript sits on it. That alone does not make the internal
energy canonical: under its own time-ordered drive the [chronological
width](reported-quantities.md#chronological-width) of 2+ bradykinin, for example, is 1.44 to 2.10
on the device of the manuscript. The condition [diagnostics](reported-quantities.md#diagnostics)
report the drive-axis bimodality, `Q_het`, and the shape class of each condition rather than
placing it by its drive frequency.

**Where it enters:** `pyrometer.benchmark.coherent_time_weighted`,
`pyrometer.sc.diagnose_condition`.

### Stochastic branch
*Also:* DC arm, DC drift, drift-tube arm

Conditions where the ion relaxes within a drive period, so the heating wanders and a single
temperature can fail.

A static field is its zero-frequency limit: under a constant force the per-ion wander is generated
by the collisions themselves, and `σ_u` rises above the canonical width as the driving grows.
The DC arm is the part of this project that simulates that limit.

**Not to be confused with** the low-field drift tube as a thermal reference, which sits at the
weak-driving end of the same arm, where the width is close to canonical.

**Where it enters:** `pyrometer.sc.DriftDrive`.

### Tail-heavy branch
*Also:* mixture branch, heterogeneous branch

Conditions whose speed distribution is tail-heavy because the ion population, or one ion over
time, mixes different effective temperatures.

The branch is superstatistics, and its internal energy is wider than canonical. No stationary trap
condition simulated here reaches it (Supporting Information). A guard switched periodically between
two levels does, when the period is long compared with the internal relaxation time; at a period
much shorter than that, the same gate is coherent, so the branch is a property of the period and
not of the voltages.

**Where it enters:** `pyrometer.benchmark.mixture_time_weighted`, `pyrometer.metric.heterogeneity`.

### Matched driving
*Also:* matched heating

Comparing conditions at the same achieved temperature rather than at the same field strength.

The generators solve for the ion velocity variance that puts the driving at a target temperature,
so points on different ions, gases, or drives are compared where they heat equally.

**Not to be confused with** the matched Boltzmann null of the shape statistics, which is matched
in pool size and weighting, not in driving.

**Where it enters:** `pyrometer.sc.tune_amplitude`, `pyrometer.benchmark.coherent_time_weighted`.

### Coherent axis, `f_c`
*Also:* mixture axis, synthetic benchmark

The two synthetic ways this project makes a speed distribution non-Boltzmann in opposite
directions, used to test estimators where the answer is known.

The coherent axis moves a fraction `f_c` of the excess temperature out of the thermal spread and
into a sinusoidal oscillation along one velocity axis, at fixed mean-square velocity, which makes
the distribution tail-deficient. The mixture axis spreads the local temperature instead,
parameterised by its coefficient of variation, which makes it tail-heavy. Real conditions sit on
the coherent side.

**Where it enters:** `pyrometer.benchmark.coherent_time_weighted`,
`pyrometer.benchmark.mixture_time_weighted`.

## Conventions: estimators

### Exogenous driving
*Also:* exogenous estimator, exogenous machinery, imposed velocities, resampled width, exogenous width

Supplying recorded ion velocities to an internal-energy model whose collisions do not change the
velocity of its ion.

The reported pathway: velocities drawn independently from the time-weighted pool drive the
collision update, and the result is corrected for the recoil that imposed velocities leave out.
Because the velocities are resampled independently, an exogenous estimate sees only the width
present at one instant and misses width that builds up through the history of one ion, so the width
it gives, the resampled width, is a control. Its [residual](#residual-f) against the
self-consistent model is what tier 3 of the [correction
tiers](reported-quantities.md#correction-tier) divides out.

**Where it enters:** `pyrometer.mc.simulate`, `pyrometer.physics.recoil_correct`.

### Self-consistent driving
*Also:* self-consistent model, self-consistent MC, true width

A model in which the ion's own velocity is integrated under the drive, with the ion and the gas
recoiling from each other at every collision.

It answers the same question as exogenous driving with different exposure to error, and it yields
the temperature `T_sc` against which the [residual](#residual-f) `f` is measured. It keeps the time
correlations of each ion, so its width is that of the internal energy of its own ion under its own
drive. It does not give that width for a trapped ion, because its collision kernel cannot hold one: that width is the
[chronological width](reported-quantities.md#chronological-width), obtained by [chronological
replay](#chronological-replay) in the field of the device, or, on a programmed periodic drive, the
phase-folded [replay of one flight](#chronological-replay-of-one-flight).

**Not to be confused with** the ion-velocity update of the published internal energy model the
collisions follow (Prell, 2024,
[10.1016/j.ijms.2024.117290](https://doi.org/10.1016/j.ijms.2024.117290)), which moves the ion too
but does not reproduce the gas temperature with the field off.

**Where it enters:** `pyrometer.sc.run`, `pyrometer.sc.sc_vs_exogenous`.

### Residual, `f`
*Also:* tier-3 correction, correction fraction, `correction_f`, exogenous-driving residual

How far `T_u` reads high because the velocities supplied to the internal-energy model are never
changed by its collisions, as a fraction of the excess temperature.

`f = (T_u − T_sc)/(T_sc − T_gas)`, with `T_sc` the temperature that the [self-consistent
model](#self-consistent-driving) yields at the same condition. Where it was measured it is divided
out, `T_u_f = T_gas + (T_u − T_gas)/(1 + f)`, which is eq 10 of the manuscript and the
[residual-corrected temperature](reported-quantities.md#residual-corrected-temperature-t_u_f).
Where it was not, a pooled range of it stands beside `T_u` as the [systematic
band](reported-quantities.md#systematic-band).

**Not to be confused with** the uncertainty of `f`, which is stated separately, or with the
coherent fraction `f_c`.

**Where it enters:** `pyrometer.sc.measure_correction` measures it, `pyrometer.sc.CORRECTIONS`
stores it, and `pyrometer.mc.apply_tier` reports it as `f`.

### Mean-field update
*Also:* stochastic update, mean-field limit

Replacing each collision by its average, which gives a mean temperature only, as opposed to
sampling the collisions, which gives a distribution.

The mean-field steady state is `T_gas + m_g⟨v²⟩/(3k_B)` before the recoil correction, independent
of the pseudo-atom mass and of the distribution's shape; the translational comparison column,
[`T_cm`](reported-quantities.md#center-of-mass-temperature-t_cm), is the mean-field limit of the
internal temperature.

**Not to be confused with** stochastic heating: a stochastic update is a sampling method, and
stochastic heating is a physical regime.

**Where it enters:** `pyrometer.physics.wannier_T_from_v2` for the mean field,
`pyrometer.mc.simulate` for the sampled update.

### Chronological replay
*Also:* ordered driving, time-ordered driving, shuffled control, shuffled-ordering control

Supplying each ion of a simulated ensemble with its own velocities in the order in which they
occurred, against the independent resampling of exogenous driving.

An ensemble of independent ions, 600 in the manuscript, is moved in the potential arrays of the
workbench by the hard-sphere dynamics of SIMION, and the internal energy of each ion is updated on
its current velocity at the collision rate of the condition. The width ratio it gives is the
[chronological width](reported-quantities.md#chronological-width). The same replay with each update
taking the velocity of another ion at the same instant is the shuffled control, which keeps the
distribution at each instant and removes the history of each ion. It reads 1.00 wherever the
resampled width does. Every ion has its own trajectory, and no recording is needed.

**Not to be confused with** the [chronological replay of one
flight](#chronological-replay-of-one-flight), which drives one ensemble through one recorded
velocity history, or with self-consistent driving, which has recoil feedback and cannot hold a
trapped ion.

**Where it enters:** `pyrometer.sc.CHRONOLOGICAL_WIDTHS`, `pyrometer.sc.chronological_width`.

### Chronological replay of one flight
*Also:* ordered replay, single-flight replay

Driving one internal-energy ensemble through the velocity history of one flight in its original
order, rather than resampling it.

It keeps the time structure that independent resampling destroys. Every member of the ensemble
shares the one drive, so the ensemble follows the velocity history of that ion. Pooled over time on
a time stream, the replay reads the [chronological
width](reported-quantities.md#chronological-width); folded at a programmed period it is the
[phase-locked width](#phase-fold), which on a programmed periodic drive recovers width that an
independent resampling cannot see. The drive comes by one of two
[paths](reported-quantities.md#time-weighted-path-time_weighted_path). From the [time
stream](#time-stream-row_is) of a flight the updates fire at the collision rate of the file on the
time-sampled velocity, and the pooled width is the chronological width itself. From the collision
records, one update per record, the drive is collision-weighted, so the pooled width reads wider
than the chronological width and the mean of the replay is biased high. On collision records it
therefore reports widths and never a temperature, and no reweighting can change that because the
update carries state. On a time stream that ground is absent, but the record still reports no
temperature, leaving it to the windowed and steady-state estimators that carry a correction tier.

**Not to be confused with** the [chronological replay](#chronological-replay) of the manuscript,
which moves independent ions in the field of the device and needs no recording.

**Where it enters:** `pyrometer.timeseries.chronological_width_report`,
`pyrometer.timeseries.chronological_trace`.

### Phase fold
*Also:* programmed period, within-phase width, between-phase width

Binning a chronological replay of one flight by phase over whole cycles of a known drive period, so
the width splits into a part within each phase and a part between phases.

`σ²_folded = σ²_within + σ²_between`. The period is the one the waveform was programmed with, never
one estimated from the data. The folded width sees only width that is phase-locked to that period,
so on any other condition it is a lower bound: on a stationary plateau folded at an arbitrary
period it reads close to 1, which says that nothing is locked to that period, not that the width is
canonical, whereas the same replay pooled without the fold gives the chronological width on a time
stream.

**Where it enters:** `pyrometer.timeseries.chronological_width_report`.

### Pseudo-atom, `m_a`
*Also:* pseudo-atom mass

The effective piece of the ion that a gas collision strikes, as a mass.

In the collision model the gas particle transfers energy to a pseudo-atom of mass `m_a`, fitted as
a function of the ion's internal temperature and lab-frame speed for each bath gas and never
lighter than the gas particle. Setting `m_a = m_g` recovers a totally inelastic collision. Its
speed dependence is the largest part of the [residual](#residual-f) `f`.

**Not to be confused with** a physical atom of the ion.

**Where it enters:** `pyrometer.physics.pseudoatom_mass_n2`, `pyrometer.physics.pseudoatom_mass_he`,
`pyrometer.physics.GASES`.

### Rotation of nitrogen
*Also:* structureless nitrogen, pseudo-monatomic nitrogen, united-atom nitrogen

The energy a nitrogen molecule carries by rotating, which this project neither models nor
measures.

The simulated collisions and the internal energy model both treat N2 as a structureless sphere,
which can exchange only translational energy with the ion. A nitrogen molecule also rotates, and
it reaches the ion with its rotation at the temperature of the gas. If a collision can pass energy
from the ion into that rotation, the ion settles at a lower temperature than the model gives, so
`T_u` in nitrogen would read high. Whether it does, and by how much, was not
measured here. Fitting the pseudo-atom mass cannot stand in for it, because that mass nearly
cancels from the steady state. The term is stated beside a temperature in nitrogen and applied to
none: no [correction tier](reported-quantities.md#correction-tier) removes it, and the
[systematic band](reported-quantities.md#systematic-band) does not include it. A monatomic gas
such as helium has no such term.

**Not to be confused with** the rotation of the ion, which is taken to follow its vibration
([internal relaxation time](#internal-relaxation-time-τ_int)).

**Where it enters:** no public entry point. The gas is a point mass throughout, as in
`pyrometer.rng.gas_draw`.

### Noise floor
*Also:* single-run noise floor, canonical band

The scatter of a width ratio between repeat runs of the same condition.

Measured from repeat runs at the standard ensemble size across ions, drives, and bath gases, it sets
how close to 1 a width ratio has to be to count as canonical.

**Not to be confused with** `pyrometer.metric.noise_floor`, the measured denominator of a shape
statistic, or with the detection floor of a detector.

**Where it enters:** no code constant; the single-run value is quoted with the [width
ratio](reported-quantities.md#width-ratio-σ_uσ_b).

## Conventions: simulated conditions and time

### Guard potential
*Also:* guard, guard sweep

The static voltage on the rails that bound the ion's lateral motion in the trap geometry simulated
here, and the knob that sets how hard the ion is driven.

A guard sweep flies the same ion at a series of guard potentials, from near thermal to the hardest
condition the geometry holds.

**Not to be confused with** the guard rings of a drift tube, which shape a uniform field rather
than drive the ion.

**Where it enters:** `pyrometer.data.BK_SWEEP_GUARDS`.

### Activation sequence
*Also:* plateau, ramp, hold segment, CLOCK duration, the hold

The programmed guard schedule of one simulated flight: a low hold, a ramp up, a flat activated
plateau, a ramp down, and a low hold.

The plateau is the stretch at one steady level, and it is the only part a steady-state temperature
describes. Each data set declares the time window of its plateau. It stands in for the CLOCK
duration of an experiment, i.e., the time for which the guard potential is raised.

**Not to be confused with** the CLOCK duration itself, which in the manuscript runs from 62 µs to
600 s, far longer than any simulated plateau at its upper end. "The hold" was an earlier name for
the CLOCK duration; the hold segments of a simulated flight are its low-guard stretches, and the
"hold region" is a geometry.

**Where it enters:** `pyrometer.data.T_CLOCK_SWEEP`, `pyrometer.data.T_CLOCK_BK`,
`pyrometer.benchmark.CLOCK_SEGMENTS`.

### Segmentation
*Also:* pooling, pooled

Cutting a flight into its plateaus before estimating anything; pooling is estimating over a whole
flight, which averages physically different conditions.

A pooled sample of two plateaus at different driving levels is a mixture, so it manufactures a
tail-heavy signature that no single condition has.

**Where it enters:** `pyrometer.metric.detect_pooling`, which warns on a pooled file but can miss a
plateau that is a small fraction of the flight.

### Window
*Also:* dwell window, time window

A window is a fixed-width slice of one plateau for a time-resolved estimate; a dwell window is one
long enough for the internal energy to follow what happens inside it.

Time-resolved temperatures are computed independently in each window. The heterogeneity statistic
`Q_het` of the condition diagnostics is evaluated over a ladder of window lengths and treats those
at or above a stated minimum as dwell windows.

**Not to be confused with** an acquisition dwell time.

**Where it enters:** `pyrometer.timeseries.WINDOW_US`, `pyrometer.sc.DWELL_TAUS_US`,
`pyrometer.sc.DWELL_MIN_US`.

### Gated guard
*Also:* gate, gate period, `P`

A guard potential switched periodically between two levels by a square wave.

The gate period is the square wave's programmed period. When it is long compared with the internal
relaxation time and short compared with the plateau, the ion alternates between two steady states
and the condition is on the tail-heavy branch.

**Not to be confused with** an IM-MS ion gate, which admits a packet of ions, or with the recording
gate of an acquisition file, i.e., its stored time offset.

**Where it enters:** `pyrometer.data.BK_GATES`, `pyrometer.data.bk_gate_key`.

## Conventions: acquired files

These two terms belong to the readers of raw acquisition files, `pyrometer.runs` and
`pyrometer.uimf`.

### Clockwork run
*Also:* run, raw file, summed companion, repetition

One acquisition as the newer acquisition software writes it: a raw file with one frame per
repetition, and a summed companion holding the same repetitions added into one frame.

Each repetition is one fill, activation, and readout of the trap. The summed companion has the
shape the older acquisition files have, and it is what the spectrum is read from. The raw file is
kept for quality control, and it may be absent. Both files carry the full text of the acquisition
method and its SHA-256. A run is read only once it is finished, and only from files written by that
software: the older files are read with `pyrometer.uimf` instead.

**Not to be confused with** a frame of the older files, which is one whole acquisition.

**Where it enters:** `pyrometer.runs.open_run`, which returns a `pyrometer.runs.Run` with a
`pyrometer.runs.Provenance` record, and refuses an unfinished or unprovenanced run with
`pyrometer.runs.RunError`. It opens both files in place, immutable, and writes nothing beside them.

### Stored point
*Also:* per-point offset

A time-of-flight bin that a file stores for one scan, as opposed to the bins it leaves out as
empty.

Some analyses add a fixed count to every stored point, so a total over a window depends on how many
points the window holds. The two readers count them differently. `pyrometer.uimf` counts a zero
the stream writes explicitly as a point. `pyrometer.runs` does not, because its decoder does not
return one. So the offset is always passed by name and recorded, never assumed.

**Where it enters:** the `per_point_offset` argument of `pyrometer.uimf.bin_points` and
`pyrometer.runs.Run.binned_spectrum`.
