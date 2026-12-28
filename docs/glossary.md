# Glossary

This glossary defines what the words used by pyrometer and its development record mean in this
project. It is written for a mass spectrometrist who knows ion activation, drift physics and
two-temperature theory and has not seen this project. Several of these words mean something
narrower here than in everyday ion mobility and mass spectrometry usage, and those entries say so
with a "Not to be confused with" line.

The reported quantities (`T_u`, `T_amb_E`, `T_lsq`, `σ_T`, the canonical width `σ_u/σ_B`, `Z_K`,
`excess_K`, `dT_coll`, `Q_het`, `CV_T`, `T_rate`, the correction tiers, the systematic band and
the condition diagnostics with their one warning) are defined in a companion document,
[reported-quantities.md](reported-quantities.md), and [reporting-guide.md](reporting-guide.md) says
which of them to quote for a given condition and which caveats travel with them. Where an entry
here needs one of the quantities, it names it and links to its definition there.

## How to read an entry

Each entry has the same shape, and a reader can stop after its first line.

1. **One plain sentence**, the part to take away.
2. **The precise definition**, with at most one defining equation.
3. **Not to be confused with**, only where the word differs from its everyday IM-MS sense.
4. **Where it enters**, the `pyrometer` function, class or constant through which the idea reaches
   the code, or a statement that it has no public entry point.
5. **Source**, for physics-background entries: one published source, by author, year and DOI.

The order runs from physics background to the conventions built on it, then to the vocabulary of
the kinetics analysis, so the document can be read top to bottom or used to look a word up.

**Heading form.** Every term is one `###` heading. Its symbols, if any, are written in backticks in
the heading itself, after a comma. Other names for the same thing sit on an `*Also:*` line
immediately below the heading, separated by commas, with symbols again in backticks. Any document
added to `docs/` that defines terms uses the same form, so a tool can read what the documents
define from their headings alone. `tools/check_public.py` resolves every `pyrometer.*` name these
documents cite, so a renamed function cannot orphan an entry.

References to the development record have the form "lab record, task NN". That record is private,
and nothing here depends on reading it.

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

`s = |v_ion − v_gas|`, where `v_ion` is the ion's velocity in the lab frame (the instrument's rest
frame) at a collision and `v_gas` a velocity drawn from the thermal gas. The published effective
temperature method fits a Maxwell–Boltzmann curve to `f(s)` built from simulated trajectories.
Which ion velocities enter `f(s)`, and with what weight, is the subject of the ambient pool and
the pipe entries below.

**Where it enters:** `pyrometer.physics.lsq_baseline`, `pyrometer.physics.mean_rel_speed`.

**Source:** Allen and Bush (2016), [10.1007/s13361-016-1479-9](https://doi.org/10.1007/s13361-016-1479-9).

### Effective temperature
*Also:* two-temperature theory, Wannier temperature, Wannier, `v_d`

The temperature a field-driven ion's random motion relative to the gas corresponds to.

In two-temperature theory the ion's mean energy relative to the gas defines it, and for a drift
tube it takes the familiar form `T_eff = T_gas + m_g v_d²/(3k_B)`, with `m_g` the gas mass and
`v_d` the drift velocity. This project uses the term for the temperature of the ion's internal
energy steady state, which is what an activation or dissociation experiment responds to, and keeps
translational estimates as comparison columns.

**Not to be confused with** three distinct quantities that all carry Wannier's name here and can
differ by more than 75 K on the same trajectory: the drift-velocity form above, which reads close
to the gas temperature for a trapped ion with no net drift; the same expression evaluated with the
ion's full mean-square velocity on the recorded pool, which still carries the recording bias; and
that expression on the ambient pool, which is the translational comparison column this project
reports. In IM-MS usage "effective temperature" usually means the drift form alone, or, in rf
traps and guides, the treatment of Tolmachev et al. (2004),
[10.1016/j.jasms.2004.07.014](https://doi.org/10.1016/j.jasms.2004.07.014).

**Where it enters:** `pyrometer.physics.wannier_T_drift`, `pyrometer.physics.wannier_T_from_v2`,
`pyrometer.physics.T_mean_energy`.

**Source:** Wannier (1953), [10.1002/j.1538-7305.1953.tb01426.x](https://doi.org/10.1002/j.1538-7305.1953.tb01426.x).

### Collision rate, `ν_coll`
*Also:* collision frequency, recorded collision rate

How many gas collisions an ion undergoes per second.

For hard spheres the rate at ion speed `|v|` is `ν_HS(|v|) = n σ ⟨|v − v_gas|⟩`, the gas number
density times the collision cross section times the mean relative speed against the thermal gas.
It rises with the ion's speed, which is why a record written once per collision over-represents
fast ions.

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
gas mass and `m_i` the ion mass, and `τ_drag = 1/ν_drag`. It falls with ion mass, so at fixed
instrument settings a heavier ion is driven more coherently.

**Not to be confused with** the momentum-transfer collision frequency of transport theory, which
uses the gas and ion masses alone; here the gas particle strikes the pseudo-atom and not the whole
ion, so `m_a` takes the place of the ion mass in the reduced mass of the colliding pair, following
the collision model the internal energy is computed with.

**Where it enters:** `pyrometer.sc.model_rates`, which returns the collision rate, the mass factor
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
the canonical width of a thermal ensemble at temperature `T` follows from it.

**Not to be confused with** the `peptide90` profile shipped alongside it in the reference code,
which has no counterpart in the published tables and no documented provenance, and is not used.

**Where it enters:** `pyrometer.data.HeatCapacity`, `pyrometer.data.HeatCapacity.sigma_canonical`,
`pyrometer.batch.HC_PROFILE`.

**Source:** Paris, Green and Prell (2025), [10.1021/jasms.5c00008](https://doi.org/10.1021/jasms.5c00008).

### Canonical distribution
*Also:* canonical, Boltzmann distribution, thermal ensemble

The spread of internal energies that an ensemble at one temperature would have.

`P(E) ∝ ρ(E) exp(−E/k_BT)`, with `ρ(E)` the density of vibrational states. Its width in energy is
`σ_B = √(k_B T² c(T))`. In this project "canonical" is a statement about the ion's internal
energy distribution: an ion whose internal energy has that width is described by a single
temperature, whatever the speed distribution driving it looks like. The ratio that tests this is
the [canonical width](reported-quantities.md#canonical-width-σ_uσ_b), which on real data is the
i.i.d. width; the ion's own is the [ordered width](reported-quantities.md#ordered-width).

**Not to be confused with** a Boltzmann speed distribution. The central observation of this project
is that the two part company: the driving speed distribution is often visibly non-Boltzmann while
the internal energy it produces is canonical.

**Where it enters:** `pyrometer.data.HeatCapacity.sigma_canonical`.

**Source:** Paris, Green and Prell (2025), [10.1021/jasms.5c00008](https://doi.org/10.1021/jasms.5c00008).

### Fourth-moment ratio, `K`
*Also:* kurtosis, tail-heavy, tail-deficient, `β_s`, `β_MB`

A number that says whether a speed distribution has heavier or lighter tails than a thermal one.

`K = ⟨s⁴⟩/⟨s²⟩²`, which is exactly 5/3 for any Maxwell–Boltzmann distribution. Above 5/3 the
distribution is tail-heavy, i.e., it has more fast and slow encounters than thermal at the same
mean energy; below 5/3 it is tail-deficient. The project's shape statistics built on it compare
`K` against a Boltzmann null drawn on the same pool, [`excess_K`](reported-quantities.md#shape-excess-excess_k) and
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

**Where it enters:** `pyrometer.metric.heterogeneity`, `pyrometer.benchmark.mixture_ambient`.

**Source:** Beck and Cohen (2003), [10.1016/S0378-4371(03)00019-0](https://doi.org/10.1016/S0378-4371(03)00019-0).

### Internal relaxation time, `τ_int`
*Also:* rotational–vibrational equilibration, `Z_rot`, equilibration time

How quickly collisions bring the ion's internal energy to its steady state after the driving
changes.

`τ_int` is the time constant of an exponential fit to the collision model's own relaxation trace,
and it is microseconds at the pressures simulated here, far shorter than the activation holds.
`Z_rot`, the number of collisions per e-folding of rotational energy, is smaller still, so treating
rotation as following vibration costs nothing measurable.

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

**Where it enters:** no public entry point; the rate-matching analysis is part of the development
record (lab record, task 16).

**Source:** Marcus (1952), [10.1063/1.1700424](https://doi.org/10.1063/1.1700424).

### Eyring barrier, `ΔH‡`, `ΔS‡`
*Also:* Eyring fit, activation enthalpy, activation entropy, barrier of record

The activation enthalpy and entropy obtained by fitting measured rate constants against
temperature.

`k = (k_BT/h) exp(ΔS‡/R) exp(−ΔH‡/RT)`, fitted with `T` the reported internal temperature at each
activation condition. One fit uses one correction tier for all of its points, because mixing tiers
biases any quantity read off differences between conditions. The barrier of record is the current
fit on the adopted survival yield definition.

**Where it enters:** `pyrometer.physics.CORRECTION_TIERS` carries the one-tier rule; the fit
itself is part of the development record (lab record, task 96).

**Source:** Eyring (1935), [10.1063/1.1749604](https://doi.org/10.1063/1.1749604).

### Survival yield, `SY`
*Also:* `ln SY`, survival fraction

The fraction of precursor ions still intact after activation.

`SY = I_prec / (I_prec + Σ I_products)`. Here it is read as a function of the activation hold's
duration, and the slope of `ln SY` against duration gives a first-order depletion rate constant,
so the observable is kinetic rather than a single-point calibration. What the product sum
contains is the subject of the kinetics entries below.

**Not to be confused with** the survival yield of thermometer-ion calibrations, where one yield at
one activation setting is mapped onto an internal-energy or effective-temperature scale.

**Where it enters:** no public entry point; `pyrometer.uimf.UimfFile.window_intensity` integrates
the m/z windows, and the yield arithmetic belongs to the experiment (lab record, task 82).

**Source:** Gabelica, Karas and De Pauw (2003), [10.1021/ac034473a](https://doi.org/10.1021/ac034473a).

### Block bootstrap
*Also:* time-block bootstrap, `n_blocks`

An error bar made by resampling contiguous blocks of a trajectory, so that correlations between
nearby collisions survive the resampling.

A trajectory's rows are not independent: consecutive collisions of one ion share its velocity
history. Resampling contiguous time blocks keeps that structure, whereas resampling individual rows
treats them as independent and understates the uncertainty, by more than an order of magnitude on
this project's single-ion files. Blocks keep only correlations shorter than a block, though. A
single ion's ambient `⟨v²⟩` stays weakly correlated over hundreds of microseconds, so a block
bootstrap of one recording still understates how much independent recordings scatter.
`pyrometer.mc.between_factor` scales it to that scatter (see the error bar of `T_u` in
[reported-quantities.md](reported-quantities.md)).

**Not to be confused with** the row-resampling bootstrap of the published least-squares fit.

**Where it enters:** `pyrometer.rng.block_bootstrap`, `pyrometer.metric.noise_floor`,
`pyrometer.mc.between_factor`.

**Source:** Künsch (1989), [10.1214/aos/1176347265](https://doi.org/10.1214/aos/1176347265).

## Conventions: recording and weighting

### Recorded pool
*Also:* recording rule, recording weighting, collision-weighted pool, collision record

The ion velocities a trajectory file of collisions (`row_is` `collision`, every file of record)
actually contains: one row per collision, carrying the velocity the ion had just before that
collision.

A simulation that writes a row at each collision samples the ion at a rate proportional to its
own collision rate `ν_HS(|v_ion|)`, so fast ions are over-represented. The weighting is on the
ion side only; the gas partner is not recorded. Shape statistics are computed on this pool,
because their Boltzmann null carries the same weighting. Which side of the collision the row's
velocity is on is a property of the recording program, stated in the file's condition block as
`recording_side`. `pre`, the velocity the collision rate was evaluated on, is the pool every
reported number is defined on. A row written by SIMION's own marker recording of the stock
hard-sphere program is `post`, the velocity after the exchange, and a temperature taken on such
rows reads low by the energy the ion has on average just lost to the gas: 5 to 6 % of its excess
over the gas temperature at 1060 Da, 0.7 % at 8600 Da (lab record, task 127). A file whose
condition block has no `recording_side` is `post`. The [recording guide](simion-recording-guide.md)
says how a `pre` file is written.

**Not to be confused with** the true collision ensemble of transport theory, in which the gas
partner is flux-weighted as well.

**Where it enters:** `pyrometer.physics.record_rate`, `pyrometer.metric.MODES`.

### Pipe weighting
*Also:* the pipe, pipe bias

The published processing chain, which pairs collision-weighted ion velocities with freshly drawn
thermal gas velocities and so biases every temperature fitted from it upward.

The resulting distribution is a hybrid that describes no physical ensemble: the ion side carries
the recording weighting and the gas side does not. The bias is one-sided, grows with driving, and
depends on the shape of the ion's velocity distribution, so it cannot be treated as a fixed offset.
It reaches hundreds of Kelvin at the hardest conditions simulated here, and this project removes it
before computing anything it reports.

**Where it enters:** `pyrometer.physics.pipe_bias_factor`, `pyrometer.physics.pipe_bias_dT`.

### Ambient pool
*Also:* ambient reweighting, time-uniform pool, time-averaged pool

The ion velocities as a clock sampling uniformly in time would have seen them.

The recorded pool reweighted by `w ∝ 1/ν_HS(|v_ion|)`, which undoes the recording weighting
exactly for any average that does not depend on the ion's history. Two-temperature theory refers to
this distribution, and every temperature this project reports is driven from it.

**Not to be confused with** "ambient" meaning the laboratory or bath-gas temperature.

**Where it enters:** `pyrometer.physics.ambient_weights`, `pyrometer.physics.ambient_pool`, and
`pyrometer.physics.ambient_source`, which hands a consumer the pool and its weights on whichever
of the two [ambient paths](reported-quantities.md#ambient-path-ambient_path) the flight allows.

### Time stream, `row_is`
*Also:* timestep file, companion file, collision stream

A trajectory file whose rows are the ion's velocity sampled at equal intervals of flight time,
instead of one row per collision.

Every trajectory file states what one of its rows is in its condition block's `row_is`:
`collision`, the recorded pool, or `timestep`, one row per fixed interval `dt` of flight time. A
time stream is already an ambient pool, its plain mean being the time average that the ambient
reweighting reconstructs from the recorded pool, so it must never be reweighted. Treated as
collisions, it reads `T_amb_E` and `T_u` low by tens of kelvin or more, with nothing to show it
(lab record, task 134). A time stream is written as a companion file beside the collision file of
the same flight, never in place of it, and no file of record is one yet. The recording program
`examples/simion/pyrometer_hs1.lua` writes its text at the end of the first time step that ends at
or past each interval, with the velocity that step flew with, and the converter pairs it with
its recording ([recording guide](simion-recording-guide.md#the-time-stream)). The two files carry one
`flight_id` and each names the other as its `companion`, and a timestep file also states its
interval `dt_us` and carries each row's weight `ticks`, the number of intervals the row stands
for. The time average of a quantity is then its `ticks`-weighted plain mean. A condition block
with no `row_is` is `collision`, and one with no `companion` has none. Every reader in the package
that hands rows to an estimator reads collision rows and refuses a `timestep` file, naming the
file and the reader. The pair is opened together, from either file, with the tie checked, and
each consumer of an ambient quantity takes the time stream as its `timestep=` argument, reads it
when it is there and reweights the collision rows otherwise, naming the path it took
([ambient path](reported-quantities.md#ambient-path-ambient_path)).

**Not to be confused with** a row written into the recording itself at fixed times, which the
[recording guide](simion-recording-guide.md) forbids: the time stream is a file of its own.

**Where it enters:** `pyrometer.traj.row_is`, `pyrometer.traj.require_rows`,
`pyrometer.traj.StreamMismatch`, `pyrometer.data.open_trajectory`; for the pair,
`pyrometer.traj.tie`, `pyrometer.traj.pair`, `pyrometer.traj.PairMismatch` and
`pyrometer.data.open_flight`; from the program's text, `pyrometer.traj.from_simion_pair` and
`pyrometer.traj.verify_pair`.

### Importance weights
*Also:* effective sample size

Weights that let an average over one sample stand for the average over another.

For the ambient pool the weights are `w ∝ 1/ν_HS(|v_ion|)`, normalised to mean one, and the
effective sample size `(Σw)²/Σw²` says how many unweighted rows they are worth. They are exact for
averages of the state at one instant and do not apply to a quantity that depends on the sequence of
collisions, such as an internal energy replayed in order.

**Where it enters:** `pyrometer.physics.ambient_weights`, `pyrometer.physics.effective_sample_size`.

### The excess
*Also:* temperature excess, excess temperature, fraction of the excess

The part of a temperature above the bath-gas temperature.

`ΔT = T − T_gas`. Systematic errors are quoted as fractions of the excess rather than of the
temperature, because the excess is what the driving produces and the only part an estimator can
get wrong: a correction `f` of the excess maps a reading to `T_gas + (T − T_gas)/(1 + f)`.

**Not to be confused with** [`excess_K`](reported-quantities.md#shape-excess-excess_k), a shape statistic, or with
excess energy above a dissociation threshold.

**Where it enters:** `pyrometer.sc.Correction.apply`, `pyrometer.sc.BAND`.

## Conventions: driving and regimes

### Drive
*Also:* driving, drive axis, driven component, driving level, `ω`

Whatever field motion pushes the ion above the bath-gas temperature: an rf field, a travelling
wave, a guard potential, a static field or a random force.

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
collision is zero. It describes one held condition, not a transient, and it is reached within a few
internal relaxation times. Because the steady state is pinned where the mean change vanishes, the
mapping between internal energy and temperature cancels out of it to within a hundredth of a
Kelvin.

**Not to be confused with** the steady drift velocity of two-temperature theory, which is a
translational steady state; the two agree in their means, and only the internal one has a width.

**Where it enters:** `pyrometer.mc.simulate`, `pyrometer.mc.steady_state_report`.

### Coherent heating
*Also:* stochastic heating, deterministic drive, white-noise drive

Coherent heating is a deterministic, periodic push the ion cannot relax out of within a cycle;
stochastic heating makes each ion's kinetic energy wander at random.

Under coherent heating every ion follows nearly the same velocity cycle, so its internal energy
sees a nearly steady driving power, which is the condition under which its width is canonical. Under stochastic heating each ion's
mean-square velocity wanders on the momentum relaxation timescale, the internal energy tracks the
wander, and the internal width exceeds canonical even when the pooled speed distribution is exactly
Maxwellian. Stochastic heating is superstatistics on the momentum relaxation timescale.

**Not to be confused with** rf heating in the effective-temperature treatment of ion traps and
guides (Tolmachev et al., 2004, [10.1016/j.jasms.2004.07.014](https://doi.org/10.1016/j.jasms.2004.07.014)),
which gives a mean temperature and says nothing about the width, or with coherent ion motion in
Fourier-transform instruments.

**Where it enters:** `pyrometer.sc.CoherentDrive`, `pyrometer.sc.NoiseDrive`.

### Drive placement, `ω/ν_drag`
*Also:* `ω/ν_coll`, crossover

The number that decides whether a drive heats coherently: the drive's angular frequency over the
momentum relaxation rate.

Far above 1 the ion cannot relax within a drive period and follows a deterministic cycle; at or
below 1 it relaxes within a period and the heating is stochastic. The transition collapses onto
this group across ion masses, and not onto `ω/ν_coll`, which differs from it by the mass factor.
Real trap conditions sit near the crossover rather than far above it, so which branch a real
condition is on is established by measurement, not read off its placement.

**Where it enters:** `pyrometer.sc.model_rates`, `pyrometer.sc.Correction`, which records each measured condition's placement.

### Coherent branch
*Also:* tail-deficient branch

Conditions whose speed distribution is tail-deficient because a deterministic drive holds the ion
near a fixed speed along one axis.

Every real condition measured in this project sits on it. That alone does not make the internal
energy canonical: under its own time-ordered driving the ion's internal width is 1.4 to 2.1 times
canonical on the record's axis (the [ordered width](reported-quantities.md#ordered-width); lab
record, task 125), and the condition [diagnostics](reported-quantities.md#diagnostics) report the
drive-axis bimodality, `Q_het` and the shape class of each condition rather than placing it by its
drive frequency.

**Where it enters:** `pyrometer.benchmark.coherent_ambient`, `pyrometer.sc.diagnose_condition`.

### Stochastic branch
*Also:* DC arm, DC drift, drift-tube arm

Conditions where the ion relaxes within a drive period, so the heating wanders and a single
temperature can fail.

A static field is its zero-frequency limit: under a constant force the per-ion wander is generated
by the collisions themselves, and the internal width rises above canonical as the driving grows.
The DC arm is the part of this project that simulates that limit.

**Not to be confused with** the low-field drift tube as a thermal reference, which sits at the
weak-driving end of the same arm where the width is canonical.

**Where it enters:** `pyrometer.sc.DriftDrive`.

### Tail-heavy branch
*Also:* mixture branch, heterogeneous branch

Conditions whose speed distribution is tail-heavy because the ion population, or one ion over
time, mixes different effective temperatures.

The branch is superstatistics, and its internal energy is wider than canonical. No stationary trap
condition in this project reaches it. A guard switched periodically between two levels does, when
the period is long compared with the internal relaxation time; at a period much shorter than that,
the same gate is coherent, so the branch is a property of the period and not of the voltages.

**Where it enters:** `pyrometer.benchmark.mixture_ambient`, `pyrometer.metric.heterogeneity`.

### Matched driving
*Also:* matched heating

Comparing conditions at the same achieved temperature rather than at the same field strength.

The generators solve for the ion velocity variance that puts the driving at a target temperature,
so points on different ions, gases or drives are compared where they heat equally.

**Not to be confused with** the matched Boltzmann null of the shape statistics, which is matched
in pool size and weighting, not in driving.

**Where it enters:** `pyrometer.sc.tune_amplitude`, `pyrometer.benchmark.coherent_ambient`.

### Coherent axis, `f_c`
*Also:* mixture axis, synthetic benchmark

The two synthetic ways this project makes a speed distribution non-Boltzmann in opposite
directions, used to test estimators where the answer is known.

The coherent axis moves a fraction `f_c` of the driving excess out of the thermal spread and into
a sinusoidal oscillation along one velocity axis, at fixed mean-square velocity, which makes the
distribution tail-deficient. The mixture axis spreads the local temperature instead, parameterised
by its coefficient of variation, which makes it tail-heavy. Real conditions sit on the coherent
side.

**Where it enters:** `pyrometer.benchmark.coherent_ambient`, `pyrometer.benchmark.mixture_ambient`.

## Conventions: estimators

### Exogenous driving
*Also:* exogenous estimator, exogenous machinery, exogenous width

Replaying recorded ion velocities into an internal energy model whose ion does not move in
response.

The reported pathway: the ambient pool drives the collision update, and the result is corrected
for the recoil the replay leaves out. Because the velocities are resampled independently, an
exogenous estimate sees only the width present at one instant and misses width that builds up
through one ion's history. Its residual against the self-consistent model is what the
[correction tiers](reported-quantities.md#correction-tier) price.

**Where it enters:** `pyrometer.mc.simulate`, `pyrometer.physics.recoil_correct`.

### Self-consistent driving
*Also:* self-consistent model, self-consistent MC, true width

A model in which the ion's own velocity is integrated under the drive, with the ion and the gas
recoiling from each other at every collision.

It answers the same question as exogenous driving with different exposure to error, and it keeps
each ion's time correlations, so the width it gives is the width the ion has. The true width of a
condition is the width measured this way, or, on a programmed periodic drive, by the phase-folded
ordered replay, or, on a trapped ion, by [ordered driving](#ordered-driving) in the workbench's own
field, since the self-consistent stepper's collision kernel cannot hold a trapped ion (lab record,
task 125).

**Not to be confused with** the ion-velocity update of the published internal energy model the
collisions follow (Prell, 2024, [10.1016/j.ijms.2024.117290](https://doi.org/10.1016/j.ijms.2024.117290)),
which moves the ion too but does not reproduce the gas temperature with the field off.

**Where it enters:** `pyrometer.sc.run`, `pyrometer.sc.sc_vs_exogenous`.

### Mean-field update
*Also:* stochastic update, mean-field limit

Replacing each collision by its average, which gives a mean temperature only, as opposed to
sampling the collisions, which gives a distribution.

The mean-field steady state is `T_gas + m_g⟨v²⟩/(3k_B)` before the recoil correction, independent
of the pseudo-atom mass and of the distribution's shape; the translational comparison column,
[`T_amb_E`](reported-quantities.md#ambient-mean-energy-temperature-t_amb_e), is the internal temperature's mean-field
limit.

**Not to be confused with** stochastic heating: a stochastic update is a sampling method, and
stochastic heating is a physical regime.

**Where it enters:** `pyrometer.physics.wannier_T_from_v2` for the mean field, `pyrometer.mc.simulate`
for the sampled update.

### Ordered replay
*Also:* chronological replay

Driving one internal energy ensemble through one flight's velocity history in its original order,
rather than resampling it.

It keeps the time structure an exogenous resampling destroys. Every member of the ensemble shares
the one drive, so the ensemble follows the ion's own velocity history, and pooled over time the
replay is the ion's [ordered width](reported-quantities.md#ordered-width); folded at a programmed
period it is the [phase-locked width](#phase-fold), which on a programmed periodic drive recovers
width that an independent resampling cannot see. The drive comes by one of two
[paths](reported-quantities.md#ambient-path-ambient_path). From a flight's
[time stream](#time-stream-row_is) the updates fire at the file's own collision rate on the
time-sampled velocity, and the pooled width is the ordered width itself. From the collision
record, one update per recorded collision, the drive is collision-weighted, so the pooled width
reads wider than the ordered width and the replay's mean is biased high. On a collision record it
therefore reports widths and never a temperature, and no reweighting can change that because the
update carries state; on a time stream that ground is absent, but the record still reports no
temperature, leaving it to the windowed and steady-state estimators that carry a correction tier.

**Not to be confused with** ordered driving, which moves independent ions in the trap's field and
needs no recording.

**Where it enters:** `pyrometer.timeseries.ordered_width_report`, `pyrometer.timeseries.ordered_trace`.

### Ordered driving
*Also:* ordered width, chronological width, i.i.d. width, resampled width, shuffled-ordering control

Generating each ion's own velocity history in the trap's actual field and feeding its internal
energy with that history in time order, against the i.i.d. driving of an independent resample.

An ensemble of independent ions moved in the workbench's potential arrays by SIMION's hard-sphere
dynamics, with the exogenous internal-energy update fired on each ion's current velocity at the
condition's own collision rate. The width it gives is the [ordered width](reported-quantities.md#ordered-width);
the same machinery with each update reading another ion's velocity at the same instant is the
shuffled-ordering control, the i.i.d. limit, which reads 1.00 wherever the exogenous estimator
does. Unlike the ordered replay it needs no recording, and every ion has its own trajectory
rather than one shared drive; read off a flight's time stream, the ordered replay gives the same
width.

**Not to be confused with** the ordered replay, which drives one ensemble through one recorded
flight's velocity history, or with self-consistent driving, which has recoil feedback and cannot hold a trapped
ion.

**Where it enters:** `pyrometer.sc.ORDERED_WIDTHS`, `pyrometer.sc.ordered_width`.

### Phase fold
*Also:* programmed period, within-phase width, between-phase width

Binning an ordered replay by phase over whole cycles of a known drive period, so the width splits
into a part within each phase and a part between phases.

`σ²_folded = σ²_within + σ²_between`. The period is the one the waveform was programmed with,
never one estimated from the data. The folded width sees only width that is phase-locked to that
period, so on any other condition it is a lower bound: on a stationary plateau folded at an
arbitrary period it reads close to 1, which says that nothing is locked to that period, not that
the width is canonical, while the same replay pooled without the fold gives the ordered width.

**Where it enters:** `pyrometer.timeseries.ordered_width_report`.

### Pseudo-atom, `m_a`
*Also:* pseudo-atom mass

The effective piece of the ion that a gas collision strikes, as a mass.

In the collision model the gas particle transfers energy to a pseudo-atom of mass `m_a`, fitted as
a function of the ion's internal temperature and lab-frame speed for each bath gas and never
lighter than the gas particle. Setting `m_a = m_g` recovers a totally inelastic collision. Its
speed dependence is the largest part of what the exogenous residual carries.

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

The scatter of an internal width between repeat runs of the same condition.

Measured from repeat runs at the standard ensemble size across ions, drives and bath gases, it sets
how close to canonical a width has to be to count as canonical.

**Not to be confused with** `pyrometer.metric.noise_floor`, the measured denominator of a shape
statistic, or with a detector's detection floor, which appears in the kinetics entries below.

**Where it enters:** no code constant; the band is quoted with the
[canonical width](reported-quantities.md#canonical-width-σ_uσ_b).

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
*Also:* plateau, ramp, hold segment

The programmed guard schedule of one simulated flight: a low hold, a ramp up, a flat activated
plateau, a ramp down, and a low hold.

The plateau is the stretch at one steady level, and it is the only part a steady-state temperature
describes. Each data set declares its plateau's time window.

**Not to be confused with** the experimental activation hold, which is milliseconds to seconds;
the simulated plateau stands in for it.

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
relaxation time and short compared with the hold, the ion alternates between two steady states and
the condition is on the tail-heavy branch.

**Not to be confused with** an IM-MS ion gate, which admits a packet of ions, or with the
acquisition gate below.

**Where it enters:** `pyrometer.data.BK_GATES`, `pyrometer.data.bk_gate_key`.

## Kinetics vocabulary

These terms belong to the kinetics analysis, which applies the reported temperatures to measured
survival yields of a doubly protonated peptide size calibrant activated in a trap for a controlled
time. Its arithmetic is part of the development record; only the raw-file reader is public.

### The hold
*Also:* the holds, hold duration, activation hold

The interval during which trapped ions sit at the raised activation guard potential before
analysis.

The guard sets how hot the ions are and the hold sets for how long; the holds are the set of
durations measured at one guard. The raised interval is added to the ions' residence rather than
carved out of a fixed total.

**Not to be confused with** the low-guard hold segments of a simulated activation sequence.

**Where it enters:** no public entry point (lab record, task 71).

**Source:** Wageman et al. (2026), [10.1021/jasms.6c00218](https://doi.org/10.1021/jasms.6c00218).

### Total depletion
*Also:* depletion rate, `k`, `k(V)`

One rate constant for the loss of the precursor through all dissociation channels together.

`k = −d ln SY / dt`, taken from the slope of the survival yield against hold duration at one guard
potential. It is not a set of per-channel rates.

**Not to be confused with** a survival yield read at one activation time against voltage, which is
how the published multiple-collision barrier measurements used here were made (Shepherd et al.,
2025, [10.1021/jacs.5c07327](https://doi.org/10.1021/jacs.5c07327)).

**Where it enters:** no public entry point (lab record, task 31).

### Precursor rate, `k_P`
*Also:* survival yield rate, `k_SY`, the two rates

Two depletion rates the record keeps at every guard potential, read on the same rows.

The precursor rate is `k_P = −d ln(P/M)/dt`, the precursor against a delivery monitor that measures
the ion current the source delivers, read with no product term. The survival yield rate `k_SY` is
minus the slope of `ln SY_dissoc` over the whole hold ladder, the rate every published survival
yield study reports a counterpart of. They differ by the loss term.

**Where it enters:** no public entry point (lab record, task 146).

### Free intercept
*Also:* intercept

The fit's value at zero hold duration is left free rather than modelled.

In `ln SY = c − k t`, the intercept `c` is fitted and not interpreted, so any constant
multiplicative error in the survival yield drops out of the rate constant.

**Where it enters:** no public entry point (lab record, task 31).

### Recorded definition
*Also:* whole-grid column, recorded column, continuity column

The survival yield inherited from the instrument's own analysis: the precursor over the total of
every bin recorded on the m/z grid.

Because its denominator is a sum over every bin, no reweighting of channels can change it, so it
cannot carry any counting convention and cannot be compared like for like with a published set. It
is kept as a continuity column.

**Where it enters:** no public entry point (lab record, task 83).

### Adopted definition, `ln SY_dissoc`
*Also:* `SY_dissoc`, the reported column

The survival yield this project reports: the precursor over the precursor plus every hold-formed
dissociation product, at either charge, with no m/z weighting.

`SY_dissoc = I_prec / (I_prec + Σ_c I_c)`, summed over the product channels of the channel
inventory of record at a detector exponent of 1, with the precursor read after the guard is
switched off and net of the run's lower sideband, under the conventions set of record. Identified
populations that are not hold-formed products, such as ions formed after the mobility separation,
the precursor's own scattered signal, products formed in flight and the unclaimed intensity, are
measured as excluded classes and left out of the sum. The low-m/z loss is carried beside the
number as the loss term, never inside it. The definition was adopted on 2026-09-04 on an earlier
inventory, with the sum at the lower end of the denominator bracket; on the record there is no
bracket.

**Where it enters:** no public entry point (lab record, tasks 85, 96 and 146).

### Channel inventory
*Also:* inventory version, `tandem-hold-v1`, `corrected-v1`, `core`, `extended`, channel

The versioned list of m/z windows that count as named products.

Each channel is a named window, the windows are mutually disjoint, and each is labelled
dissociative or not. A version is dated and never edited: a change is a new version, and every
number states the version it was computed on. `tandem-hold-v1`, dated 2026-10-29, is the version of
record: 18 channels, seven doubly charged losses that arrive with the precursor and eleven singly
charged products. `corrected-v1`, `core` and `extended` are versions of the earlier acquisitions,
and `corrected-v1` is the one the adopted definition was first measured on.

**Where it enters:** no public entry point (lab record, tasks 96 and 146); on the older files
`pyrometer.uimf.UimfFile.window_intensity` integrates each window.

### Conventions set, `tandem-conventions-v1`
*Also:* conventions set, the six conventions

The dated rules that fix how an intensity is read before it enters a survival yield.

`tandem-conventions-v1`, adopted 2026-10-29, is the set of record. It fixes the ion unit, the
sideband subtraction, which repetitions and frames are kept, the gate of record, the pair classes
and the rest curve, and the time axis. Like an inventory version it is dated, and none of its rules
moves a rate by more than a fraction of the rate's own error.

**Where it enters:** no public entry point (lab record, task 146).

### Unassigned share
*Also:* unassigned, residual, unclaimed intensity

The recorded intensity that no channel of the inventory claims.

On the record it is the unclaimed intensity, one of the excluded classes: measured on every run,
largely a contaminant series present on the controls too, and never in the denominator. On the
earlier acquisitions it was `1 − (claimed intensity)/(grid total)`, which grew with guard
potential and was partly resolvable peaks, such as secondary products, and partly a continuum, and
it set the upper end of the denominator bracket. It is not a noise floor.

**Where it enters:** no public entry point (lab record, tasks 83, 94 and 146).

### Denominator bracket
*Also:* `assigned`, `assigned_plus_unassigned`, assigned end

The two ends of the survival yield's denominator on the earlier acquisitions, quoted as a pair.

The `assigned` end summed the claimed dissociation products only; the `assigned_plus_unassigned`
end added the unassigned share back. The adopted value sat at the `assigned` end, and the bracket
was quoted beside the interval rather than inside it, because its upper end reproduced the
recorded definition's barrier. The definition of record has no bracket: what the upper end added is
now an excluded class, measured on every run and never in the denominator. The bracket is the
adoption's form, dated 2026-09-04.

**Where it enters:** no public entry point (lab record, tasks 84 and 146).

### Floor rule
*Also:* saturation gate, saturation rule, detection floor

The per-condition rule that decided which hold durations entered the rate fit on the earlier
acquisitions, dropping those where the precursor had run down to the detector's floor.

It had two tests: a progressive-flattening test on successive interval slopes, and a depth test on
the precursor's own intensity against its detection floor, three times the median unassigned
occupancy integrated over the precursor's window, file by file. Because it tested the precursor and
not a ratio, it selected the same durations for every survival yield column. On the record it is
replaced by the gate of record.

**Not to be confused with** the noise floor of an internal width.

**Where it enters:** no public entry point (lab record, task 96).

### Gate of record
*Also:* row gate, ion unit

The rule that decides which rows enter a rate on the record: a row enters when its net precursor is
positive and at least nine ions, with its isotope envelope reported.

Intensities are counted in ions at the ion unit, the number of detector counts one ion produces at
the detector state of the campaign, so the gate and a row's Poisson variance are statements about
ions. Like the floor rule before it, the gate tests the precursor and not a ratio, so the retained
rows are the acquisition's and not the column's.

**Not to be confused with** the acquisition gate.

**Where it enters:** no public entry point (lab record, task 146).

### Retained-duration set
*Also:* retained set

The hold durations the floor rule keeps for the rate fit at each guard potential.

Under the floor rule it was one set for every column, because it was decided by the acquisition and
not by the column; on the record the gate of record does the same row by row.

**Where it enters:** no public entry point (lab record, task 96).

### Acquisition gate
*Also:* acquisition window

The fixed m/z below which the acquisition records nothing, so a channel below it reads zero by
construction.

It is set by the time offset the acquisition stores, and the lightest product ions of the
calibrant lie wholly below it.

**Not to be confused with** a gated guard or the floor rule.

**Where it enters:** `pyrometer.uimf.UimfFile.global_params`, which carries the time offset, and
`pyrometer.uimf.MzCalibrator`, which maps it to m/z; for a clockwork run, `pyrometer.runs.Provenance`
carries it. Neither reader shifts the m/z axis by it.

### Clockwork run
*Also:* run, raw file, summed companion, repetition

One acquisition as the newer acquisition software writes it: a raw file with one frame per
repetition, and a summed companion holding the same repetitions added into one frame.

Each repetition is one fill, activation and readout of the trap. The summed companion has the shape
the older acquisition files have, and it is what the spectrum is read from. The raw file is kept
for quality control, and it may be absent. Both files carry the acquisition method's full text and
its SHA-256. A run is read only once it is finished, and only from files written by that software:
the older files are read with `pyrometer.uimf` instead.

**Not to be confused with** a frame of the older files, which is one whole acquisition.

**Where it enters:** `pyrometer.runs.open_run`, which returns a `pyrometer.runs.Run` with a
`pyrometer.runs.Provenance` record, and refuses an unfinished or unprovenanced run with
`pyrometer.runs.RunError` (lab record, task 112). It opens both files in place, immutable, and
writes nothing beside them (lab record, task 117).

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

### Upstream low-m/z deficit
*Also:* census, turnover, pair census

Light product ions missing from the spectrum for a reason other than the acquisition gate.

On the record it is measured at the hold position. Of the backbone cleavages the inventory counts
through a detected heavy partner, 99.6 % of the light partners are unseen, and the turnover, how
each detected channel falls with hold duration, is ordered in m/z at 27 of 27 guard potentials,
lighter channels falling more. Together they place the loss in the hold, as light products leaving
the trap. It is carried beside every survival yield rate as the loss term, and no column is
corrected for it. On the earlier acquisitions the census was the fraction of files in which each
channel was detected, with no step at the acquisition gate, and the deficit was priced by the
retention entries below.

**Where it enters:** no public entry point (lab record, tasks 85, 91 and 146).

### Loss term, `L_lowmz`
*Also:* low-m/z loss term

How far the survival yield rate falls below the precursor rate, carried as a named term of the
adopted definition.

`L_lowmz = ln(k_P / k_SY)`, measured at each guard potential from the two rates and nothing else:
a mass balance against the precursor rate. It is one-signed, sized per guard potential and
re-measured on every acquisition, and it is stated beside every survival yield rate and never
inside the reported column.

**Where it enters:** no public entry point (lab record, task 146).

### Missing fraction, `δ`
*Also:* the missing half

The fraction of the precursor's depletion that the detected products do not account for.

`δ = 1 − k_SY / k_P`, measured at each guard potential from the two rates. It carries the same
information as the loss term on a linear scale.

**Where it enters:** no public entry point (lab record, task 146).

### Readings (i) and (ii)
*Also:* reading (i), reading (ii)

The two accounts of the missing fraction that the files admit, which decide which rate is the
dissociation rate.

Under reading (i) the products are lost at birth and the precursor rate is the dissociation rate;
under reading (ii) activated precursor is ejected from the hold without dissociating and the
survival yield rate is. The record assigns neither and carries both rates on every row.

**Not to be confused with** reading one and reading two of the literature comparison, under the
rate gap, or with the fill readings.

**Where it enters:** no public entry point (lab record, task 146).

### Duty-cycle term
*Also:* orthogonal-acceleration duty cycle

The fraction of the ion beam an orthogonal-acceleration time-of-flight analyzer samples, which
rises with m/z.

For a beam of fixed energy the sampled fraction scales as `(m/z)^(1/2)`, with no free parameter
between channels.

**Not to be confused with** the duty cycle of a gated guard's square wave.

**Where it enters:** `pyrometer.uimf.UimfFile.average_tof_length_ns` gives the pusher period;
the term itself has no public entry point (lab record, task 85).

### Channel-plate term
*Also:* detector velocity response

The fall of the detector's response per ion as ions arrive more slowly, i.e., at higher m/z.

Response scales as `vⁿ` with ion velocity, and `v ∝ (m/z)^(−1/2)` at fixed energy, so response
scales as `(m/z)^(−n/2)`.

**Where it enters:** no public entry point (lab record, task 85).

### Detector exponent, `n`
*Also:* velocity exponent

The power in the channel-plate term, which decides whether the two efficiency terms cancel.

Together the duty-cycle and channel-plate terms give a signal per ion scaling as `(m/z)^((1−n)/2)`,
which is flat at `n = 1`. It has been measured on this instrument by single-ion pulse-area
histograms, and it depends on the detector gain, so a value belongs to one detector voltage. It
enters no reported number.

**Where it enters:** no public entry point (lab record, tasks 92 and 93).

### Efficiency family
*Also:* efficiency correction, efficiency band

The set of survival yield columns obtained by weighting each channel by `(m/z)^((1−n)/2)` over a
range of detector exponents.

The reported column sits at `n = 1`, i.e., unweighted, and the family is quoted beside it as a
signed systematic rather than folded in.

**Where it enters:** no public entry point (lab record, task 85).

### Borrowed exponent
*Also:* published exponent

The one published detector-exponent value, measured on a different instrument.

As published it is an exponent in a response written as `γ ∝ m vⁿ`; in this project's convention
that is a velocity exponent near 1 plus a separate charge term, and it enters no reported number
(Mehnert et al., 2025, [10.1016/j.ijms.2025.117498](https://doi.org/10.1016/j.ijms.2025.117498)).

**Where it enters:** no public entry point (lab record, task 92).

### Charge-state term
*Also:* charge term, `z^β`, `β`

A detection efficiency that depends on charge rather than on m/z, and so survives the cancellation
at `n = 1`.

If response scales as `z^β` at matched m/z, singly charged products are under-counted against a
doubly charged precursor, shifting `ln SY` by an amount that grows with the singly charged product
share. The exponent `β` has been measured on this instrument and, like `n`, depends on the
detector gain. The term is quoted beside the number as a signed systematic.

**Where it enters:** no public entry point (lab record, tasks 92 and 93).

### Signed systematic
*Also:* one-sided systematic, correction, systematics beside the number

A correction is applied inside a reported number; a signed systematic is stated beside it with its
sign and size and left out of it.

On the record the terms beside the kinetic numbers are the loss term, the fill structure, the
packet-size term, the depth of the survival yield read, the excluded classes, the six conventions
and the detection response. None is part of the correction tiers, which price only the
internal-temperature estimator. On the earlier acquisitions the list was the denominator bracket,
the efficiency family, the charge-state term, the retention term and the class-level residual.

**Where it enters:** `pyrometer.physics.CORRECTION_TIERS` defines what the tiers do cover.

### Companion columns
*Also:* pair-averaged column, y-only column, fragment-counting scheme

The same channels counted in the ways the published studies count them, computed beside the
reported column.

The pair-averaged column averages a complementary b/y pair formed in one dissociation event, as in
Shepherd et al. (2025), [10.1021/jacs.5c07327](https://doi.org/10.1021/jacs.5c07327); the y-only
column counts the y series, as in Mehnert et al. (2025),
[10.1016/j.ijms.2025.117498](https://doi.org/10.1016/j.ijms.2025.117498).

**Where it enters:** no public entry point (lab record, task 83).

### Each set's own convention
*Also:* like-for-like comparison

Comparing a published barrier against the column counted the way that study counted.

The pair-averaged column goes with the multiple-collision set, all products with the blackbody
dissociation set (Schnier et al., 1996, [10.1021/ja9609157](https://doi.org/10.1021/ja9609157)),
and the y-only column with the dipolar-DC set. The term has meaning only inside the comparison with
the literature.

**Where it enters:** no public entry point (lab record, tasks 84 and 96).

### Joint region
*Also:* joint uncertainty region

The region a published pair of activation enthalpy and entropy actually covers once their
correlation is kept.

Fitted `ΔH‡` and `ΔS‡` are strongly positively correlated, so the joint region is a narrow ellipse
along the correlation. Pairing the low enthalpy with the high entropy, as an outer bound, is right
only for perfect anti-correlation.

**Where it enters:** no public entry point (lab record, task 72).

### Rate gap
*Also:* the gap, reading two

How far the measured rates fall below the rates a published barrier predicts at this project's
temperatures.

`k_meas / k_pred(T)`, the geometric mean over the guard potentials measured. Reading two is this
ratio; reading one is the distance between the measured and published barriers in units of their
joint uncertainty.

**Where it enters:** no public entry point (lab record, task 96).

### Loss hazard, `λ`
*Also:* product loss hazard

The rate at which a trapped product ion strikes an electrode and is lost during the hold.

Estimated per fragment m/z, charge and guard potential from simulated flights, as loss events over
exposure time with an exact Poisson interval; a condition with no loss gives an upper bound.

**Not to be confused with** the collision hazard of the self-consistent model, or with the Langevin
fraction argument of `pyrometer.physics.record_rate`.

**Where it enters:** no public entry point (lab record, task 91).

### Retention fraction, `R(t)`
*Also:* retention, retention term

The fraction of one product formed during a hold that is still trapped at the hold's end.

`R = (k/(λ − k)) (e^(−kt) − e^(−λt)) / (1 − e^(−kt))`, for formation at rate `k` and loss at
hazard `λ`. It contains no branching ratio or detection efficiency.

**Where it enters:** no public entry point (lab record, task 91).

### Complementary-pair anchor
*Also:* anchor, anchored pair

The detected heavy partner of a b/y pair, used to count formations of its unseen light partner.

A doubly charged precursor that splits into two singly charged fragments makes both members of the
pair in one event, so the heavy member's intensity counts how often the light one was made.
Anchored pairs are those whose light member lies above the acquisition gate and whose heavy member
is detected.

**Not to be confused with** the threshold energy a rate-matching statistic is read at.

**Where it enters:** no public entry point (lab record, task 91).

### Retention rules
*Also:* the two rules

The two ways the simulated hazard model applied the retention correction on the earlier
acquisitions: to every file, or only where the retention fraction is at least 0.05.

They shifted the barrier in opposite directions, so both were reported or neither. On the record
no channel is divided by a retention: the loss is measured as a mass balance at the hold position
and carried as the loss term. The rules are the hazard model's, dated to the acquisitions at the
travelling-wave tee that it was flown for.

**Where it enters:** no public entry point (lab record, tasks 91 and 146).

### Floor-matched reading
*Also:* the two readings, full-pipeline reading

A historical pair: the full pipeline against the same pipeline with an earlier retained-duration
set held fixed.

The pair was needed only while the floor rule cut on survival yield depth. Under its re-expression on
the precursor's own intensity the two coincide.

**Not to be confused with** reading one and reading two of the literature comparison, under the
rate gap.

**Where it enters:** no public entry point (lab record, task 96).
