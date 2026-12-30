# pyrometer

![pyrometer: How hot is an ion? Illustration of a glowing ion, drawn as a cluster of spheres, among gas particles.](docs/pyrometer-banner.png)

pyrometer estimates the steady-state effective temperature of activated ions during ion
mobility and mass spectrometry experiments, starting from the collision records of a SIMION
trajectory, i.e., the velocity of the ion before each collision with the gas. The relative-speed
method, a least-squares fit of a Maxwell-Boltzmann distribution to the relative speeds of the ion
and the gas, loses meaning once that distribution is non-Boltzmann. pyrometer instead drives a
collision-by-collision internal-energy model with the simulated velocities and reports the
temperature of the steady state of the internal energy of the ion, i.e., the temperature at which
heating and cooling by collisions balance. It is written for mass spectrometrists who simulate ion
motion in SIMION and need a temperature for the ions they simulate. The name is from pyrometry,
i.e., inferring the temperature of something you cannot put a thermometer into.

## Quick start

To go from a clone to a temperature, use the worked example in this repository: the flight of one 2+
bradykinin ion in a trap filled with nitrogen, recorded in SIMION for 436 µs. SIMION is not needed. Install
[git](https://git-scm.com/) and [uv](https://docs.astral.sh/uv/getting-started/installation/), and
then run these commands one at a time.

```
git clone https://github.com/bushgroup/pyrometer
cd pyrometer
uv run tools/bootstrap.py
uv run tools/flight_queue.py examples/data/bradykinin-2plus-35Vguard.txt.gz --out examples/out/quickstart.csv --m-da 1060 --natoms 150 --clock-us 0 436
```

The first `uv run` installs Python and the packages that pyrometer needs into the folder.
`tools/bootstrap.py` downloads IonSPA, which has [its own license](#reference-code). The last
command takes about one minute and prints:

```
1 file(s) -> examples/out/quickstart.csv   m 1060 Da, 150 atoms, CLOCK [0, 436) us, 1 ion(s), drive axis y, N2
[1/1] ok    bradykinin-2plus-35Vguard.txt.gz  59 s  T_u 717.3 +/- 14.3 K (95 %; tier 2, sys -6.2 to -12.6 K)  shape class coherent  106449 events
------------------------------------------------------------------------
1 ok, 0 error, 0 skipped of 1; commit e7bd025
```

Your time and commit will differ. The internal temperature of this ion is **`T_u` = 717 ± 14 K**.
The parts of that line are:

- **`T_u 717.3 +/- 14.3 K (95 %)`** is the steady-state internal temperature and the half-width of
  its 95 % interval. The interval is from the length of this one recording and from the Monte Carlo,
  and independent recordings of the same condition scatter more.
- **`tier 2, sys -6.2 to -12.6 K`** is a known bias that is stated and not removed. At
  [correction tier 2](#what-it-reports), `T_u` reads high, here by about 6 to 13 K.
- **`shape class coherent`** describes the distribution of relative speeds, which here is narrower
  than a Maxwell-Boltzmann distribution.
- **`106449 events`** is the number of collision records.

The CSV holds the same numbers and more, e.g., `T_cm_K`, the temperature of two-temperature theory,
721.7 K here. [`docs/batch-columns.md`](docs/batch-columns.md) describes every column.

**The bias of tier 2 can be removed where it was measured.** The residual `f` of a condition is the
fraction of `T_u − T_gas` by which `T_u` reads high against a self-consistent model, i.e., a
simulation in which each collision also changes the velocity of the ion. For this condition it was
measured on a flight ten times as long, and it ships beside the flight. To measure it yourself on
the flight above, which takes two commands and about a quarter of an hour, see the [worked
measurement](docs/tier3-guide.md#a-worked-measurement): it gives 0.0326, against the shipped 0.0335.
This command divides the shipped `f` out of the `T_u` above:

```
uv run python -c "from pyrometer import mc, sc; f = sc.load_correction('examples/data/bradykinin-2plus-35Vguard.correction.json'); r = mc.apply_tier(717.3, case=f, tier=3, T_u_ci95=14.3); print('T_u_f = {:.1f} +/- {:.1f} K (95 %), f = {:.4f}'.format(r['T_u_f'], r['T_u_f_ci95'], r['f']))"
```

```
T_u_f = 703.7 +/- 13.8 K (95 %), f = 0.0335
```

`T_u_f` is the residual-corrected temperature, tier 3. The 13.6 K that it removes is slightly more
than the band of tier 2. A flight of your own has no measured `f`, so report its `T_u` at tier 2.

**For a flight of your own**, the device can be any in which SIMION simulates single collisions of the
ion with a gas, because pyrometer reads the velocities of the ion and not the fields. Record it as the
[SIMION recording guide](docs/simion-recording-guide.md) says, because an ordinary SIMION recording
holds the velocity after each collision, and a temperature from it reads too low. Then change four things in the last
command of the first block: the file, `--m-da` (the mass of the ion, in Da), `--natoms` (its number
of atoms), and `--clock-us` (the start and end, in µs of flight, of a window that holds one
condition). The name of the flag is from CLOCK, the experiment of the examples, and it
takes the time window of any experiment. The gas must be nitrogen at 298 K.

To check an installation, run `uv run tools/check_public.py`. It takes several minutes and ends
with `all checks passed`.

## What it reports

The reported set is declared in code as `pyrometer.physics.REPORTED`. Each quantity is defined in
[`docs/reported-quantities.md`](docs/reported-quantities.md).

- **`T_u`**, the steady-state internal temperature, is the primary quantity. The internal-energy
  model is driven with velocities from the time-weighted pool, i.e., the collision records with each
  weighted by the mean time between collisions at its speed. An ion collides often while it is fast,
  so a temperature from the recorded pool without this weight reads too high, and by more the more
  strongly the ion is driven.
  `pyrometer.physics.time_weights` removes this bias exactly.
- **`T_u_f`**, the residual-corrected temperature, is
  `T_gas + (T_u − T_gas)/(1 + f)`. It is reported beside `T_u` where the residual `f` of the
  condition was measured, and only there.
- **`T_cm`**, the center-of-mass temperature, is the temperature of the mean relative kinetic energy
  of collisions. It is the number to compare with two-temperature theory.
- **`T_rs`**, the temperature of the relative-speed method, is for comparison with published values.
  It is fitted to the recorded pool, as those are, and is printed with its bias, `T_rs − T_cm`.
  It is never the answer.
- **`Z_K`** and **`dT_coll`** are signed diagnostics of a non-Boltzmann shape, and `Q_het` and
  `Q_shape` divide it by mechanism (`pyrometer.metric`).
- **`T_u(t)` and `u(t)`** are the internal temperature and energy as functions of time, from
  `pyrometer.timeseries.window_report`, which stops at tier 2.
- **`sig_ratio_folded`** is the width of the internal-energy distribution that is locked to a
  programmed modulation of the drive, from `pyrometer.timeseries.chronological_width_report`, which
  replays the collision records in chronological order. It is the width to report for a drive
  that is switched periodically and a lower bound for any other condition.

Every temperature also states its **correction tier**, i.e., which known biases were removed from
it (`pyrometer.physics.CORRECTION_TIERS`).

| Tier | Temperature | What it removes |
| --- | --- | --- |
| 0 | `T_rs` | Nothing. No other temperature is reported at this tier. |
| 1 | `T_cm` | The collision-rate weighting of the recorded pool |
| 2 | `T_u` | The replacement of each collision by its mean |
| 3 | `T_u_f` | The residual `f`, measured at that one condition against a self-consistent model in which each collision changes the velocity of the ion (`pyrometer.sc`) |

One table or fit uses one tier for all of its points, because a mixture of tiers biases any quantity
that is read from the differences between conditions.

## What it does not model

- **The rotation of nitrogen is neither modelled nor measured.** The simulated collisions and the
  internal-energy model both treat N2 as a structureless sphere, whereas a nitrogen molecule
  rotates. If its rotation takes up energy from the ion, `T_u` in nitrogen reads high, by an
  amount this project has not measured. No correction tier removes the term, and the
  systematic band does not include it. See
  [the glossary](docs/glossary.md#rotation-of-nitrogen).
- **The width reported with `T_u` is a control, not the width of the internal-energy distribution
  of the ion.** It is the resampled width, i.e., the width of that distribution when the model is
  driven with velocities that are resampled independently. The chronological width, i.e., its width
  when the model is driven with the velocities of the ion in the order in which they occurred, is
  larger (`pyrometer.sc.CHRONOLOGICAL_WIDTHS`).
- **One window must hold one condition.** An activation sequence taken whole gives a temperature
  that belongs to none of its parts.

The [reporting guide](docs/reporting-guide.md#standing-caveats) states the limits that travel
with a reported number.

## Running a series of files

`tools/flight_queue.py` also takes a folder, and it writes one row per file:

```
uv run tools/flight_queue.py path/to/exports --glob "*.txt.gz" --out series.csv --m-da 1060 --natoms 150 --clock-us 6300 9500
```

Inputs are SIMION recording exports (`.txt` or `.txt.gz`) or converted `.parquet` files, and
nothing is written beside them.

- **One set of flags covers every file of a command.** Replace the numbers above by those of your ion and
  flight. A series in which the mass, the number of
  atoms, or the window varies is run as separate commands, which may write to the same CSV. The
  window has no default because it is set by the time program of the flight. `--n-ions` is the
  number of ions per file (default 1). `--drive-axis` is the velocity component along which the confining
  field of your device oscillates: 0, 1, or 2 for `vx`, `vy`, or `vz`. Its default, 1, is that of the
  examples.
- **The queue runs in parallel and resumes.** Files run one per worker process (`--workers`,
  default one fewer than the number of cores), and each row is written as its file finishes. The same
  command again skips every finished file and retries every file that failed, so an interrupted queue
  is finished by running it again. A file that fails becomes a row with the reason in `error`.
- **Every row is at tier 2**, so a table or fit across the rows is consistent. Do not mix them with
  values of `T_u_f`.
- **Read `diagnostics_warning`.** Text there means that the window may pool several conditions or be
  gated. An empty cell is not proof that the window holds one condition.

[`docs/batch-columns.md`](docs/batch-columns.md) describes every column.

## Worked examples

Three notebooks work through real trajectories. To open the first in JupyterLab:

```
uv sync --group dev
uv run --with jupyterlab jupyter lab examples/trajectory-walkthrough.ipynb
```

- `examples/trajectory-walkthrough.ipynb` takes the flight of the quick start from the SIMION export
  to a Parquet file and to each temperature. Its last section lists what to change for an export of
  your own.
- `examples/reporting-companion.ipynb` follows the [reporting guide](docs/reporting-guide.md) on the
  same flight and on a 1+ bradykinin flight that has no measured `f`.
- `examples/tier3-correction.ipynb` follows the [tier-3 guide](docs/tier3-guide.md), i.e., how `f` is
  measured.

As a worked example of how far the temperatures differ, on the 2+ flight the walkthrough reads
`T_cm` of about 722 K, `T_u` of about 720 K, and `T_u_f` of about 706 K, whereas `T_rs` is about 844
K. The same fit to the time-weighted pool reads about 744 K, so **100 K of that 844 K is from the
recording alone**. These values differ from those of the quick start by 2 to 3 K, because each is a
separate Monte Carlo run. [`examples/README.md`](examples/README.md) says what the flights are and
what they are not.

## Documentation

| Document | What it is for |
| --- | --- |
| [`docs/simion-recording-guide.md`](docs/simion-recording-guide.md) | Recording a SIMION flight that pyrometer can read |
| [`docs/reporting-guide.md`](docs/reporting-guide.md) | What to quote for a condition, and which caveats travel with it |
| [`docs/reported-quantities.md`](docs/reported-quantities.md) | The definition of each reported number |
| [`docs/glossary.md`](docs/glossary.md) | The words, several of which mean something narrower here than in everyday ion mobility usage |
| [`docs/tier3-guide.md`](docs/tier3-guide.md) | Measuring the residual `f` of a condition of your own |
| [`docs/batch-columns.md`](docs/batch-columns.md) | The columns of the CSV |
| [`docs/trajectory-format.md`](docs/trajectory-format.md) | The Parquet format of a stored trajectory, and `tools/simion_to_parquet.py`, which converts an export to it |
| [`AGENTS.md`](AGENTS.md) | Instructions for a coding agent that helps you use pyrometer, and rules for contributors |

## Layout

```
src/pyrometer/   the package: trajectory storage, heat capacity, the internal-energy model,
                 the self-consistent model and its store of measured residuals, the shape
                 metrics, time-resolved reports, and the batch queue
tools/           flight_queue.py (temperatures for a series of files), simion_to_parquet.py
                 (the converter), tier3_correction.py (measures f), bootstrap.py (fetches
                 external/), and check_public.py (the self-check)
examples/        the notebooks, two SIMION exports with their records, and simion/, the
                 program that records a flight the same way
docs/            the documents above
external/        code of other groups, downloaded by bootstrap.py and never included here
```

## Reference code

The internal-energy model follows that of
**[prellgroup/GetIonSPA](https://github.com/prellgroup/GetIonSPA)** (IonSPA), the published code of
the Prell group at the University of Oregon. pyrometer does not run IonSPA. It reads one data file
from a copy of it, which `tools/bootstrap.py` downloads at a pinned commit, and computes everything
in code of its own.

- **The heat capacity is read from IonSPA.** The file `hcprofiles2.json` holds the heat capacity
  per degree of freedom as a function of temperature for each class of ion.
  `pyrometer.data.HeatCapacity` reads the profile and integrates it to the internal energy, as
  IonSPA does.
- **The collision update is implemented here.** `pyrometer.mc.simulate` implements equations 40 to
  43 of the paper on the [collision model](#what-to-cite), and was written with the IonSPA code as
  a reference.
- **The pseudo-atom mass in nitrogen is the published fit, which is not the fit in the pinned
  IonSPA code.** Its coefficients are in `pyrometer.physics`, from the paper and the Zenodo record
  under [What to cite](#what-to-cite). The pinned code holds an earlier fit. That fit and the fit
  for helium are kept as `pyrometer.physics.pseudoatom_mass_n2_2025` and
  `pyrometer.physics.pseudoatom_mass_he`, with coefficients from the IonSPA code
  ([THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md)).
- **The rest has no counterpart in IonSPA:** the time weighting, the self-consistent model, the
  correction tiers, and the widths.

**IonSPA has its own license, which pyrometer does not change.** `tools/bootstrap.py` downloads
IonSPA from its authors, and no IonSPA file is included here. Its license allows non-profit
research use within your institution and does not allow you to redistribute it. Read
`external/GetIonSPA/LICENSE` before you use it.

`tools/bootstrap.py` also downloads two references for the UIMF format of acquired data,
[UIMF-Library](https://github.com/PNNL-Comp-Mass-Spec/UIMF-Library) and
[uimfpy](https://github.com/PNNL-Comp-Mass-Spec/uimfpy), each under the license in its own folder
of `external/`. They document that format for `pyrometer.uimf`. No code is imported from them, and
no temperature needs them.

Without `external/`, the package imports and everything that needs no heat capacity works,
including `T_rs` and `T_cm`. The heat capacity and the internal-energy model raise an error that
names what to fetch.

`T_rs` reproduces the published relative-speed method. Its fit,
`pyrometer.physics.relative_speed_fit`, is transcribed from
**[bushgroup/translational-temperature](https://github.com/bushgroup/translational-temperature)**,
which is public and no longer developed. The comments above the function name the source and state
the two differences from it, i.e., the value of the Boltzmann constant and the source of random
numbers.

## What to cite

If you report a temperature from pyrometer, cite the work its model is built on, and state the
version of pyrometer you used (the tag, or the commit).

- **The collision model.** Prell, J. S. *Int. J. Mass Spectrom.* **2024**, *504*, 117290,
  [10.1016/j.ijms.2024.117290](https://doi.org/10.1016/j.ijms.2024.117290).
- **The heat capacities.** Paris, L. R.; Green, A. W.; Prell, J. S. *J. Am. Soc. Mass Spectrom.*
  **2025**, *36*, 862–872, [10.1021/jasms.5c00008](https://doi.org/10.1021/jasms.5c00008).
- **The pseudo-atom mass in nitrogen.** Green, A. W.; Prell, J. S. *J. Am. Soc. Mass Spectrom.*
  **2026**, *37*, 2552–2564, [10.1021/jasms.6c00292](https://doi.org/10.1021/jasms.6c00292), and
  Green, A.; Prell, J. *Zenodo* **2026**,
  [10.5281/zenodo.24696407](https://doi.org/10.5281/zenodo.24696407). The Zenodo record is
  licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). pyrometer uses its
  coefficients unchanged and its function with two changes, stated in `pyrometer.physics`: the
  sign of one term, and a floor at the mass of the gas.
- **IonSPA itself**, whose license asks you to cite the first two papers above and Shepherd, S. O.;
  Green, A. W.; Wylie, E. P.; Newton, K. R.; Kurulugama, R. T.; Prell, J. S. *J. Am. Chem. Soc.*
  **2025**, *147*, 46854–46870, [10.1021/jacs.5c07327](https://doi.org/10.1021/jacs.5c07327).

## Development record and data

The task history, the working notes, the SIMION sweeps, and the measured data of this project are in
a private repository. Nothing here needs it: the package runs on your own trajectories, on the
examples, and on synthetic input, which is what `tools/check_public.py` verifies. References to a
"lab record" in the code point to that repository.

## License

pyrometer is distributed under the [BSD 3-Clause license](LICENSE), Copyright (c) 2026, University
of Washington. A few parts came from other work and keep its terms; they are listed in
[THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md). The license does not cover IonSPA, which
`tools/bootstrap.py` downloads from its authors under their own license.
