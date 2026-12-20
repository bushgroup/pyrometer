# SIMION recording guide

This guide takes a SIMION user who already flies ions through their own potential arrays and
workbench program, and has not yet recorded a flight for an analysis like this one, to a
converted, verified and self-describing pair of `.parquet` files that `pyrometer` can read. It
states the recording contract that any collision program must meet, works that contract through
with SIMION's own hard-sphere collision model, HS1, and ships one program,
[`examples/simion/pyrometer_hs1.lua`](../examples/simion/pyrometer_hs1.lua), that makes a stock
HS1 flight meet it and writes a second record of the same flight, the [time
stream](#the-time-stream), beside it. It ends at the verified pair and one sanity read. What to
do with the files after that is the walkthrough notebook's and the [reporting
guide](reporting-guide.md)'s.

The guide defines nothing of its own. A word the [glossary](glossary.md) defines links there, and
a quantity [reported-quantities.md](reported-quantities.md) defines links there. Values held only
in the development record carry "lab record, task NN". That record is private, and nothing here
depends on reading it. SIMION's own documentation is cited by file within a SIMION 8.1
installation; the measurements quoted were made on SIMION 8.1.1.32.

## The recording contract

A file meets the contract when all six clauses hold. Each clause is there because breaking it
gives numbers that look normal and are wrong.

1. **One row per collision, carrying the velocity before it.** The program below writes a row
   at each HS1 collision with the ion's velocity just before the exchange, the velocity HS1
   evaluated the collision rate on. SIMION's own Data Recording cannot write that row: HS1
   assigns the new velocity and only then places its marker, and the recorder writes the ion's
   state at the end of the time step wherever in the step the marker was placed, so a row
   recorded through the marker holds the velocity after the collision. The ambient reweighting
   that every reported number starts from inverts exactly the pre-collision rule, i.e., a row
   written at a rate proportional to the ion's own [collision
   rate](glossary.md#collision-rate-ν_coll) and holding the velocity that rate was evaluated on,
   so it turns the [recorded pool](glossary.md#recorded-pool) into the [ambient
   pool](glossary.md#ambient-pool) only for a file written this way ([before any
   number](reporting-guide.md#before-any-number)). On post-collision rows it returns a value
   low by 5 to 6 % of the ion's excess over the gas temperature at 1060 Da and 0.7 % at 8600 Da
   (lab record, task 127).
2. **Nothing else writes a row into the recording, and no row is skipped.** Not "Ion's Every
   Time Step", not time markers, not HS1's own collision marker (the program turns it off), not
   another program that calls `mark()`, and no skip on export. A row at fixed times or a
   speed-correlated skip inside the recording adds a second weighting the reweighting does not
   undo, and nothing in the file shows it. A record at fixed times is still worth having, and the
   program writes one, the [time stream](#the-time-stream), to a file of its own.
3. **A discrete hard-sphere collision model in one uniform gas at rest.** The reweighting is
   HS1's own collision kernel, `pyrometer.physics.mean_rel_speed`, for one gas mass, one gas
   temperature and a cross section that does not depend on speed. A gas with a mean velocity, a
   pressure or temperature that varies with position, or a mean free path fixed by hand gives a
   different rate law. A model without discrete collisions, such as SIMION's statistical diffusion
   model (SDS), gives no rows to weight at all.
4. **One ion and one condition per file**, or a declared `segments` block that cuts the file into
   its conditions. A pool holding two conditions is a mixture
   ([segmentation](glossary.md#segmentation)). With more than one ion flying at once, `mark()`
   marks every ion whenever any one of them collides, a limitation HS1's own header states.
5. **The required columns, by their header names.** `pyrometer.traj.read_simion_text` locates
   columns by the names SIMION writes in the header, never by position, and refuses a header it
   has no canonical name for. The columns it knows are `pyrometer.traj.SUPERSET`; the ones it cannot
   do without are `pyrometer.traj.REQUIRED` plus the ion number. The settings below list them.
6. **The declared gas is the flown gas.** `pyrometer` assumes N₂ of 28.0 Da (`pyrometer.MG_DA`) at
   298.0 K (`pyrometer.T_GAS`) unless told otherwise. A different gas has to be passed to it, as `T_gas` and the gas mass
   (`mg_da` or `mg`) to `pyrometer.mc.simulate` and `pyrometer.physics.ambient_weights`. The
   program below prints the gas HS1 flew with, so the two can be checked against each other.

## Importing the program in place of HS1

Keep SIMION's `collision_hs1.lua`, unedited, in the folder that holds your workbench program. It
ships in `examples\collision_hs1\` of a SIMION 8.1 installation, and copies of it sit beside the
`ims`, `ionfunnel` and `trap` examples. Put `pyrometer_hs1.lua` beside it, and in your workbench
program replace `simion.import("collision_hs1.lua")` with:

```lua
simion.import("pyrometer_hs1.lua")
```

If your workbench program *is* a renamed copy of `collision_hs1.lua`, switch first to the import
form that SIMION's HS1 README describes, keeping your own code in its own file.

The program changes nothing about the collisions. It writes one row per collision itself, in
SIMION's own row format and at the recorder's six-digit precision, carrying the velocity before
the collision; SIMION writes a program's output into the recording file, so the rows land
below the header the recorder writes. Held against SIMION's own rows collision for collision
on one flight: time, position, potential and all three gradient components equal digit for
digit on 103 910 collisions, the velocity different on every one, the event rate and the
flight's dynamics unchanged, and no measurable cost in wall time (lab record, task 127). It
sets `_mark_collisions` to 0 and `_trace_level` to 0 for every Fly'm, whatever they were set
to, and says what it overrode. It refuses to fly, with an error naming the reason, when particles are flown grouped, when a second
particle starts, when `_mean_free_path_mm` is fixed by hand, when the gas has a mean velocity, or
when pressure, temperature or gas velocity has been made position-dependent through HS1's hooks.
Each refusal is a clause of the contract. It also refuses when `pyrometer_ts.txt` is already where
it would write the time stream, which is a previous flight's (below). As the particle starts it
prints one line, beginning `pyrometer_hs1: `, holding the gas and ion facts as JSON and naming the
time stream's file and interval; SIMION writes that line to its log, to standard output, and to
the recording file above the header, where the converter passes over it.

## The time stream

The program writes a second record of every flight, the time stream, to `pyrometer_ts.txt` in the
folder SIMION is working in. Flown as below, with `simion.exe` started in the workbench's folder,
that is where it lands (lab record, task 137); from the GUI, look for it after the first flight.
The program writes the file itself, with `io.open`, never through SIMION's recorder or its time
markers. A row is written at the end of the first time step that ends at or past each tick `k·dt`,
`dt` being `_pyrometer_dt_usec`, and it carries the velocity that step flew with, the same saved
velocity a collision row carries, before HS1's exchange at the step's end. A tick falls in a step
with probability proportional to the step's length, so the mean over the rows, each weighted by
the number of ticks its step covered, is the time average of the flight, i.e., the rows are the
[ambient pool](glossary.md#ambient-pool) with no reweighting. The program sets no time step of its own, so
the flight is the one the recording alone would have flown. The velocity after the exchange
would be the wrong side here too: on a 707 K bradykinin plateau it reads 1.1 K low, the share of
ticks that land on a colliding step (about one in twenty at HS1's default `_steps_per_MFP`) times
clause 1's difference (lab record, task 134).

Each row holds SIMION's fourteen elements as the recording prints them, then `tick`, the first
tick the row samples, `ticks`, how many its step covered and so the row's weight, `collided`, 1
when HS1 collided at the step's end, and `tof_full`, the time of flight to 17 digits. The file
opens with a `pyrometer_hs1_ts: ` line of JSON that states `dt_us` and the sampling rule, then its
header. Every reader in `pyrometer` that takes a SIMION recording refuses it, because read as
collisions and reweighted, a time stream reads `T_amb_E` 26 to 198 K low on a 1060 Da ion held at
496 to 1160 K (lab record, task 134). It is converted only beside its recording (below).

**Choosing `dt`.** Resolve the fastest periodic drive in your workbench, an rf or a travelling
wave, by twenty samples per period or more, and keep the period from being a whole multiple of
`dt`, which would sample the same few phases every period. The default, 0.05 µs, is 21.2 samples
per period of a 943 kHz rf and steps through 20 000 of its phases every millisecond. A finer `dt`
costs rows and buys little: on a 3200 µs plateau, keeping only every fifth tick moved `T_amb_E` by
0.4 to 0.8 K rms, against the 2.1 to 2.8 K that the plateau's own history carries (lab record,
task 134). At 0.05 µs the time stream adds about 10 % to the rows of a 1060 Da flight and 3 % to
those of an 8600 Da one. Setting `_pyrometer_dt_usec` to 0 writes no time stream, and the flight
is then a recording alone, as before.

**One time stream per flight.** The program refuses to fly when `pyrometer_ts.txt` already exists
where it would write, because that file is a previous flight's and belongs with that flight's
recording. Move it beside its recording as `<recording stem>.ts.txt`, which is where the converter
looks for it, or fly each flight in a folder of its own.

## Setting the gas in your own program

Declare HS1's gas adjustables again after the import, with the values you mean to fly:

```lua
adjustable _gas_mass_amu = 28.0
adjustable _temperature_k = 298.15
adjustable _pressure_pa = 3.0 * 133.322368
adjustable _sigma_m2 = 3.44e-18
```

Set the time stream's interval the same way, `adjustable _pyrometer_dt_usec = 0.05`, when your
drive needs a different one. SIMION gives each file its own view of an adjustable variable, and
a file sees only the ones it declares. A value set by `fly --adjustable` reaches every file that declares the name, and an assignment made in one declaring file reaches the others (lab record,
task 126). Chain any segment you define yourself to the one already defined, as SIMION's examples
do, so that HS1 and the program still run:

```lua
local previous_other_actions = segment.other_actions
function segment.other_actions()
  previous_other_actions()
  -- your code
end
```

## Data Recording

On the Data Recording screen, reached from the Particles tab:

| Panel | Setting |
| --- | --- |
| What Data Elements to Record | **Exactly these fourteen, and no others: Ion n, TOF, Mass, Charge, X, Y, Z, Vx, Vy, Vz, E, dE/dx, dE/dy, dE/dz.** The program writes every row with these fourteen elements in SIMION's order, and the header line SIMION writes from this screen has to name them: the reader refuses a file whose header names a different number of columns from its rows, so a mismatch is loud, not silent. |
| When to Record These Data Elements | **All Markers**, and nothing else. With the program's marking off nothing fires it, so SIMION writes the header and no rows of its own; it is still the box to set, because every other box writes rows. |
| Format to Use For Recorded Data | Include Header on. Delimited by a comma, not Verbose. Number format G with width 0, which prints 6 (`pyrometer.traj.SIMION_SIGNIFICANT_DIGITS`) significant digits, the precision the converter checks every stored value against. |

Save the screen as a `.rec` file beside the workbench. All Markers is the box that records on
`mark()`, the call HS1 makes at each collision when its marking is on. SIMION's own test-plane
library documents it as the box to set for its markers (`examples\test_plane\testplanelib.lua`).
Confirmed by flight: with this recording and marking turned off, SIMION writes the header and
no rows (lab record, task 126), which is the state the program relies on.

On the Particles tab, define **one particle**, leave **Grouped** unchecked, and leave **Time
Markers** off. A time marker is a marker, so it writes a row into the recording too. Nothing on
either screen concerns the time stream, which the program writes itself.

## Flying without the GUI

A two-line Lua file run as `simion.exe --nogui lua job.lua` flies one condition:

```lua
simion.command[[fly --particles=one.fly2 --recording=pyrometer.rec --recording-enable=1 --recording-output=flight-001.txt --retain-trajectories=0 --adjustable _random_seed=48213 my.iob]]
```

Give every flight its own output file name (see the pitfalls below) and either its own folder or
a move of `pyrometer_ts.txt` to `flight-001.ts.txt` before the next one, and pass the condition's
values as `--adjustable name=value` flags.

**Give every flight its own `_random_seed`.** At HS1's `_random_seed` of 0 the gas draw is seeded
from the clock second in which the Fly'm starts, after the arrays load, so flights that start in
the same second fly one realization, row for row. Three flights launched within 0.11 s of each
other did, and so did two launched 2.6 s apart (lab record, task 134), so spacing the launches is
not a fix. A distinct seed per flight is, and the seed HS1 used is in the printed JSON. A seed does
not make a flight repeatable: two flights at the same nonzero seed are two realizations (lab
record, tasks 126, 127 and 137), so a seed labels a realization and cannot reproduce one.

## Checking the setup on SIMION's own example

Before flying your own workbench, one field-free flight on SIMION's `examples\collision_hs1`
workbench tests the whole chain against a number known in advance. Copy `collision_hs1.pa`,
`collision_hs1.lua` and `test2.iob` (renamed `check.iob`) into an empty folder with
`pyrometer_hs1.lua`, the `.rec` file and two small files of your own. The workbench program,
`check.lua`:

```lua
simion.workbench_program()
simion.import("pyrometer_hs1.lua")
adjustable _gas_mass_amu = 28.0
adjustable _temperature_k = 298.15
adjustable _pressure_pa = 3.0 * 133.322368
adjustable _sigma_m2 = 3.44e-18
adjustable _t_stop_us = 2000
local previous_other_actions = segment.other_actions
function segment.other_actions()
  previous_other_actions()
  if ion_time_of_flight >= _t_stop_us then ion_splat = -1 end
end
```

and the particle, `one.fly2`, one 1060 Da, 2+ ion launched at 3/2 kT:

```lua
particles {
  coordinates = 0,
  standard_beam {
    n = 1, tob = 0, mass = 1060, charge = 2,
    x = -240, y = 0, z = 0, ke = 0.03854,
    az = 0, el = 0, cwf = 1, color = 0
  }
}
```

With no field the ion stays at the gas temperature, so its collision rate is `n σ ⟨c_rel⟩` for a
Maxwellian pair, 160.8 per µs at these values. Count the rows from 20 µs to the end: SIMION's
first time step at launch speed is about 12 µs long and HS1 allows at most one collision in it.
Expect 0.97 to 0.98 of the prediction at HS1's default `_steps_per_MFP` of 20, because HS1
allows at most one collision per time step and so collides about 1/(2 × `_steps_per_MFP`) less
often than the formula. Measured through SIMION's marker recording: 0.9745 at the default and
0.9991 ± 0.0018 at 200 (lab record, task 126); the program's own rows come at the same rate,
1.001 of the marker recording's over four 4360 µs flights (lab record, task 127). A ratio near
1 means one row per collision. A file with only a header means your workbench program still
imports `collision_hs1.lua` directly with its marking off, or a segment you defined replaced the
program's instead of chaining to it. Beside the recording the flight leaves `pyrometer_ts.txt`,
whose `ticks` sum to about 40 000, one per 0.05 µs of the 2000 µs flight; the converter checks it
against its rule and ties it to the recording.

## Pitfalls

These are the ways a flight has gone wrong in this project's own record, each found after the
fact.

- **An override that does nothing.** SIMION refuses a misspelled `--adjustable` ("not a declared
  adjustable variable"), but it accepts the name of a variable your program declares and never
  reads, and the flight then runs at the default. Four of the nine overrides one batch workflow
  passed were of that kind, including the rf phase it meant to set (lab record, task 23). Check
  each override by finding where your program reads it. The printed JSON shows what HS1 read.
- **One realization per flight, and two flights can be one.** HS1's `_random_seed` does not make a
  flight repeatable, whatever its value, so a re-flown condition is a new realization (lab record,
  tasks 64, 126 and 127). The converse fails at a seed of 0: flights that start their Fly'm in the
  same clock second come out bit-identical, without any error (lab record, tasks 78 and 134).
  Give every flight its own seed, as above, and compare a hash of each file's opening rows before
  counting N flights as N realizations.
- **A time stream from another flight.** `pyrometer_ts.txt` is overwritten by nothing, because the
  program refuses to fly while one is there, but a renamed one can still be paired with the wrong
  recording. The converter refuses that pair, as above.
- **SIMION appends to an existing recording file.** A second Fly'm to the same output name adds a
  second block below the first. The converter then stops on the second block, but only if the
  name was reused; use a new name per flight.
- **Anything a workbench program prints goes into the recording file.** That is how the
  program's rows get there, and it cuts both ways: HS1's own kinetic-energy trace, at
  `_trace_level` 1 or 2, lands between the rows and the export no longer parses, which is why
  the program sets it to 0, and a `print` of your own inside the flight does the same.
- **A row recorded through SIMION's marker is post-collision.** With `_mark_collisions` at 1
  and no program writing rows, every row holds the velocity after the collision, and a
  temperature taken on the file reads low by 5 to 6 % of the ion's excess over the gas
  temperature at 1060 Da (lab record, task 127). No placement of `mark()` changes that, and
  deferring the exchange to make the end-of-step state pre-collision changes the dynamics; the
  program writes its own rows for this reason. Say which side a file holds in its condition
  block (`recording_side`); a file without the field is read as `post`.
- **The headless command line.** A string passed to `simion.command` longer than 503 characters
  stops SIMION 8.1 with no output and no error message. SIMION also writes every recorded row to
  standard output as well as to the file, so a script that captures standard output must read it
  as it comes or send it to a file, or the run stalls when the pipe fills (lab record, task 23).
- **The start of a flight.** HS1 has no step limit until its first call, so the first time step
  at launch speed can be long and holds at most one collision. An ion launched at rest then takes
  a few microseconds to warm: 5 µs on the shipped 2+ example (lab record, tasks 105 and 131). Check the start
  of the file against the rest before treating it as steady state.
- **Ion loss.** A driven ion can reach an electrode, and an ion that does is lost: the file ends
  early, or, worse, the last stretch before it is an accelerating excursion averaged into what
  looks like a steady-state number. The shipped 1+ example's ion, held at its own condition, would
  reach the board at about 4.3 ms against its 501 µs flight (lab record, task 64). Compare the last
  TOF with the planned flight, and watch the position columns approach the electrodes.
- **A file that spans an [activation sequence](glossary.md#activation-sequence)** holds several
  conditions. Declare its segments; `pyrometer.metric.detect_pooling` can miss a plateau that is a
  small fraction of the file.

## The condition and workbench records

`tools/simion_to_parquet.py` stores two JSON records inside each file: a condition block, saying
what the ion and the instrument were, and a workbench block, saying what the columns and rows mean.
The shipped example's pair, `examples/data/bradykinin-2plus-35Vguard.condition.json` and
`.workbench.json`, is the reference case. Keep yours as tracked files, one pair per flight, beside
the export.

**What the program fills.** Copy the printed `condition` object into the condition block as it
stands, and the printed `hs1`, `forced`, `recorder`, `rows_written_by`, `columns` and
`simion_version` entries into the workbench block. The printed `time_stream` entry needs no copy:
the converter reads the time stream's own line. The condition's printed fields:

| Printed key | Meaning | Set in SIMION by |
| --- | --- | --- |
| `m_da`, `charge` | ion mass (Da) and charge (e) | the particle definition |
| `ccs_nm2` | hard-sphere cross section, nm² | `_sigma_m2` |
| `pressure_torr` | gas pressure | `_pressure_pa` |
| `gas_mass_da`, `gas_temperature_k` | gas mass and temperature, the `mg_da` and `T_gas` to pass to `pyrometer` | `_gas_mass_amu`, `_temperature_k` |
| `n_ions` | always 1, since the program refuses a second particle | the particle definition |
| `row_is` | always `collision`: one row per HS1 collision. The time stream's own line says `timestep`, with its `dt_us` and `sample_rule`, and the converter writes the companion file's block from yours with those three changed and the pair's tie added (`pyrometer.traj.tie`) | the program |
| `recording_side` | always `pre`: the row holds the velocity before the collision, in the recording and in the time stream alike | the program |

**What you type.** Everything the program cannot know: the ion's name and atom count (`ion`,
`natoms`; the atom count sets its heat capacity), the gas's name, the instrument settings that
define your condition, whether the file is one condition or a sequence (`is_sequence`, and the
`segments` block in the workbench record), a description and the provenance of the flight. In the
workbench block: which physical direction each axis is (`axes`, `position_axes`), the frame the
export is written in, and any setting a reader needs that your program applies, such as a phase
or an inert override; `row_is` and `recording_side` come printed, and the sanity read below is
what confirms the first. The
shipped example's workbench file shows the notes worth keeping, including the ones that record
what did not happen.

## Convert, verify and read once

Move the time stream beside the recording as `flight-001.ts.txt`, then convert, with the two
records, and verify:

```bash
uv run tools/simion_to_parquet.py flight-001.txt --condition @flight-001.condition.json --workbench @flight-001.workbench.json
uv run tools/simion_to_parquet.py flight-001.txt --verify-only
```

The converter finds `flight-001.ts.txt` beside the recording (or takes `--time-stream`) and writes
the pair: `flight-001.parquet`, the collision file, and `flight-001.timestep.parquet`, its
companion, both carrying one `flight_id` (the stem, or `--flight-id`). It re-reads both sources and
checks every stored value against the digits printed, and refuses rather than rounds. It refuses
two texts that are not one flight: every time row on a colliding step must match a recording row
at the same time of flight and velocity, which two flights fail on their first such row. It
refuses a time stream that does not follow its rule, i.e., one that misses a tick, counts one
twice, or covers a tick its step did not reach. A recording whose program says it wrote a time
stream is refused without one, unless `--no-time-stream` says to convert the collision file alone.
Then read the pair once through `pyrometer.data.open_flight` and check four things before using
it:

```python
import numpy as np
from pyrometer import DA, KB, data, metric, physics

flight = data.open_flight("flight-001.parquet")
v, tof, ion_n = flight.collision
assert np.all(np.diff(tof) >= 0) and len(np.unique(ion_n)) == 1

# The row rate against the rate this pool's own velocities predict.
p_pa, T_gas, sigma, mg_da = 3.0 * 133.322368, 298.15, 3.44e-18, 28.0
c_rel = physics.mean_rel_speed(np.linalg.norm(v, axis=1), T=T_gas, mg=mg_da * DA)
predicted = p_pa / (KB * T_gas) * sigma / np.mean(1.0 / c_rel) * 1e-6
observed = (len(tof) - 1) / (tof[-1] - tof[0])
print(observed / predicted, tof[-1])

print(metric.detect_pooling(v, tof))
```

1. **`tof` ascending, one ion number.** Anything else is two flights in one file.
2. **The last TOF is the planned end of the flight.** Earlier means the ion was lost.
3. **The row rate agrees with the rate the file's own velocities predict**, two or three
   percent below it at HS1's default `_steps_per_MFP`, for the reason the setup check gives: 0.975 on
   the shipped 2+ example, recorded through the program (lab record, task 131). A
   ratio well below that means rows are missing; well above, rows are being written for something
   other than collisions.
4. **`detect_pooling` does not flag.** A flag means the file holds more than one condition. A
   clean result is weak evidence only; segment by the time program you flew.

## How long to fly

That is set by what you mean to report, and each reported quantity states its own floor. The
error bar of `T_u` depends on the recording's span ([error bar of
`T_u`](reported-quantities.md#error-bar-of-t_u-t_u_sd)). The condition diagnostics need dwell
windows for [`Q_het`](reported-quantities.md#dwell-window-heterogeneity-q_het_longest_window), about
150 µs at least, and 3200 µs (`pyrometer.sc.BIMODALITY_MIN_SPAN_US`) for the [drive-axis
bimodality](reported-quantities.md#drive-axis-bimodality-bimodality_ambient), which is reported as
undetermined on anything shorter. `Z_K` is not comparable between pools of
different size ([shape significance](reported-quantities.md#shape-significance-z_k)), and
`T_rate` needs an effective sample size ([rate-matching
temperature](reported-quantities.md#rate-matching-temperature-t_rate)). Read the entries for what
you will quote before choosing a length.

## Next

The verified collision file is the input to `examples/trajectory-walkthrough.ipynb`, whose
section 9 lists what to change to run it on your own export, and to the [reporting
guide](reporting-guide.md), which says what to quote for it and in what order.
`pyrometer.data.open_flight` hands back the time stream beside the collision rows, and every
consumer of an ambient quantity in the package takes it as `timestep=`: given it, the ambient
means are the time average read directly, its `ticks`-weighted plain mean; without it they reach
the same average by reweighting the collision rows. Each record says which path it took in
`ambient_path` ([ambient path](reported-quantities.md#ambient-path-ambient_path)). The collision rows carry the
event rate, the collision ensemble and the shape diagnostics on either path.
