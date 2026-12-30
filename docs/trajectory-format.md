# Trajectory format

pyrometer stores a trajectory as a Parquet table that describes itself, with one file per
condition. A reader who has only the file can say what it is, because the condition, the meaning
of each velocity axis, the unit of every column, and the provenance of the SIMION export are in
the metadata of the file. `pyrometer.traj` implements the format. This document says what a file
carries and how to write and read one. The words are defined in the [glossary](glossary.md), and
the [SIMION recording guide](simion-recording-guide.md) says how to record a flight that can be
stored this way.

You need the format to keep a flight, to read part of a long one quickly, or to measure a residual
`f` at tier 3. The batch queue also reads SIMION text exports as they are.

## Convert an export

```
uv run tools/simion_to_parquet.py examples/data/bradykinin-2plus-35Vguard.txt.gz --out-dir examples/out --condition "@examples/data/bradykinin-2plus-35Vguard.condition.json" --workbench "@examples/data/bradykinin-2plus-35Vguard.workbench.json"
```

This writes `examples/out/bradykinin-2plus-35Vguard.parquet`. The converter then reads the export
again and compares it with the stored table column by column, and it counts the file as done only
if they agree. `--verify-only` repeats the comparison for files that exist. The export is never
deleted.

## Read a file

```python
from pyrometer import data, traj

v_ion, tof, ion_n = data.open_trajectory("examples/out/bradykinin-2plus-35Vguard.parquet")
print(traj.metadata("examples/out/bradykinin-2plus-35Vguard.parquet")["condition"])
```

- `pyrometer.data.open_trajectory` returns the velocities in **m/s**, the time of flight in µs, and
  the ion number of each collision record. Every estimator takes velocities in m/s.
- `pyrometer.data.open_flight` returns the collision records and, where the flight has one, the
  time stream.
- `pyrometer.traj.read` returns the columns as they are stored, i.e., with velocities in **km/s**.
- `pyrometer.traj.metadata` returns the metadata alone.

The first three take `tof_range=(lo, hi)`, a window in µs of flight that includes `lo` and
excludes `hi`.

## Columns

Four columns are required (`pyrometer.traj.REQUIRED`): `tof`, `vx`, `vy`, and `vz`. The others are
stored when the export has them. These are the known columns (`pyrometer.traj.SUPERSET`).

| Column | SIMION header | Unit | What it holds |
| --- | --- | --- | --- |
| `ion_n` | `Ion N` | 1 | Ion number |
| `tof` | `TOF` | µs | Time of flight, ascending |
| `mass_da` | `Mass` | Da | Mass of the ion |
| `charge` | `Charge` | e | Charge of the ion |
| `x`, `y`, `z` | `X`, `Y`, `Z` | mm | Position of the ion |
| `vx`, `vy`, `vz` | `Vx`, `Vy`, `Vz` | km/s | Velocity of the ion |
| `e` | `E` | V | Electrostatic potential at the ion |
| `de_dx`, `de_dy`, `de_dz` | `dE/dx`, `dE/dy`, `dE/dz` | V/mm | Gradient of that potential |

Any other column is an extra, and it must be declared with its unit, type, description, and source
(`--extras`). The converter keeps every column of the export by default. `--profile core` keeps
only the required four and `ion_n`, and a column that it drops cannot be recovered from the file.

## What one row is

The condition block states it as `row_is` (`pyrometer.traj.ROW_IS`).

- **`collision`**: one row per collision, with the velocity of the ion before it, i.e., a
  [collision record](glossary.md#collision-record). A file that does not state `row_is` is read as
  this kind.
- **`timestep`**: one row per interval of flight time, i.e., a
  [time stream](glossary.md#time-stream-row_is). It is already a time average.

The estimators weight each collision record by its mean time between collisions. A temperature from a
time stream that was treated in the same way would read too low, with nothing in the numbers to show it, so a
function that expects one kind refuses the other (`pyrometer.traj.StreamMismatch`).

A time stream is always stored with the collision records of the same flight, as
`<stem>.timestep.parquet` beside `<stem>.parquet`. The condition block of each file names the
other as `companion`, and both carry one `flight_id`. The time stream also states its interval,
`dt_us`, and its `sample_rule`, and it carries the columns `tick` and `ticks`, where `ticks` is the
weight of the row in the time average (`pyrometer.traj.TIMESTEP_EXTRAS`). `pyrometer.traj.pair`
checks that two files are one flight. Collision records without a time stream are a complete file.

## The metadata

The metadata are one JSON document, under the key `pyrometer` of the Parquet file.

| Field | What it holds |
| --- | --- |
| `condition` | What the ion and the instrument were: mass, number of atoms, charge, gas, pressure, and voltages, with `row_is` and `recording_side` |
| `workbench` | What the numbers mean in the instrument: the physical direction of each axis, and the `segments` of the flight, i.e., the time windows that each hold one condition |
| `columns` | The unit, stored type, and description of every column |
| `provenance` | The name, size, and SHA-256 of the export, its header line, and the versions of the software that converted it |
| `schema_version`, `profile`, `sorted_by`, `n_rows` | The version of the format, the columns kept, the sort order, and the number of rows |

You write the first two. The two pairs of JSON files in `examples/data/` are examples, and the
recording guide says [which fields the recording program prints for
you](simion-recording-guide.md#the-condition-and-workbench-records).

## Precision

Velocities are stored in km/s, exactly as SIMION exported them. Columns other than integers are
stored as `float32`, and `pyrometer.traj.read` always returns `float64`.

SIMION prints 6 (`pyrometer.traj.SIMION_SIGNIFICANT_DIGITS`) significant digits. When a file is
written, every column is checked against the printed digits (`pyrometer.traj.decimal_preserved`),
and a conversion that would change one is refused. For an export with more digits, use
`--dtype float64`. The values are widened when they are read because a sum over 10⁷ values in
`float32` loses far more than the storage does.

## Row groups

The rows are in order of `tof`, in groups of about 200 µs (`pyrometer.traj.ROW_GROUP_US`) of
flight. A read with `tof_range` skips every group outside the window, so one plateau of a long
flight is read without decompressing the rest. A short flight or one with few collisions has
longer groups, because a group holds at least 16384 rows (`pyrometer.traj.ROW_GROUP_MIN_ROWS`).
