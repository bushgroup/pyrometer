"""Shared core for the steady-state effective-temperature exploration.

Deliberately small: this module holds only what is (a) already duplicated
across explorations, or (b) must not be allowed to drift between them --
physical constants, the dataset registry, trajectory ingestion, the heat
capacity, the relative-speed fit, the shape metrics, and the
pairing/recoil convention guard.

Everything else lives as plain per-task scripts in the private lab repo
(pyrometer-lab), whose layout `_lab_dir` below resolves. Architecture
decisions and rationale: lab record, tasks 07 and 39.

Installed editable into the project's `.venv` (lab record, task 24):
`import pyrometer` works from any script run with `uv run`, no `sys.path`
bootstrap needed.
"""

import os

# --- paths ----------------------------------------------------------------
# __file__ = <ROOT>/src/pyrometer/__init__.py
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                    "..", ".."))
SRC = os.path.join(ROOT, "src")
DOCS = os.path.join(ROOT, "docs")
# Read-only reference checkout (prellgroup/GetIonSPA), cloned by
# `uv run tools/bootstrap.py`. See external.py.
EXTERNAL = os.path.join(ROOT, "external")
# The worked example: one purpose-built SIMION export, its condition and
# workbench records, and the notebook that walks export -> Parquet ->
# temperature. Resolved against this repo root the way EXTERNAL is, and with
# no fallback chain, because unlike the lab trees it is always present -- it
# is tracked here. `examples/README.md` says what it is and what it is not.
EXAMPLE_DIR = os.path.join(ROOT, "examples")
# There is no trajectory parse cache. There was one -- `cache/`, keyed on a
# pinned directory layout, holding a second provenance-free copy of every
# trajectory -- and it is gone with the text exports it existed to avoid
# re-parsing: a windowed read off the storage format is faster than loading it
# was (lab record, task 62, `pyrometer.traj`).


def _lab_dir(name):
    """Resolve a directory carried by the private lab repo (pyrometer-lab).

    The lab repo holds the project's narrative and data: notes, per-task
    explorations, the generated SIMION sweeps (data-project) and the measured
    instrument data (data-experiment). Resolution order: $PYROMETER_LAB, then
    this root (a unified tree), then the sibling ../pyrometer-lab. A missing
    directory still resolves to the sibling path, so accessors raise a
    specific, actionable error on first use rather than here at import.
    """
    sibling = os.path.join(os.path.dirname(ROOT), "pyrometer-lab")
    for base in (os.environ.get("PYROMETER_LAB"), ROOT, sibling):
        if base and os.path.isdir(os.path.join(base, name)):
            return os.path.join(base, name)
    return os.path.join(sibling, name)


NOTES = _lab_dir("notes")
EXPLORATIONS = _lab_dir("explorations")
# The documented SIMION sweeps generated from fresh runs (one subdirectory
# per ion set). Not read-only reference material (unlike EXTERNAL) -- this is
# the project's own real instrument data, tracked in the lab repo with the
# bulk git-excluded there.
DATA_PROJECT = _lab_dir("data-project")
DATA_EXPERIMENT = _lab_dir("data-experiment")
# The two legacy SIMION trajectories the benchmark set needs, moved out of the
# (now retired) bushgroup/translational-temperature checkout by lab record,
# task 61. Legacy in the strict sense: their simulation conditions were not
# recorded at generation time -- see the lab data-sample README.
DATA_SAMPLE = _lab_dir("data-sample")
# Submodules that only the lab repo carries (its readers of raw acquisition
# files) import as `pyrometer.<name>` where that repo is present. A clone
# without it has no such directory, and this entry finds nothing.
__path__.append(_lab_dir("pyrometer_ext"))

# --- physical constants (SI unless suffixed) ------------------------------
KB = 1.380649e-23          # J/K
AV = 6.02214076e23         # 1/mol
DA = 1.0 / (AV * 1000.0)   # kg per Dalton
QE = 1.602176634e-19       # C
EPS0 = 8.8541878128e-12    # F/m
EV = 1.602176634e-19       # J per eV

# --- bath gas -------------------------------------------------------------
# All three data-sample files are N2; the Bush notebooks use 298 K.
T_GAS = 298.0              # K
MG_DA = 28.0               # N2 united-atom gas mass, Da
MG = MG_DA * DA            # kg
ALPHA_N2 = 1.7403e-30      # N2 polarizability volume, m^3

# --- reproducibility ------------------------------------------------------
# One project-wide master seed. Do NOT create module-level Generators in
# exploration code; call pyrometer.rng.stream(<label>) and pass the generator
# explicitly, so that (a) results do not depend on import order and
# (b) common random numbers can be shared deliberately. See pyrometer/rng.py.
MASTER_SEED = 20260818

__all__ = ["ROOT", "SRC", "DOCS", "EXTERNAL", "EXAMPLE_DIR", "NOTES",
           "EXPLORATIONS",
           "DATA_PROJECT", "DATA_EXPERIMENT", "DATA_SAMPLE",
           "KB", "AV", "DA", "QE", "EPS0", "EV",
           "T_GAS", "MG_DA", "MG", "ALPHA_N2", "MASTER_SEED"]
