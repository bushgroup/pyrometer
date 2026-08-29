"""Figure and results conventions.

Task 06 already reads task 03's and task 04's `results.json`, and task 08 will
read all of them, so the *file* is an interface between tasks, not a private
scratch output. `write_results` fixes its shape and stamps provenance --
including whether provisional reference data (task 09) fed the numbers, so a
stale result cannot be mistaken for a final one.
"""

import importlib.metadata
import json
import os
import platform
import subprocess
import sys

import numpy as np

from . import EXPLORATIONS, MASTER_SEED
from .data import PROVISIONAL

FIG_DPI = 150
PANEL_W = 4.2      # inches per panel column, as used by tasks 03 and 04
PANEL_H = 3.4      # inches per panel row


def setup_mpl():
    """Import matplotlib with the non-interactive backend and project defaults.

    Returns the pyplot module. Always call this instead of importing pyplot
    directly: every exploration runs headless (`Agg`), and setting the backend
    has to happen before pyplot is first imported.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "figure.dpi": 110,
        "savefig.dpi": FIG_DPI,
        "savefig.bbox": "tight",
        "font.size": 9,
        "axes.titlesize": 9,
        "legend.fontsize": 7,
        "legend.frameon": False,
    })
    return plt


def _mkdir(p):
    os.makedirs(p, exist_ok=True)
    return p


def exploration_dir(task, *parts):
    """Path to EXPLORATIONS/<task>/<parts...> (the lab tree), creating the directory part.

    `task` is the directory name, e.g. "08-nonboltzmann-regime-map".
    """
    return _mkdir(os.path.join(EXPLORATIONS, task, *parts))


def figs_dir(task):
    """EXPLORATIONS/<task>/figs/ (the lab tree), created if absent."""
    return exploration_dir(task, "figs")


def _repo_state():
    """Short description of the read-only reference checkout's commit, if known,
    plus this project's own -- added once version control existed (lab record, task 22).

    Kept under the meta key "repos" (plural) for continuity with every archived
    results.json, even though only one checkout is left: task 61 retired
    bushgroup/translational-temperature, and results files written before that
    carry a "translational-temperature" key that new ones do not. The
    continuity promise is about the *key*, not about which repos appear under
    it -- reading an archived file back must not need a schema version.
    """
    from . import EXTERNAL, ROOT
    out = {}
    for name in ("GetIonSPA",):
        path = os.path.join(EXTERNAL, name)
        try:
            rev = subprocess.run(["git", "-C", path, "rev-parse", "--short", "HEAD"],
                                 capture_output=True, text=True, timeout=10)
            out[name] = rev.stdout.strip() or "unknown"
        except Exception:
            out[name] = "unknown"
    try:
        rev = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, timeout=10)
        dirty = subprocess.run(["git", "-C", ROOT, "status", "--porcelain"],
                               capture_output=True, text=True, timeout=10)
        out["pyrometer"] = {"commit": rev.stdout.strip() or "unknown",
                            "dirty": bool(dirty.stdout.strip())}
    except Exception:
        out["pyrometer"] = {"commit": "unknown", "dirty": None}
    return out


def _pkg_version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unknown"


def _env_state():
    """Interpreter and numeric-library versions (task 24), so an archived
    results.json is self-describing instead of relying on the environment
    that happened to produce it."""
    return {
        "python_version": platform.python_version(),
        "python_full_version": sys.version,
        "numpy": _pkg_version("numpy"),
        "scipy": _pkg_version("scipy"),
        "matplotlib": _pkg_version("matplotlib"),
        "pyarrow": _pkg_version("pyarrow"),
    }


def provenance(extra=None, provisional_keys=("hc_profile",)):
    """The metadata block stamped into every results file.

    `provisional_keys` names which entries of pyrometer.data.PROVISIONAL actually
    fed these numbers; pass () if none did.
    """
    meta = {
        "master_seed": MASTER_SEED,
        "repos": _repo_state(),
        "env": _env_state(),
        "provisional": {k: PROVISIONAL[k] for k in provisional_keys
                        if k in PROVISIONAL},
    }
    if extra:
        meta.update(extra)
    return meta


def _jsonable(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, dict):
        return {k: _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    return o


def write_results(task, payload, name="results.json", meta=None,
                  provisional_keys=("hc_profile",)):
    """Write EXPLORATIONS/<task>/<name> (the lab tree) as {"meta": ..., "results": payload}.

    Numpy scalars and arrays are converted, so callers need not remember to
    call .tolist()/float() on everything.
    """
    path = os.path.join(_mkdir(os.path.join(EXPLORATIONS, task)), name)
    doc = {"meta": provenance(meta, provisional_keys),
           "results": _jsonable(payload)}
    with open(path, "w") as f:
        json.dump(doc, f, indent=2)
    return path


def read_results(task, name="results.json"):
    """Read another task's results file, tolerating the pre-contract layout.

    Tasks 03/04/06 wrote a bare list or dict with no "meta" wrapper; those are
    returned as-is so cross-task readers work on both shapes.
    """
    path = os.path.join(EXPLORATIONS, task, name)
    with open(path) as f:
        doc = json.load(f)
    if isinstance(doc, dict) and "results" in doc and "meta" in doc:
        return doc["results"]
    return doc
