"""The one place that knows the layout of the read-only reference checkouts.

Decision (lab record, task 07): **import from `external/` in place, do not
vendor.** Rationale: both repos are the published record of the two labs'
methods, so a vendored copy would silently fork; and every number this project
reports is meant to be comparable to what their code does. The cost is that
`external/` must be present -- so each accessor raises a specific, actionable
error rather than an ImportError or a FileNotFoundError from three frames down.

If a repo function ever has to be modified rather than called, copy it into
`pyrometer/` with an explicit provenance comment naming file and function --
never edit anything under `external/`.
"""

import os
import sys

from . import EXTERNAL

TRANSLATIONAL = os.path.join(EXTERNAL, "translational-temperature")
GETIONSPA = os.path.join(EXTERNAL, "GetIonSPA")

# repo-internal paths, isolated here so a repo re-layout is a one-line fix
_TT_SRC = os.path.join(TRANSLATIONAL, "src")
_TT_DATA = os.path.join(TRANSLATIONAL, "data-sample")
_SPA_PKG = os.path.join(GETIONSPA, "release", "ionspa")


def _require(path, what, repo):
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"{what} not found at {path}. Expected the read-only reference "
            f"repo {repo} under external/. Run "
            f"`uv run tools/bootstrap.py` to fetch it, or see the README's "
            f"'Reference code' section.")
    return path


def data_sample(fname):
    """Absolute path to a SIMION trajectory file in the Bush data-sample set."""
    return _require(os.path.join(_TT_DATA, fname),
                    f"trajectory file {fname!r}", "bushgroup/translational-temperature")


def spa_file(fname):
    """Absolute path to a file inside the IonSPA release package."""
    return _require(os.path.join(_SPA_PKG, fname), f"IonSPA file {fname!r}",
                    "prellgroup/GetIonSPA")


def iontemperature():
    """The Bush `iontemperature` module (the current published pipeline).

    Imported by path rather than installed: the repo ships a bare `src/`
    without packaging metadata. Kept as a function (not a module-level
    import) so that merely importing `pyrometer` does not mutate sys.path.
    """
    _require(os.path.join(_TT_SRC, "iontemperature.py"), "iontemperature.py",
             "bushgroup/translational-temperature")
    if _TT_SRC not in sys.path:
        sys.path.insert(0, _TT_SRC)
    import iontemperature
    return iontemperature
