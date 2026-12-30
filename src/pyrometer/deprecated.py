"""Old public names, kept as deprecated aliases of the manuscript's terms.

The package's names follow the primary manuscript (lab record, task 255).
Every name that changed still resolves under its old spelling, with a
`DeprecationWarning` that gives the new one, so scripts, sidecars and CSVs
written before the change keep working. The tables below are the one list of
them, and `tools/check_public.py` checks every line.

* `MODULE_NAMES` -- functions, classes and constants, resolved by each
  module's `__getattr__` through `module_attribute`.
* `KEYWORDS` -- renamed keyword parameters, accepted by `old_keywords`.
* `RECORD_KEYS` -- record keys and CSV columns, per record class. A record is
  a `dict` that holds the new key only; `rec[old]`, `rec.get(old)`,
  `old in rec`, `rec.pop(old)` and `rec.setdefault(old, ...)` answer for it.

What an alias cannot reach. A plain copy (`dict(rec)`, `{**rec}`) and a
record's iteration, length and JSON carry the new keys only; `rec.copy()`
keeps the aliases. Writing an old key stores it as written. A *value* that
changed (`physics.REPORTED`'s, a chronological record's `channel`) has no old
spelling to look up.
"""

import functools
import os
import sys
import warnings

_HERE = (os.path.dirname(__file__), os.path.dirname(os.path.abspath(__file__)))

MODULE_NAMES = {
    "physics": {
        "ambient_weights": "time_weights",
        "ambient_pool": "time_weighted_pool",
        "ambient_source": "time_weighted_source",
        "AMBIENT_PATH_TIME": "TIME_WEIGHTED_PATH_TIME",
        "AMBIENT_PATH_DEWEIGHTED": "TIME_WEIGHTED_PATH_DEWEIGHTED",
        "AMBIENT_PATHS": "TIME_WEIGHTED_PATHS",
        "T_translational_from_amb": "T_translational_from_cm",
        "pipe_bias_dT_from_amb": "pipe_bias_dT_from_cm",
        "lsq_baseline": "relative_speed_fit",
        "lsq_grid": "relative_speed_grid",
    },
    "metric": {
        "ambient_T_ion": "time_weighted_T_ion",
    },
    "benchmark": {
        "thermal_ambient": "thermal_time_weighted",
        "coherent_ambient": "coherent_time_weighted",
        "mixture_ambient": "mixture_time_weighted",
    },
    "sc": {
        "T_amb_E_from_v2": "T_cm_from_v2",
        "ORDERED_WIDTHS": "CHRONOLOGICAL_WIDTHS",
        "ORDERED_WIDTH_SOURCE": "CHRONOLOGICAL_WIDTH_SOURCE",
        "ORDERED_WIDTH_NOTE": "CHRONOLOGICAL_WIDTH_NOTE",
        "ORDERED_WIDTH_SPLIT": "CHRONOLOGICAL_WIDTH_SPLIT",
        "ORDERED_WIDTH_SPLIT_SCALES": "CHRONOLOGICAL_WIDTH_SPLIT_SCALES",
        "ORDERED_WIDTH_BRACKET": "CHRONOLOGICAL_WIDTH_BRACKET",
        "ORDERED_WIDTH_NOT_MEASURED": "CHRONOLOGICAL_WIDTH_NOT_MEASURED",
        "ordered_width": "chronological_width",
    },
    "timeseries": {
        "ordered_width_report": "chronological_width_report",
        "ordered_trace": "chronological_trace",
        "OrderedRecord": "ChronologicalRecord",
        "ORDERED_N_ENS": "CHRONOLOGICAL_N_ENS",
        "ORDERED_TRACE_N_ENS": "CHRONOLOGICAL_TRACE_N_ENS",
        "ORDERED_PHASE_BINS": "CHRONOLOGICAL_PHASE_BINS",
        "ORDERED_BURN_CYCLES": "CHRONOLOGICAL_BURN_CYCLES",
        "ORDERED_BURN_MIN_US": "CHRONOLOGICAL_BURN_MIN_US",
        "ORDERED_MIN_CYCLES": "CHRONOLOGICAL_MIN_CYCLES",
        "ORDERED_RECORD_US": "CHRONOLOGICAL_RECORD_US",
        "ORDERED_N_SHARDS": "CHRONOLOGICAL_N_SHARDS",
        # private, but read by lab scripts
        "_ordered_replay": "_chronological_replay",
    },
}

KEYWORDS = {
    "mc.recorded_pool_record": {"ambient_path": "time_weighted_path"},
    "physics.T_translational_from_cm": {"T_amb": "T_cm"},
    "physics.pipe_bias_dT_from_cm": {"T_amb": "T_cm"},
}

#: Keys any record of the package may carry.
_COMMON = {
    "T_amb_E": "T_cm",
    "sd_T_amb_E": "sd_T_cm",
    "T_lsq": "T_rs",
    "vif_T_lsq": "vif_T_rs",
    "ambient_path": "time_weighted_path",
    "n_ambient_rows": "n_time_weighted_rows",
    "ambient_ess_frac": "time_weighted_ess_frac",
    "bimodality_ambient": "bimodality_time_weighted",
}

RECORD_KEYS = {
    "Record": _COMMON,
    # `mc.apply_tier` and everything built on it. `T_u` is eq 9 at every
    # tier, so the old tier-2 companions are the plain keys.
    "TierRecord": dict(
        _COMMON,
        T_u_tier2="T_u",
        T_u_sd_tier2="T_u_sd",
        T_u_ci95_tier2="T_u_ci95",
        correction_f="f",
        excess_K="dT_K"),
    # `sc.measure_correction`'s detail
    "MeasurementDetail": dict(
        _COMMON,
        T_u_corrected="T_u_f",
        sd_T_u_corrected="sd_T_u_f"),
    # an entry of `sc.CHRONOLOGICAL_WIDTHS`
    "WidthEntry": {"iid": "resampled"},
    # a row of `batch`'s summary CSV
    "BatchRow": {
        "T_amb_E_K": "T_cm_K",
        "T_amb_E_sd_K": "T_cm_sd_K",
        "bimodality_ambient": "bimodality_time_weighted",
        "ambient_path": "time_weighted_path",
    },
}


def _warn(what, old, new):
    # reported at the first caller outside the package, however deep
    warnings.warn("{} {!r} is deprecated: use {!r}".format(what, old, new),
                  DeprecationWarning, skip_file_prefixes=_HERE)


def module_attribute(module, name):
    """What `module.name` resolves to for a renamed name; else raise the
    usual `AttributeError`. Every module's `__getattr__` ends here."""
    short = module.rsplit(".", 1)[-1]
    new = MODULE_NAMES.get(short, {}).get(name)
    if new is None:
        raise AttributeError("module {!r} has no attribute {!r}".format(
            module, name))
    _warn("pyrometer." + short + " name", name, new)
    return getattr(sys.modules[module], new)


def old_keywords(qualified):
    """Decorator: accept the old keywords of `KEYWORDS[qualified]`."""
    names = KEYWORDS[qualified]

    def wrap(fn):
        @functools.wraps(fn)
        def inner(*args, **kwargs):
            for old, new in names.items():
                if old in kwargs:
                    if new in kwargs:
                        raise TypeError("{}() got both {!r} and its old name "
                                        "{!r}".format(fn.__name__, new, old))
                    _warn(qualified + " keyword", old, new)
                    kwargs[new] = kwargs.pop(old)
            return fn(*args, **kwargs)
        return inner
    return wrap


class Record(dict):
    """A dict whose renamed keys still answer to their old names.

    Holds new keys only. A lookup under an old name (`RECORD_KEYS`) warns and
    returns the new key's value; a key that is really stored always wins.
    """

    ALIASES = RECORD_KEYS["Record"]

    def _new_name(self, key):
        """The stored new name of an old key, or None."""
        try:
            new = self.ALIASES.get(key)
        except TypeError:                       # unhashable: dict will raise
            return None
        if new is None or not dict.__contains__(self, new):
            return None
        _warn("record key", key, new)
        return new

    def __missing__(self, key):
        new = self._new_name(key)
        if new is None:
            raise KeyError(key)
        return dict.__getitem__(self, new)

    def __contains__(self, key):
        return dict.__contains__(self, key) or self._new_name(key) is not None

    def get(self, key, default=None):
        if not dict.__contains__(self, key):
            key = self._new_name(key) or key
        return dict.get(self, key, default)

    def setdefault(self, key, default=None):
        if not dict.__contains__(self, key):
            key = self._new_name(key) or key
        return dict.setdefault(self, key, default)

    def pop(self, key, *default):
        if not dict.__contains__(self, key):
            key = self._new_name(key) or key
        return dict.pop(self, key, *default)

    def copy(self):
        return type(self)(self)


class TierRecord(Record):
    """A temperature reported at a declared tier (`mc.apply_tier`).

    `correction_f` was present and None below tier 3, where the new key `f`
    is absent; the old name still reads None there.
    """

    ALIASES = RECORD_KEYS["TierRecord"]

    def _no_f(self, key):
        if key == "correction_f" and not dict.__contains__(self, "f"):
            _warn("record key", key, "f")
            return True
        return False

    def __missing__(self, key):
        return None if self._no_f(key) else Record.__missing__(self, key)

    def __contains__(self, key):
        return Record.__contains__(self, key) or self._no_f(key)

    def get(self, key, default=None):
        if not dict.__contains__(self, key) and self._no_f(key):
            return None
        return Record.get(self, key, default)


class MeasurementDetail(Record):
    """`sc.measure_correction`'s detail."""

    ALIASES = RECORD_KEYS["MeasurementDetail"]


class WidthEntry(Record):
    """One entry of `sc.CHRONOLOGICAL_WIDTHS`."""

    ALIASES = RECORD_KEYS["WidthEntry"]


class BatchRow(Record):
    """One row of `pyrometer.batch`'s summary CSV."""

    ALIASES = RECORD_KEYS["BatchRow"]


def renamed(mapping, cls=Record):
    """`mapping` as a `cls` with every old key under its new name.

    For data written before the change: a sidecar's diagnostics, an archived
    condition record, a segment reading built by hand. Silent, since the file
    is not the caller's mistake; the values and the key order are kept, the
    blocks under `realizations` are renamed too, and a new key that is
    already there wins over its old spelling. `mapping` is not modified.
    """
    out = cls()
    for k, v in mapping.items():
        new = cls.ALIASES.get(k, k)
        if new != k and dict.__contains__(mapping, new):
            continue
        if k == "realizations" and isinstance(v, dict):
            v = {r: renamed(b, cls) if isinstance(b, dict) else b
                 for r, b in v.items()}
        dict.__setitem__(out, new, v)
    return out
