"""Dataset registry, trajectory ingestion, and heat capacity.

The registry exists because tasks 03 and 04 each hard-coded their own copy of
the same three-file table with different auxiliary columns (03: `natoms`;
04: `charge`, `ccs_A2`), which is exactly the kind of duplication that drifts.
Provisional values are flagged: see PROVISIONAL below and task 09.
"""

import json
import os
from dataclasses import dataclass

import numpy as np

from . import AV, DA, DATA_PROJECT, DATA_SAMPLE, KB, MG_DA
from . import external, traj

# Values still awaiting the supporting information requested by task 09.
# Anything derived from these carries the same caveat -- pyrometer.report.provenance()
# stamps it into every results file.
# hc_profile was listed here until task 09 obtained the Paris 2025 SI and found
# that hcprofiles2.json ships the Paris class averages bit-identically (all six
# classes, 0.0 max difference on the identical 149-point grid; `peptide` to
# 5e-10). Nothing derived from it was ever provisional in substance. See
# the lab note heat-capacities -- and do not switch to the `peptide90` profile,
# which has no Paris counterpart and no documented provenance.
# `ccs_A2` is provisional for the legacy data-sample files only. The task 23
# generated sweep's value is exact by construction: 12.6 nm^2 = 1260 A^2 is the
# `_sigma_m2` the SIMION runs were actually flown with, read off the batch
# notebook, not a literature guess. (Note it is *not* the 1500 A^2 carried by the
# legacy `UBQ 25Vguard` entry for the same ion -- that one is the guess.)
PROVISIONAL = {
    "ccs_A2": "order-of-magnitude only for the legacy data-sample files; "
              "sets the Langevin fraction lambda (task 04). Needs literature "
              "CCS values. Exact for the task 23 UBQ-sweep entries.",
}


# The potential arrays a registered file was flown in. A table, a fit or a
# tier-3 lookup holds rows of one geometry only (lab record, task 171); the
# store's case names carry the same split (`pyrometer.sc.geometry_of`).
GEOMETRIES = {
    "stock": "the stock arrays: the documented sweeps' sim/standard.GEM "
             "(ubq-6plus, bk-2plus and the sets built on them), on which the "
             "record was flown until task 171",
    "hold": "the hold region (data-project set hold-region-half-cell): region "
            "5 of SLIMPHONY's boards with both junctions, flown at region 5's "
            "rotation 0 in its tandem well (lab record, tasks 167, 169, 171); "
            "the geometry of record since 2026-11-23",
    "unrecorded": "no recorded potential arrays: the two legacy data-sample "
                  "exports, whose workbench was never recorded, and synthetic "
                  "files a check writes",
}


class Dataset:
    """One SIMION trajectory condition.

    `root` selects the tree: None is the lab repo's `data-sample/` (the two
    legacy files), "data-project" the documented generated sweeps.
    `geometry` names the potential arrays the file was flown in, a key of
    `GEOMETRIES`, and is required: a hold-region row never shares a table
    with a stock row, so a dataset that does not say which it is cannot be
    placed.
    """

    def __init__(self, key, fname, m_da, natoms, charge, ccs_A2,
                 hc_profile="peptide", gas="n2", note="", root=None,
                 geometry=None):
        if geometry not in GEOMETRIES:
            raise ValueError(
                "dataset {!r}: name its geometry, one of {} -- there is no "
                "default (lab record, task 171)".format(key, sorted(GEOMETRIES)))
        self.key = key
        self.geometry = geometry
        self.fname = fname
        self.m_da = m_da
        self.natoms = natoms
        self.charge = charge
        self.ccs_A2 = ccs_A2
        self.hc_profile = hc_profile
        self.gas = gas
        self.note = note
        # None -> DATA_SAMPLE/trajectories (the two legacy sample files;
        # `fname` is the bare basename). "data-project" -> DATA_PROJECT, the
        # documented guard-voltage sweep task 23 generates; `fname` is then
        # relative to DATA_PROJECT and carries the set subdirectory, e.g.
        # "ubq-6plus/trajectories/<file>.parquet".
        self.root = root

    @property
    def mi(self):
        """Ion mass in kg."""
        return self.m_da * DA

    @property
    def mu(self):
        """Ion-neutral reduced mass in kg."""
        return self.mi * MG_DA * DA / (self.mi + MG_DA * DA)

    def load(self, tof_range=None, consumer=None):
        """(v_ion [m/s, (N,3)], tof [us], ion_n) for this condition.

        `tof_range=(lo, hi)` reads only that half-open window off disk.
        Collision records only, as `open_trajectory`.
        """
        return load_trajectory(
            self.fname, root=self.root, tof_range=tof_range,
            consumer=consumer or "pyrometer.data.dataset({!r}).load".format(
                self.key))

    def load_flight(self, tof_range=None, consumer=None):
        """Both streams of this condition's flight, as `open_flight`."""
        return load_flight(
            self.fname, root=self.root, tof_range=tof_range,
            consumer=consumer or
            "pyrometer.data.dataset({!r}).load_flight".format(self.key))

    def heat_capacity(self):
        return HeatCapacity(self.natoms, self.hc_profile)

    def __repr__(self):
        return "<Dataset {} {} Da {}+>".format(self.key, self.m_da, self.charge)


# The two legacy conditions in the lab repo's data-sample/ (moved there from
# the retired bushgroup/translational-temperature checkout, task 61). Each is a
# whole CLOCK activation sequence, not one condition -- segment before fitting.
# m_da / natoms / charge as used by tasks 03 and 04; ccs_A2 provisional.
# Two further entries were retired by task 61; see the record below DATASETS.
DATASETS = {
    d.key: d for d in [
        Dataset("BK 25Vguard", "trapped_BK_10Vamp_2.5Torr_25Vguard.parquet",
                m_da=1060.56, natoms=150, charge=1, ccs_A2=245.0, geometry="unrecorded",
                note="bradykinin+, TW-SLIM stationary wave, 2.5 Torr, 10 Vpp. "
                     "**NOT a single condition despite the filename**: the "
                     "file is a whole CLOCK activation sequence -- 5 V guard "
                     "0-3200 us, ramp, 25 V guard 3600-6800 us, ramp, 5 V "
                     "guard 7200-10400 us (Figure-5.ipynb; v_rms 247 -> 436 "
                     "-> 252 m/s). Fitting it whole mixes conditions and "
                     "manufactures a tail-heavy non-Boltzmann signature "
                     "(task 08). Use pyrometer.benchmark's BK-CLOCK / BK-preCLOCK / "
                     "BK-postCLOCK segments instead. Loading it unwindowed "
                     "now prints a warning (metric.detect_pooling, task 18). "
                     "Task 18's windowed sweep confirms both ramps are "
                     "~400 us wide (3200-3600, 6800-7200) and finds **no "
                     "resolvable internal/translational equilibration lag** "
                     "through either one (+5.3+/-18.1 us and +4.1+/-23.2 us "
                     "from a chronological internal-energy MC vs the "
                     "translational trace) -- consistent with, and the first "
                     "real-data bound on, the project's assumed tens-of-us "
                     "equilibration."),
        Dataset("UBQ 25Vguard", "trapped_UBQ_10Vamp_2.5Torr_25Vguard.parquet",
                m_da=8600.0, natoms=1237, charge=6, ccs_A2=1500.0, geometry="unrecorded",
                note="ubiquitin 6+, TW-SLIM stationary wave, 2.5 Torr, "
                     "10 Vpp. Added 2026-08-18. **A whole CLOCK activation "
                     "sequence, not one condition** -- same structure and "
                     "timings as the BK file: 5 V guard 0-3200 us, ramp, 25 V "
                     "3600-6800, ramp, 5 V 7200-10400 (v_rms 210 -> 358 -> "
                     "210 m/s). Segment it before fitting. Matched partner to "
                     "the BK file at identical conditions, so the pair "
                     "isolates ion identity (CLOCK Tables S4 vs S5). Segment "
                     "T_rs reproduce Table S5 to +1.3 K, and the 25 V "
                     "segment is the strongest REAL coherent case in hand: "
                     "Z_K = -17.6 against BK-CLOCK's -8.6. Loading it "
                     "unwindowed now prints a warning (metric.detect_pooling, "
                     "task 18). Task 18's windowed sweep finds no resolvable "
                     "equilibration lag through either ramp here either "
                     "(+2.6+/-10.8 us, -2.4+/-9.0 us), and its fine-windowed "
                     "Z_K(t) suggests (noisily) that the coherent signature "
                     "establishes faster and/or more strongly within the "
                     "first ~500 us of this plateau than BK's does at the "
                     "same instrument condition -- consistent with, but not "
                     "yet a confirmation beyond, task 12's mass-ordering "
                     "finding at the full-plateau level."),
    ]
}


# ---------------------------------------------------------------------------
# Retired conditions (task 61, 2026-08-29).
#
# `GRGDS2+` and `UBQ 5Vguard` are no longer registered. Their trajectory files
# were not carried over when the two benchmark files moved to the lab repo's
# `data-sample/`, and `pyrometer.benchmark`'s `GRGDS` and `UBQ-5Vguard` cases
# went with them. Explorations 03, 04, 06 and 08 name these two files and are
# no longer re-runnable for those conditions; their archived `results.json`
# are unaffected.
#
# **Retirement is reversible, and nothing here is lost.**
# bushgroup/translational-temperature stays public and frozen at commit
# 6b51d4c -- the commit `tools/bootstrap.py` pinned before task 61 -- so both
# files can be re-fetched from its `data-sample/` and both entries restored
# verbatim from the record below.
#
# The two entries, exactly as they stood. `UBQ 5Vguard`'s unrecoverable-
# condition warning is a standing caveat of this project and does not lapse
# with its registry entry: that file is not a mild condition, its
# guard/wave/pressure combination cannot be reconstructed, and it must never
# be used as a calibration point or sweep member. Anything that cites a
# measurement made on either file still means what it said -- the measurements
# happened; it is only the registry membership that ends here.
#
# Dataset("GRGDS2+", "170309_GRGDS_6Vcm_10V_5trskp.txt.gz",
#         m_da=491.0, natoms=66, charge=2, ccs_A2=190.0,
#         note="rf-confined drift cell, 6 V/cm, 10 V amplitude"),
#
# Dataset("UBQ 5Vguard", "trapped_UBQ_5V_guard.txt.gz",
#         m_da=8600.0, natoms=1237, charge=6, ccs_A2=1500.0,
#         note="ubiquitin 6+, TW-SLIM stationary wave, 5 V guard. "
#              "NB: CLOCK Fig. 5C is the 25 V guard condition, "
#              "which is not in data-sample. **This file is more "
#              "strongly driven than its name suggests, and its full "
#              "condition is unknown.** Guard potential, wave height "
#              "and pressure are independent per-trajectory parameters "
#              "and only the guard potential is in the filename, so "
#              "\'5 V guard\' does not pin a condition. T_rs = 397.0 K "
#              "matches neither published 5 V guard value (369.6 K at "
#              "15 Vpp/3.0 Torr, Table S3; 347.0 K at 10 Vpp/2.5 Torr, "
#              "Table S5), and it reads Z_K = -7.03 (coherent, bimodal "
#              "Vy) where BK-preCLOCK at a nominal 5 V guard reads "
#              "Boltzmann. Do not treat it as the mild condition "
#              "(lab record, task 09; lab note clock-si-calibrations sec 2). "
#              "RETIRED by task 23 (2026-08-20): Matt could not "
#              "reconstruct this file's guard/wave/pressure condition "
#              "from memory or lab records with usable fidelity. "
#              "Condition is unrecoverable -- do not use this file as "
#              "a calibration point or sweep member. It stays "
#              "registered only for continuity (T_rs, Z_K as an "
#              "internal check), superseded going forward by the "
#              "documented sweep task 23 is generating."),
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# The task 23 generated guard-voltage sweep: data-project/ubq-6plus/.
#
# Eight 6+ ubiquitin trajectories from fresh SIMION 8.1 runs on the lab's
# `Ubiquitin_CLOCK` workbench, flown 2026-08-20 by
# the task 23 generation scripts (lab record). One axis: guard
# potential. Everything else is fixed and *recorded* rather than inferred --
# which is the whole point of the task, after tasks 19/20 were retired because
# the legacy data-sample files' conditions could not be reconstructed.
#
# Provenance: data-project/ubq-6plus/{conditions.csv, workbench.md, sim/,
# scripts/} are in git; the exports and potential arrays are not (see
# data-project/README.md).
#
# Three facts that bear on every use of these files:
#
# 1. **Each file is a whole CLOCK sequence, and NOT on the legacy timings.**
#    T_CLOCK_SWEEP below is (6300, 9500) us of a 15800 us flight, against the
#    data-sample files' (3600, 6800) of 10400. Same standard.lua ramp logic,
#    different rise/settle settings: the CLOCK branch opens only after the
#    TW-bias ramp (2000 us), the settle (1000) and the guard ramp (100) have
#    all completed. Segment before fitting; confirmed empirically as well as
#    from the LUA (workbench.md "Ramp structure and the CLOCK plateau").
# 2. **The 5 V file is a single condition** even though it was flown through
#    the same ramp logic, because _guard_init is also 5 V and this set's
#    _tw_amp_bias_act is 0.0 (= _tw_amp_bias_init), so nothing actually
#    changes. It is the sweep's own control.
# 3. **The bath is 298.15 K in these runs, not pyrometer.T_GAS = 298.0.**
#    standard.lua sets _temperature_k = 298.15. The 0.15 K difference is below
#    everything task 23 measures but is not zero on a project that argues about
#    1 K systematics, and it is a real (small) mismatch between the simulation
#    and the analysis constant rather than a rounding choice.
#
# Measured on the CLOCK plateau at benchmark.METRIC_SETTINGS
# (lab record, task 23 results.json), on the files as first recorded:
# post-collision records, re-recorded pre-collision 2026-10-10 (lab record,
# task 127), so T_cm here sits below the files of record by the
# post-collision term:
#
#   guard   T_rs     T_cm       Z_K     dT_coll   excess_K   verdict
#      5    369.6     365.2     -4.7     -0.46    -0.0036    coherent
#     10    395.7     387.7    -12.9     -0.88    -0.0072    coherent
#     15    423.8     412.0    -13.7     -1.20    -0.0097    coherent
#     20    454.7     437.7    -17.8     -1.78    -0.0138    coherent
#     25    487.9     464.0    -29.9     -2.45    -0.0184    coherent
#     30    523.0     491.6    -35.2     -3.21    -0.0233    coherent
#     35    564.5     523.5    -56.3     -3.98    -0.0286    coherent
#     40    612.7     559.6    -65.4     -5.13    -0.0346    coherent
#
# Every condition is coherent (tail-deficient) and monotone in guard potential.
# The 40 V end reaches Z_K = -65.4, i.e. **past the synthetic coherent-1.0
# extreme (-27.5)** and 3x the previous strongest real case (UBQ-CLOCK, -20.4).
# The pre/post holds are all guard = 5 V: 16 independent segments give
# T_rs = 370.00 +/- 0.37 K against CLOCK Table S3's published 369.6 K at these
# exact conditions (post-collision records, like the published fit; 370.29 +/-
# 0.33 K on the pre-collision files of record, lab record, task 141), and they
# measure the metric's own reproducibility on real
# data -- Z_K sd/mean 16.6 %, dT_coll 14.6 %, excess_K 10.7 %, but T_rs and
# T_cm only 0.1 % (corroborating task 14 finding 4 on independent pools).
# ---------------------------------------------------------------------------

T_CLOCK_SWEEP = (6300.0, 9500.0)
T_PRE_SWEEP = (0.0, 6200.0)
T_POST_SWEEP = (9600.0, 15800.0)
UBQ_SWEEP_GUARDS = (5, 10, 15, 20, 25, 30, 35, 40)

# ---------------------------------------------------------------------------
# The bk-2plus sweep. Same standard.lua, same ramp *timings* -- and a
# **different segment structure**, which is the trap.
#
# ubq-6plus sets _tw_amp_bias_act = 0.0 = _tw_amp_bias_init, so its four
# TW-bias phases are voltage no-ops and the whole flight has only two
# conditions (guard 5, guard _guard_act). bk-2plus sets it to **10.0**, so the
# TW-bias ramps are real and the flight has *three* distinct steady states, not
# two:
#
#   0    - 3200   guard 5,  TW bias 0     T_PRE_BK      (== the post hold)
#   3200 - 5200   TW-bias ramp 0 -> 10
#   5200 - 6200   guard 5,  TW bias 10    T_BIAS_BK     (unique to this set)
#   6200 - 6300   guard ramp 5 -> G
#   6300 - 9500   guard G,  TW bias 10    T_CLOCK_BK    the activated plateau
#   9500 - 9600   guard ramp G -> 5
#   9600 -10600   guard 5,  TW bias 10    T_BIAS2_BK    (repeat of T_BIAS_BK)
#  10600 -12600   TW-bias ramp 10 -> 0
#  12600 -15800   guard 5,  TW bias 0     T_POST_BK     (repeat of T_PRE_BK)
#
# **Do not use T_PRE_SWEEP on this set**: (0, 6200) spans the bias-0 hold, the
# bias ramp and the bias-10 hold, i.e. it pools two conditions and a ramp.
# That is the same class of mistake as applying T_CLOCK to the generated sweep.
# The nonzero bias is also why this set reaches past the published ~40 V guard
# ceiling (workbench.md, "the additional bias relative to 2026-Wageman").
# ---------------------------------------------------------------------------

T_PRE_BK = (0.0, 3200.0)
T_BIAS_BK = (5200.0, 6200.0)
T_CLOCK_BK = (6300.0, 9500.0)
T_BIAS2_BK = (9600.0, 10600.0)
T_POST_BK = (12600.0, 15800.0)
BK_SWEEP_GUARDS = (5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70)

# Task 31's dense arm: every 1 V from 30 to 55 V that the 5 V-step sweep above
# does not already cover, generated 2026-08-21 with the same simrun.py batch
# machinery (identical workbench, adjustables and CLOCK window -- only
# _guard_act differs). Kept as a separate tuple so pyrometer.benchmark's
# BK-sweep case loop (keyed on BK_SWEEP_GUARDS) is unaffected: the dense
# conditions are registered datasets but not benchmark cases (task 31's
# results.json is their interface).
BK_DENSE_GUARDS = tuple(g for g in range(30, 56) if g not in BK_SWEEP_GUARDS)

# Conditions added to the set after its 34-condition guard axis was gated and
# measured for the tier-3 store (lab record, task 70), kept apart so that
# `BK_SWEEP_GUARDS + BK_DENSE_GUARDS` keeps meaning that axis. 27 V is the one
# guard potential of the first clockwork CLOCK campaign that neither ladder
# covers (lab record, task 116); 23, 24, 26, 28 and 29 V complete the
# definitive campaign's 1 V grid over 23-53 V (lab record, task 121). Same
# generator, adjustables and window.
# Registered datasets, not benchmark cases, and outside the store: a tier-3
# correction for one of these travels as a sidecar (`sc.load_correction`).
BK_EXTRA_GUARDS = (23, 24, 26, 27, 28, 29)

_UBQ_SWEEP_STEM = ("clock_6.3mm_spacing_12.6UBQ6_15Vamptw_0.0Vamptwoff_"
                   "3.0Torr_{}Vgact_120Vrfampact_943kHzrfact_180degact")

_UBQ_SWEEP_NOTE = (
    "ubiquitin 6+, TW-SLIM stationary wave, 15 Vpp / 3.0 Torr / RF 120 Vpp "
    "943 kHz, phase 0 deg (see below), CCS 12.6 nm^2, N2 at 298.15 K, one ion, "
    "one row per HS1 "
    "collision (no decimation -- confirmed against the predicted collision "
    "rate, not just from _mark_collisions). Task 23's generated sweep; the "
    "guard potential is the only axis. **A whole CLOCK sequence: guard 5 V "
    "over 0-6200 us, {{guard}} V over 6300-9500, 5 V again over 9600-15800, "
    "splat at 15800.** NOT the legacy (3600, 6800)/10400 window -- use "
    "data.T_CLOCK_SWEEP / T_PRE_SWEEP / T_POST_SWEEP. Conditions table: "
    "data-project/ubq-6plus/conditions.csv; workbench facts and the ramp "
    "derivation: data-project/ubq-6plus/workbench.md. **RF phase is 0 deg, not "
    "the 180 the batch notebook asks for**: standard.lua reads _rf_amplitude, "
    "_rf_frequency_hz and _rf_phase_angle_deg, while the notebook overrides the "
    "_act variants of all three, which are declared but never read. Amplitude "
    "and frequency are unaffected (the _act values equal the defaults); the "
    "phase override is inert, so the applied phase is the default 0. No "
    "statistic depends on it -- it is a time origin for a stationary drive, "
    "and the plateau is 6300 us into the flight.")

DATASETS.update({
    d.key: d for d in [
        Dataset("UBQ-sweep {}Vgact".format(g),
                "ubq-6plus/trajectories/" + _UBQ_SWEEP_STEM.format(g) + ".parquet",
                m_da=8600.0, natoms=1237, charge=6, ccs_A2=1260.0,
                root="data-project", geometry="stock",
                note=_UBQ_SWEEP_NOTE.format(guard=g)
                     + (" This is the sweep's control: _guard_act equals "
                        "_guard_init, and this set's TW-bias offset is 0.0, so "
                        "nothing changes across the ramps and the file is one "
                        "condition throughout."
                        if g == 5 else ""))
        for g in UBQ_SWEEP_GUARDS
    ]
})

_BK_SWEEP_STEM = ("clock_6.3mm_spacing_3.44BK2_15Vamptw_10.0Vamptwoff_"
                  "3.0Torr_{}Vgact_120Vrfampact_943kHzrf_180degact")

_BK_SWEEP_NOTE = (
    "bradykinin 2+, TW-SLIM stationary wave, 15 Vpp / 3.0 Torr / RF 120 Vpp "
    "943 kHz (applied phase 0 deg, not the notebook's nominal 180 -- see the "
    "UBQ-sweep note and workbench.md), CCS 3.44 nm^2, N2 at 298.15 K, one ion, "
    "one row per HS1 collision. Task 23's second generated sweep, on the lab's "
    "**improved, unpublished** CLOCK implementation: its traveling-wave bias "
    "offset is 10.0 V rather than 0, which is what lets it reach guard "
    "potentials past the published ~40 V ceiling (this sweep runs to 70 V). "
    "**A whole activation sequence with THREE steady states, not two** -- "
    "guard 5 V / bias 0 over 0-3200 us, bias ramp, guard 5 V / bias 10 over "
    "5200-6200, guard ramp, {{guard}} V / bias 10 over 6300-9500, then back "
    "down symmetrically; splat at 15800. Use data.T_PRE_BK / T_BIAS_BK / "
    "T_CLOCK_BK / T_BIAS2_BK / T_POST_BK. **T_PRE_SWEEP is wrong here** -- it "
    "would pool the bias-0 hold, the bias ramp and the bias-10 hold. "
    "Conditions table: data-project/bk-2plus/conditions.csv; workbench facts: "
    "data-project/bk-2plus/workbench.md.")

# Measured on the CLOCK plateau at benchmark.METRIC_SETTINGS
# (lab record, task 23 results-bk.json and
# estimators-bk.json), on the files as first recorded: post-collision records,
# re-recorded pre-collision 2026-10-10 (lab record, task 127), so T_cm and
# T_u here sit below the files of record by the post-collision term:
#
#   guard  T_rs   T_cm       T_u    Z_K   dT_coll  sig_u/sig_B  verdict
#      5   388.0   380.5   379.4   +0.0   +0.19      1.009      boltzmann
#     10   456.0   437.1   434.3   -4.6   +0.00      1.007      coherent
#     15   518.7   486.3   481.2   -7.4   -1.55      1.009      coherent
#     20   583.4   536.0   530.0  -14.3   -2.22      0.990      coherent
#     25   646.3   582.8   574.3  -19.5   -2.20      0.993      coherent
#     30   718.8   635.4   623.3  -29.0   -3.55      1.001      coherent
#     35   793.8   688.3   677.4  -31.6   -4.83      0.995      coherent
#     40   862.3   736.3   721.4  -50.4   -6.98      0.993      coherent
#     45   945.4   793.4   774.8  -37.6   -7.63      0.991      coherent
#     50  1027.3   850.3   832.3  -54.7  -10.33      0.995      coherent
#     55  1100.9   900.5   879.3  -53.4  -12.46      0.997      coherent
#     60  1203.2   968.5   943.3  -70.3  -16.12      0.986      coherent
#     65  1298.7  1031.6  1005.9  -49.8  -17.34      0.983      coherent
#     70  1420.8  1113.5  1085.6  -72.9  -24.99      1.004      coherent
#
# Three things this set contributes that ubq-6plus cannot:
#
#  1. **Real Boltzmann conditions.** The 5 V plateau reads Z_K = +0.0, and the
#     28 bias-10 hold windows across the sweep read Z_K = -0.08 +/- 0.73. Every
#     other real condition in this project is coherent-type, so this is also the
#     first check that metric's noise floor is calibrated on *real* data: a true
#     null should read 0 +/- 1, and it does (slightly conservative).
#  2. **A coherence onset rather than always-on coherence.** bimodality(Vy) is
#     0.92 up to 20 V guard and reaches 3.35 at 70 V, where ubq-6plus is already
#     2.93 at 5 V -- task 15 finding 4's omega/nu_drag mechanism (nu_drag ~
#     m_g/m_i, so this ion's is ~8x ubiquitin's) seen as a threshold in guard
#     potential rather than as a two-point mass ordering.
#  3. **Reach.** T_rs to 1421 K and dT_coll to -25.0 K. The pipe-weighting bias
#     T_rs - T_cm climbs monotonically to **+307 K** here, the largest in the
#     project by a wide margin -- on these post-collision records and the default
#     2000 m/s fit grid; on the pre-collision file of record and high=4000 it is
#     +319 K (lab record, task 141). The pseudo-atom fit is still safely inside its
#     range at the top: the highest per-ion internal temperature in any ensemble
#     is 1342 K against the 1463 K cap of the April 2025 fit this was measured
#     on (physics._N2_PA_TCAP_2025), with 0.000 % of the ensemble at or above
#     it. The published fit's cap never binds (lab record, task 241).
DATASETS.update({
    d.key: d for d in [
        Dataset("BK-sweep {}Vgact".format(g),
                "bk-2plus/trajectories/" + _BK_SWEEP_STEM.format(g) + ".parquet",
                m_da=1060.0, natoms=150, charge=2, ccs_A2=344.0,
                root="data-project", geometry="stock",
                note=_BK_SWEEP_NOTE.format(guard=g)
                     + ("" if g not in BK_DENSE_GUARDS else
                        " Task 31 dense-arm condition (1 V steps over "
                        "30-55 V for the survival-yield thermokinetics "
                        "figure); same generator and window as the 5 V-step "
                        "sweep, registered dataset but not a benchmark case.")
                     + ("" if g not in BK_EXTRA_GUARDS else
                        " Added after the 34-condition axis of record "
                        "(BK_EXTRA_GUARDS): the clockwork CLOCK campaign's "
                        "guard potential that neither ladder covers; same "
                        "generator and window, registered dataset but not a "
                        "benchmark case and not in the tier-3 store."))
        for g in sorted(BK_SWEEP_GUARDS + BK_DENSE_GUARDS + BK_EXTRA_GUARDS)
    ]
})


# ---------------------------------------------------------------------------
# Task 36: the charge-state arm. 1+ bradykinin at CLOCK Table S4's exact
# published conditions (10 Vpp, 2.5 Torr, guard 1-40 V) -- the one instrument
# axis this project had never varied, both prior sets being fixed-charge.
#
# sim/ is byte-identical to bk-2plus/ (mass, charge and CCS are runtime
# parameters, no geometry or LUA edit needed); pa/ is hardlinked from
# bk-2plus/pa/ rather than re-refined, since the fast-adjust potential arrays
# depend only on standard.GEM's geometry. tw_offset = 0.0 here (Table S4
# predates the improved implementation's bias), so this set's segment
# structure is ubq-6plus-like (pre/clock/post, T_PRE_SWEEP/T_CLOCK_SWEEP/
# T_POST_SWEEP -- reused directly, not a new pair of constants) rather than
# bk-2plus-like. See data-project/bk-1plus/workbench.md.
#
# CCS: 314.6 A^2 (3.146 nm^2), literature N2 CCS for 1+ bradykinin, DOI
# 10.1039/C8SC04396E (Matt, 2026-08-23) -- a generation input (sets
# _sigma_m2, hence nu_drag), not inherited from the legacy "BK 25Vguard"
# registry entry's provisional 245 A^2 guess.
# ---------------------------------------------------------------------------

BK1_SWEEP_GUARDS = (1, 2, 3, 4, 5, 10, 15, 20, 25, 30, 35, 40)

_BK1_SWEEP_STEM = ("clock_6.3mm_spacing_3.146BK1_10Vamptw_0.0Vamptwoff_"
                   "2.5Torr_{}Vgact_120Vrfampact_943kHzrf_180degact")

_BK1_SWEEP_NOTE = (
    "bradykinin 1+, TW-SLIM stationary wave, 10 Vpp / 2.5 Torr / RF 120 Vpp "
    "943 kHz (applied phase 0 deg -- see the UBQ-sweep/BK-sweep notes), CCS "
    "3.146 nm^2 (314.6 A^2, DOI 10.1039/C8SC04396E), N2 at 298.15 K, one ion, "
    "one row per HS1 collision. Task 36's charge-state arm, at CLOCK Table "
    "S4's exact published conditions. tw_offset = 0.0 -- unlike bk-2plus, "
    "the TW-bias ramps here are voltage no-ops, so this is a **whole CLOCK "
    "sequence with the ubq-6plus segment structure** (two conditions, three "
    "windows): guard 5 V over 0-6200 us, {{guard}} V over 6300-9500, 5 V "
    "again over 9600-15800; splat at 15800. Use data.T_PRE_SWEEP / "
    "T_CLOCK_SWEEP / T_POST_SWEEP -- not T_PRE_BK/T_CLOCK_BK/etc, which are "
    "bk-2plus's five-window structure for its nonzero TW bias. Conditions "
    "table: data-project/bk-1plus/conditions.csv; workbench facts: "
    "data-project/bk-1plus/workbench.md.")

DATASETS.update({
    d.key: d for d in [
        Dataset("BK1-sweep {}Vgact".format(g),
                "bk-1plus/trajectories/" + _BK1_SWEEP_STEM.format(g) + ".parquet",
                m_da=1060.56, natoms=150, charge=1, ccs_A2=314.6,
                root="data-project", geometry="stock",
                note=_BK1_SWEEP_NOTE.format(guard=g)
                     + (" This is the sweep's control: _guard_act equals "
                        "_guard_init and this set's TW-bias offset is 0.0, "
                        "so nothing changes across the ramps and the file "
                        "is one condition throughout." if g == 5 else ""))
        for g in BK1_SWEEP_GUARDS
    ]
})

# The matched-CCS control (task 36 step 8d): 1+ charge flown at bk-2plus's
# CCS (3.44 nm^2, not the literature 1+ value above) at one guard, 25 V, to
# separate q from sigma -- in the physical 1+ condition the two move together,
# so without this run any difference from the 2+ arm has two candidate causes.
DATASETS.update({
    "BK1-ctrl 25Vgact": Dataset(
        "BK1-ctrl 25Vgact",
        "bk-1plus/trajectories/clock_6.3mm_spacing_3.44BK1_10Vamptw_"
        "0.0Vamptwoff_2.5Torr_25Vgact_120Vrfampact_943kHzrf_180degact.parquet",
        m_da=1060.56, natoms=150, charge=1, ccs_A2=344.0,
        root="data-project", geometry="stock",
        note="Matched-CCS control for task 36: 1+ bradykinin flown at "
             "bk-2plus's CCS (3.44 nm^2) instead of the literature 1+ value "
             "(3.146 nm^2, BK1-sweep's CCS), same guard (25 V), pressure "
             "(2.5 Torr) and tw_offset (0.0) as BK1-sweep 25Vgact. Isolates "
             "the effect of charge q from cross-section sigma. Same "
             "segment structure as BK1-sweep (T_PRE_SWEEP/T_CLOCK_SWEEP/"
             "T_POST_SWEEP).")
})


# ---------------------------------------------------------------------------
# Task 38: 1+ bradykinin on bk-2plus's conditions (the improved, unpublished
# CLOCK implementation) -- data-project/bk-1plus-twbias-10/. The condition
# Addison Roush's 1+ survival-yield experiments actually need: bk-1plus is 1+
# on the *published* implementation, bk-2plus is the improved implementation
# on 2+, and no prior set combines them.
#
# sim/ is byte-identical to bk-2plus/sim/ (copied wholesale) and pa/ is
# hardlinked from bk-2plus/pa/, for the same reason as bk-1plus's: mass,
# charge and CCS are runtime parameters, and the fast-adjust potential arrays
# depend only on standard.GEM's geometry. tw_offset = 10.0 here (like
# bk-2plus, unlike bk-1plus's 0.0), so this set's segment structure is
# **bk-2plus's five-window structure** (T_PRE_BK/T_BIAS_BK/T_CLOCK_BK/
# T_BIAS2_BK/T_POST_BK), not bk-1plus's three-window one. See
# data-project/bk-1plus-twbias-10/workbench.md.
#
# **Stability ceiling measured at 50 V, not "above 55 V" as pre-registered.**
# Walking 5 V steps from 5 to 100 V: 5-50 V all flew the full 15800 us span;
# every one of 55, 60, 65, 70, 75, 80, 85, 90, 95, 100 V board-struck within
# 0-720 us of the CLOCK plateau opening (splat 6270-7020 us; Z drifting
# smoothly to -3.14 to -3.15 mm against the 3.150 mm board face at |z| --
# task 36's bk-1plus signature, not a discrete collision kick). 55 V was
# re-flown once with an independent collision-RNG draw and struck again
# (task 36's 2/2 standard), so this is a real ceiling, not a rare stochastic
# tail event. The nonzero TW bias and the higher pressure (3.0 vs bk-1plus's
# 2.5 Torr) moved the published implementation's 40 V ceiling up to 50 V --
# they did not remove it, and 1+'s weaker confinement (half the guard's
# electric force at the same voltage) keeps this set's ceiling well below
# bk-2plus's clean run to 70 V on the same hardware.
# ---------------------------------------------------------------------------

BK1TW10_SWEEP_GUARDS = (5, 10, 15, 20, 25, 30, 35, 40, 45, 50)

# Registered for the record (task 36 precedent with BK1-sweep 40Vgact) but
# NOT part of BK1TW10_SWEEP_GUARDS and not promoted to pyrometer.benchmark --
# every one is a truncated, still-accelerating transient, not a converged
# condition. estimators.py's "not_run" list skips these out loud.
BK1TW10_TRUNC_GUARDS = (55, 60, 65, 70, 75, 80, 85, 90, 95, 100)

_BK1TW10_STEM = ("clock_6.3mm_spacing_3.146BK1_15Vamptw_10.0Vamptwoff_"
                 "3.0Torr_{}Vgact_120Vrfampact_943kHzrf_180degact")

_BK1TW10_NOTE = (
    "bradykinin 1+, TW-SLIM stationary wave, 15 Vpp / 3.0 Torr / RF 120 Vpp "
    "943 kHz (applied phase 0 deg -- see the UBQ-sweep/BK-sweep notes), CCS "
    "3.146 nm^2 (314.6 A^2, DOI 10.1039/C8SC04396E), N2 at 298.15 K, one ion, "
    "one row per HS1 collision. Task 38: 1+ bradykinin on bk-2plus's "
    "conditions (the improved CLOCK implementation), for Addison Roush's 1+ "
    "survival-yield experiments. tw_offset = 10.0 -- like bk-2plus, unlike "
    "bk-1plus's 0.0 -- so this is a **whole activation sequence with THREE "
    "steady states, not two**: guard 5 V / bias 0 over 0-3200 us, bias ramp, "
    "guard 5 V / bias 10 over 5200-6200, guard ramp, {{guard}} V / bias 10 "
    "over 6300-9500, then back down symmetrically; splat at 15800. Use "
    "data.T_PRE_BK / T_BIAS_BK / T_CLOCK_BK / T_BIAS2_BK / T_POST_BK -- "
    "**T_PRE_SWEEP/T_CLOCK_SWEEP/T_POST_SWEEP are wrong here**, the same "
    "class of mistake as applying either to bk-1plus. Conditions table: "
    "data-project/bk-1plus-twbias-10/conditions.csv; workbench facts: "
    "data-project/bk-1plus-twbias-10/workbench.md.")

_BK1TW10_TRUNC_NOTE = (
    " **Truncated: the ion strikes the board within 0-720 us of the CLOCK "
    "plateau opening** (Z -> -3.14 to -3.15 mm against the 3.150 mm board "
    "face); a still-accelerating transient, not a converged condition. "
    "Registered for the record, excluded from pyrometer.benchmark.CASES "
    "(task 38, mirroring task 36's BK1-sweep 40Vgact).")

DATASETS.update({
    d.key: d for d in [
        Dataset("BK1TW10-sweep {}Vgact".format(g),
                "bk-1plus-twbias-10/trajectories/"
                + _BK1TW10_STEM.format(g) + ".parquet",
                m_da=1060.56, natoms=150, charge=1, ccs_A2=314.6,
                root="data-project", geometry="stock",
                note=_BK1TW10_NOTE.format(guard=g)
                     + (_BK1TW10_TRUNC_NOTE if g in BK1TW10_TRUNC_GUARDS
                        else ""))
        for g in sorted(BK1TW10_SWEEP_GUARDS + BK1TW10_TRUNC_GUARDS)
    ]
})


# ---------------------------------------------------------------------------
# Task 35: the gated-guard set, data-project/bk-2plus-gated/.
#
# The first conditions in this project designed to sit on the **mixture /
# tail-heavy** branch of the regime map. Task 27 measured that no *stationary*
# TW-SLIM trap condition can reach it (all 22 real plateaus read Q_het <= 0.011
# at tau_int and ~0 at dwell windows the internal energy can follow), and named
# the route that does: square-wave the guard during the CLOCK hold between two
# **measured stationary anchors of bk-2plus** -- 5 V and G -- at a period P with
# tau_int (0.9 us) << P << the 3200 us hold.
#
# Everything except the gate is bk-2plus's exactly, because bk-2plus's measured
# plateaus *are* the two levels: 15 Vpp, 3.0 Torr, TW bias 10.0 V, CCS
# 3.44 nm^2, RF 120 Vpp / 943 kHz (applied phase 0). `sim/standard.lua` differs
# from bk-2plus's in three hunks and nothing else (three new adjustables, a
# `gate_guard()` trapezoid, and `adj_elect9 = gate_guard(...)` in the CLOCK-Hold
# branch) -- `_guard_rise_time` deliberately stays at 100 us, so the segment
# windows here are **bk-2plus's, unchanged**: T_PRE_BK / T_BIAS_BK /
# T_CLOCK_BK / T_BIAS2_BK / T_POST_BK. See data-project/bk-2plus-gated/
# workbench.md and the task 35 gate-generation script (lab record).
#
# **Do not segment T_CLOCK_BK on these files.** On every other file in the
# project, pooling two conditions is the task 08 mistake and `detect_pooling`
# is the guard against it. Here the mixture *is* the object: the gate cycles
# 16 times inside the CLOCK duration, so no experiment integrating over it
# (which dissociation does) can decompose the levels, and the duty-weighted mixture
# P(u) is the only correct description of what governs the kinetics. Task 27's
# operational distinction: artefact-mixture = segmentable faster than the
# observable; physical mixture = not. `detect_pooling` will correctly flag
# these files -- note it, do not window it away. Phase-fold instead
# ((tof - 6300) mod P), which recovers the two stationary levels.
# ---------------------------------------------------------------------------

# (high level V, gate period us, edge us). The low level is 5 V = _guard_init
# in every one. The first three are task 27's pre-registered gates; the last
# three are the period ladder at the 5<->40 gate, which brackets tau_int:
# P/2 = 0.5 / 10 / 400 us against tau_int = 0.9 us.
BK_GATES = ((20, 200.0, 10.0), (40, 200.0, 10.0), (70, 200.0, 10.0),
            (40, 1.0, 0.05), (40, 20.0, 1.0), (40, 800.0, 40.0))
BK_GATE_LO_V = 5

_BKG_STEM = ("clock_6.3mm_spacing_3.44BK2_15Vamptw_10.0Vamptwoff_3.0Torr_"
             "5to{hi}Vgact_120Vrfampact_943kHzrf_180degact_"
             "gate{p:g}us_50pct_{e:g}usedge")


def bk_gate_key(hi, period):
    """Registry key for one gated condition."""
    return "BK-gate 5to{}V P{:g}".format(hi, period)


_BKG_NOTE = (
    "bradykinin 2+, TW-SLIM stationary wave, **guard duty-cycled during the "
    "CLOCK duration** between 5 V and {hi} V at 50/50 duty, period {p:g} us with "
    "{e:g} us linear edges (90 % of each half-period flat, {n:g} whole cycles "
    "in the 3200 us CLOCK duration). All other conditions are bk-2plus's: 15 Vpp / "
    "3.0 Torr / TW bias 10.0 V / RF 120 Vpp 943 kHz (applied phase 0 deg) / "
    "CCS 3.44 nm^2, N2 at 298.15 K, one ion, one row per HS1 collision. Task "
    "35, executing task 27's plan. **Segment structure is bk-2plus's exactly** "
    "-- T_PRE_BK / T_BIAS_BK / T_CLOCK_BK / T_BIAS2_BK / T_POST_BK -- because "
    "_guard_rise_time was left at 100 us and only the CLOCK plateau's interior "
    "was changed. The two gate levels are bk-2plus's own measured stationary "
    "plateaus at guard 5 V and guard {hi} V, which is what makes this a "
    "composition of anchors rather than a new condition. **Do not sub-segment "
    "the CLOCK window**: the mixture is the object (see the block comment above), and "
    "metric.detect_pooling flags these files correctly rather than wrongly. "
    "Phase-fold with (tof - 6300) mod {p:g} to recover the levels. Conditions "
    "table: data-project/bk-2plus-gated/conditions.csv; workbench facts and "
    "the LUA diff: data-project/bk-2plus-gated/workbench.md.")

DATASETS.update({
    bk_gate_key(hi, p): Dataset(
        bk_gate_key(hi, p),
        "bk-2plus-gated/trajectories/"
        + _BKG_STEM.format(hi=hi, p=p, e=e) + ".parquet",
        m_da=1060.0, natoms=150, charge=2, ccs_A2=344.0,
        root="data-project", geometry="stock",
        note=_BKG_NOTE.format(hi=hi, p=p, e=e, n=3200.0 / p))
    for hi, p, e in BK_GATES
})


# ---------------------------------------------------------------------------
# The record re-flown on the hold region (lab record, task 171; adopted
# 2026-11-30): data-project/bk-2plus-hold/ and ubq-6plus-hold/, trajectory-only
# sets whose arrays and program are hold-region-half-cell's. Every flight is
# at region 5's rotation 0, in its tandem well, with the neighbours' waves
# travelling; for the 5-70 V axis and ubiquitin that well is a modelling
# choice. Each file is one realization and carries a time-stream companion.
#
# The keys carry the geometry (`-hold `) and the realization (` r<k>`), because
# a condition here may have two. Everything else is the stock sets' condition:
# bk-2plus's five segments at TW bias 10, ubq-6plus's three at TW bias 0, the
# record's 15 800 us timing. A hold row is read in a table of hold rows only.
BK_HOLD_NEW_GUARDS = (6, 7, 8, 9, 11, 12, 13, 14, 16, 17, 18, 19, 21, 22)
BK_HOLD_GUARDS = tuple(sorted(BK_SWEEP_GUARDS + BK_DENSE_GUARDS + BK_EXTRA_GUARDS
                              + BK_HOLD_NEW_GUARDS))
# The kinetics ladder, flown twice (realizations 0 and 1).
BK_HOLD_LADDER = (20,) + tuple(range(23, 47))
# The low-guard kinetics rungs below the ladder, flown a second time (lab record,
# task 201): realization 1 at the guards a later tandem day measured rates at.
BK_HOLD_LOW_R1 = (10, 15, 16, 17, 18, 19)
UBQ_HOLD_GUARDS = UBQ_SWEEP_GUARDS


def hold_key(ion, guard, rep=0):
    """Registry key for one hold-region flight: `hold_key("BK", 35, 1)`."""
    return "{}-hold {}Vgact r{}".format(ion, guard, rep)


_HOLD_NOTE = (
    "{ion}, {cond} **flown on the hold region** (hold-region-half-cell: region "
    "5 of SLIMPHONY's boards with both junctions), at region 5's rotation 0, "
    "in its tandem well (y = 27.131 mm), neighbours travelling; realization "
    "{rep}. Read region 5's lateral axis as x: the guard-confinement axis is "
    "vx here, not vy. {segments} The file's own condition.set names the "
    "geometry; {extra}Conditions table and corrections to the embedded "
    "blocks: data-project/{dset}/conditions.csv and workbench.md.")

DATASETS.update({
    hold_key("BK", g, r): Dataset(
        hold_key("BK", g, r),
        "bk-2plus-hold/trajectories/bk-g{:02d}-r{}.parquet".format(g, r),
        m_da=1060.0, natoms=150, charge=2, ccs_A2=344.0,
        root="data-project", geometry="hold",
        note=_HOLD_NOTE.format(
            ion="bradykinin 2+", rep=r, dset="bk-2plus-hold",
            cond="bk-2plus's conditions (15 Vpp, TW bias 10.0 V, 3.0 Torr, "
                 "RF 120 Vpp 943 kHz, CCS 3.44 nm^2), guard {} V,".format(g),
            segments="Segments are bk-2plus's: T_PRE_BK / T_BIAS_BK / "
                     "T_CLOCK_BK / T_BIAS2_BK / T_POST_BK.",
            extra=("" if g not in BK_HOLD_NEW_GUARDS else
                   "a guard the stock axis does not have. ")))
    for g in BK_HOLD_GUARDS
    for r in ((0, 1) if g in BK_HOLD_LADDER + BK_HOLD_LOW_R1 else (0,))
})
DATASETS.update({
    hold_key("UBQ", g): Dataset(
        hold_key("UBQ", g),
        "ubq-6plus-hold/trajectories/ubq-g{:02d}-r0.parquet".format(g),
        m_da=8600.0, natoms=1237, charge=6, ccs_A2=1260.0,
        root="data-project", geometry="hold",
        note=_HOLD_NOTE.format(
            ion="ubiquitin 6+", rep=0, dset="ubq-6plus-hold",
            cond="ubq-6plus's conditions (15 Vpp, TW bias 0, 3.0 Torr, RF "
                 "120 Vpp 943 kHz, CCS 12.6 nm^2), guard {} V,".format(g),
            segments="Segments are ubq-6plus's: T_PRE_SWEEP / T_CLOCK_SWEEP / "
                     "T_POST_SWEEP.",
            extra="its embedded workbench.tw_bias_offset_V reads 10.0 from the "
                  "2+ base block, but the flight ran at bias 0. "))
    for g in UBQ_HOLD_GUARDS
})


# ---------------------------------------------------------------------------
# The gated conditions on the hold region (lab record, task 191):
# data-project/bk-2plus-hold-gated/, a trajectory set whose arrays are
# hold-region-half-cell's and whose program is that set's program with the
# gate of BK_GATES ported into its hold branch (a program variant of the
# geometry of record; with gating off it reproduces a bk-2plus-hold flight).
# The six conditions are BK_GATES, one realization each, at the hold set's
# state: rotation 0, the tandem well, the neighbours travelling, bk-2plus's
# segments. Never in a table with the stock gated rows, and never mixed into
# bk-2plus-hold: the gate is a different condition, not a realization of one.
# Phase-fold with (tof - 6300) mod P, as on the stock gated set.
def hold_gate_key(hi, period, rep=0):
    """Registry key for one gated flight on the hold region."""
    return "BK-hold-gate 5to{}V P{:g} r{}".format(hi, period, rep)


DATASETS.update({
    hold_gate_key(hi, p): Dataset(
        hold_gate_key(hi, p),
        "bk-2plus-hold-gated/trajectories/bk-gate5to{}-p{:g}-r0.parquet".format(hi, p),
        m_da=1060.0, natoms=150, charge=2, ccs_A2=344.0,
        root="data-project", geometry="hold",
        note=_HOLD_NOTE.format(
            ion="bradykinin 2+", rep=0, dset="bk-2plus-hold-gated",
            cond="bk-2plus's conditions (15 Vpp, TW bias 10.0 V, 3.0 Torr, "
                 "RF 120 Vpp 943 kHz, CCS 3.44 nm^2) with the **guard "
                 "duty-cycled during the CLOCK duration** between 5 V and {} V at "
                 "50/50 duty, period {:g} us, {:g} us linear edges ({:g} "
                 "whole cycles in it),".format(hi, p, e, 3200.0 / p),
            segments="Segments are bk-2plus's: T_PRE_BK / T_BIAS_BK / "
                     "T_CLOCK_BK / T_BIAS2_BK / T_POST_BK; do not sub-segment "
                     "the CLOCK window, phase-fold it.",
            extra="the program is the hold program with the gate ported "
                  "(the set's sim/standard.lua). "))
    for hi, p, e in BK_GATES
})


def dataset(key):
    if key not in DATASETS:
        raise KeyError("unknown dataset {!r}; have {}".format(
            key, list(DATASETS)))
    return DATASETS[key]


# ---------------------------------------------------------------------------
# Trajectory ingestion.
#
# Reads the project's trajectory storage format -- one self-describing Parquet
# file per condition, `pyrometer.traj`. Every fact a reader needs travels in
# the file: the condition, the workbench axis and row semantics, the units, and
# the sha256 of the SIMION text export it was converted from (lab record,
# task 62). The .npz parse cache this function used to keep is gone with the
# text: a plateau-window read off Parquet is faster than loading that cache
# was, so a second, provenance-free copy of every trajectory had nothing left
# to buy.
#
# What is returned is unchanged, and deliberately so: ion velocities in m/s
# (the archived km/s times the documented 1e3), time of flight in
# microseconds, and the SIMION ion number per event row, which task 04's
# per-ion collision rate needs. The convention mirrors
# `iontemperature.relative_speed_distribution.import_trajectory_text`
# (bushgroup/translational-temperature at commit 6b51d4c, the transcription
# source named in physics.relative_speed_fit).
# ---------------------------------------------------------------------------


def _resolve_path(fname, root=None):
    if root is None:
        path = os.path.join(DATA_SAMPLE, "trajectories", fname)
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"data-sample file {fname!r} not found at {path}. "
                f"data-sample/ holds the two legacy trajectories the "
                f"benchmark set needs (flat, under trajectories/, one "
                f"self-describing .parquet per condition -- pyrometer.traj) "
                f"and lives in the private lab repo (pyrometer-lab), resolved "
                f"via $PYROMETER_LAB or the sibling ../pyrometer-lab. They "
                f"are git-ignored even there and must be copied in by hand -- "
                f"see the lab repo's data-sample/README.md and its "
                f"MANIFEST.sha256. A lost copy is rebuilt by re-fetching the "
                f"SIMION text export from the frozen "
                f"bushgroup/translational-temperature checkout and "
                f"re-converting it with traj.from_simion_text; the README "
                f"carries that chain and the hashes both ends of it must "
                f"reproduce (lab record, tasks 61 and 62).")
        return path
    if root == "data-project":
        path = os.path.join(DATA_PROJECT, fname)
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"data-project file {fname!r} not found at {path}. "
                f"data-project/ holds the documented SIMION sweeps (one "
                f"subdirectory per ion set, one self-describing .parquet per "
                f"condition under <set>/trajectories/ -- pyrometer.traj) and "
                f"lives in the private lab repo (pyrometer-lab), resolved via "
                f"$PYROMETER_LAB or the sibling ../pyrometer-lab. The "
                f"trajectories and potential arrays are git-ignored even "
                f"there and must be copied in by hand -- see the lab repo's "
                f"data-project/README.md and each set's MANIFEST.sha256 (lab "
                f"record, tasks 23 and 62).")
        return path
    raise ValueError(f"unknown dataset root {root!r}; have None, "
                     f"'data-project'")


def open_trajectory(path, tof_range=None,
                    consumer="pyrometer.data.open_trajectory"):
    """Load a trajectory file **at a path you have**. -> (v_ion, tof, ion_n).

    Ion velocity vectors in m/s (N,3), time of flight in microseconds, and the
    SIMION ion number per event row -- the project's reading convention, and
    the same triple `load_trajectory` returns.

    This is the entry point for a trajectory that is not in one of the
    project's own trees: your own converted SIMION export, a file a
    collaborator sent you, the worked example under `pyrometer.EXAMPLE_DIR`.
    `load_trajectory` is the registry-facing form of the same operation and
    resolves a key against a known tree; this one takes a file. They are kept
    separate deliberately, so that "I do not have that dataset" and "that path
    does not exist" stay different errors.

    `tof_range=(lo, hi)` reads only the half-open window, skipping row groups
    outside it on their `tof` statistics instead of materialising the whole
    flight. The arrays come back the same either way, and fully materialised.

    **The x1e3 is here.** Velocities are archived in km/s exactly as SIMION
    exported them, with the unit declared per column, and the documented
    conversion to m/s is applied on read (`pyrometer.traj`). Read the file
    yourself with `traj.read` and you get km/s; read it through this function
    and you get m/s, which is what every estimator in the package expects.

    **Collision records only.** Every estimator this triple feeds reads one row
    per collision and de-weights it to the time-weighted pool, so a file whose
    condition block declares `row_is: timestep` is refused with
    `traj.StreamMismatch` before a column is read; a file without `row_is` is
    collision (`traj.ROW_IS_DEFAULT`). `consumer` is the name the refusal
    gives for whoever asked.
    """
    cols = traj.read(path, columns=("vx", "vy", "vz", "tof", "ion_n"),
                     tof_range=tof_range, rows="collision",
                     consumer=consumer)
    v_ion = np.column_stack((cols["vx"], cols["vy"], cols["vz"])) * 1.0e3
    return v_ion, cols["tof"], cols["ion_n"]


def load_trajectory(fname, root=None, tof_range=None,
                    consumer="pyrometer.data.load_trajectory"):
    """Load a trajectory condition from one of the project's own data trees.

    Returns (v_ion, tof, ion_n): ion velocity vectors in m/s (N,3), time of
    flight in microseconds, and the SIMION ion number per event row.
    `root=None` reads from DATA_SAMPLE/trajectories (the two legacy files);
    `root="data-project"` reads from DATA_PROJECT, where `fname` is a path
    relative to it including the ion-set subdirectory
    ("ubq-6plus/trajectories/<file>.parquet"). Both trees live in the private
    lab repo; `open_trajectory` reads a file at an arbitrary path instead.

    `tof_range=(lo, hi)` reads only the half-open window, skipping row groups
    on their `tof` statistics instead of materialising the whole flight. The
    arrays come back the same either way, and fully materialised -- mc.simulate
    gathers by random index. Collision records only, as `open_trajectory`.
    """
    return open_trajectory(_resolve_path(fname, root=root),
                           tof_range=tof_range, consumer=consumer)


@dataclass(frozen=True)
class Flight:
    """Both streams of one SIMION flight, as `open_flight` reads them.

    `collision` is `open_trajectory`'s triple (v_ion m/s (N,3), tof us,
    ion_n). `timestep` is (v_ion m/s (M,3), tof us, ticks), or None when the
    collision file names no companion -- every file of record, so far.
    `ticks` (int64) is each time row's weight: the time average of a
    quantity is `sum(ticks * q) / sum(ticks)`, a plain mean with no
    `physics.time_weights`. `flight_id` is the shared identifier (None
    for a lone collision file that carries none); `paths` the two files;
    `dt_us` the time stream's declared interval (None without one), which
    the chronological replay needs to drive from it
    (`pyrometer.timeseries.chronological_width_report`).

    Every consumer that reads a time-weighted quantity takes `timestep` as its
    `timestep=` argument and reads the time stream when it is not None,
    de-weighting the collision records otherwise, and says which in its
    record's `time_weighted_path` (`physics.TIME_WEIGHTED_PATHS`; lab record, task 138).
    """
    collision: tuple
    timestep: tuple | None
    flight_id: str | None
    paths: tuple
    dt_us: float | None = None


def open_flight(path, tof_range=None, consumer="pyrometer.data.open_flight"):
    """Load both files of a flight **at a path you have**. -> `Flight`.

    `path` may be the collision file or its `row_is: timestep` companion; the
    tie between them is checked first (`traj.pair`), and a named companion
    that is missing, or one whose `flight_id`, `recording_side` or condition
    disagrees, raises `traj.PairMismatch`. A collision file without a
    companion is legal: `Flight.timestep` is None, and a consumer that wants
    the time-weighted pool falls back to de-weighting the collision records and says
    so. `tof_range` applies to both streams. Velocities are m/s on both
    sides, as `open_trajectory`.
    """
    cpath, tpath = traj.pair(path)
    collision = open_trajectory(cpath, tof_range=tof_range, consumer=consumer)
    if tpath is None:
        fid = (traj.metadata(cpath).get("condition") or {}).get("flight_id")
        return Flight(collision, None, fid, (cpath, None))
    cols, doc = traj.read(tpath, columns=("vx", "vy", "vz", "tof", "ticks"),
                          tof_range=tof_range, meta=True, rows="timestep",
                          consumer=consumer)
    v_ion = np.column_stack((cols["vx"], cols["vy"], cols["vz"])) * 1.0e3
    return Flight(collision, (v_ion, cols["tof"], cols["ticks"]),
                  doc["condition"]["flight_id"], (cpath, tpath),
                  float(doc["condition"]["dt_us"]))


def load_flight(fname, root=None, tof_range=None,
                consumer="pyrometer.data.load_flight"):
    """`open_flight` for a condition in one of the project's own trees,
    resolved as `load_trajectory` resolves it."""
    return open_flight(_resolve_path(fname, root=root), tof_range=tof_range,
                       consumer=consumer)


# ---------------------------------------------------------------------------
# Heat capacity.
#
# Provenance: IonSPA hcprofiles2.json class profiles, integrated exactly as
# ionspa/hcprofiles.py buildfunctions() does: U(T) = trapz(dof/Av * hc dT).
# Extracted verbatim from the task 03 exploration (lab record).
# dof = 3N - 6 maps IonSPA's rotational-plus-vibrational energy with a
# vibrational c(T), as IonSPA does (IonSPA erratum IE-19, lab record). The
# `peptide90` and `tunemix622`/`922`/`1522` profiles in the same file have
# no provenance (IE-22); the default is `peptide`.
# ---------------------------------------------------------------------------

class HeatCapacity:
    def __init__(self, natoms, profname="peptide"):
        with open(external.spa_file("hcprofiles2.json")) as f:
            prof = json.load(f)[profname]
        self.natoms = natoms
        self.profname = profname
        self.dof = 3 * natoms - 6
        self.Ts = np.asarray(prof["temperature"], dtype=float)   # K
        self.hcs = np.asarray(prof["hc"], dtype=float)           # J/mol/K per dof
        du = self.dof / AV * 0.5 * (self.hcs[:-1] + self.hcs[1:]) * np.diff(self.Ts)
        self.Us = np.concatenate([[0.0], np.cumsum(du)])         # J per ion
        # fine grids for fast vectorized interp
        self.Tg = np.arange(0.0, 3000.0, 0.5)
        self.Ug = np.interp(self.Tg, self.Ts, self.Us)
        self.Cg = self.dof / AV * np.interp(self.Tg, self.Ts, self.hcs)  # J/K per ion
        self.sig_g = np.sqrt(KB * self.Tg**2 * self.Cg)  # canonical sigma_u(T)

    def UfromT(self, T):
        return np.interp(T, self.Tg, self.Ug)

    def TfromU(self, U):
        return np.interp(U, self.Ug, self.Tg)

    def CfromT(self, T):
        return np.interp(T, self.Tg, self.Cg)

    def sigma_canonical(self, T):
        return np.interp(T, self.Tg, self.sig_g)

    def TfromSigma(self, sig):
        """Invert sigma_u(T) = sqrt(kB T^2 C(T)) -- the width temperature."""
        return np.interp(sig, self.sig_g[1:], self.Tg[1:])
