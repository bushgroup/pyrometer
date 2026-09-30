"""Random-number discipline.

Two requirements drove this, both measured rather than stylistic:

1. **Named streams, explicitly passed.** Tasks 03 and 04 each created a
   module-level `RNG = default_rng(20260818)`. Same seed, so their numbers
   agree -- but only as long as every draw happens in the same order, which
   makes reproducibility depend on import order and on which analysis
   functions were called first. `stream(label)` derives an independent
   generator per named purpose from one master seed, so adding a draw in one
   place cannot shift another place's numbers.

2. **Common random numbers, deliberately.** Task 04 found that differencing
   two estimators (`dT_coll = T_coll_E - T_amb_E`) resolves ~0.3 K only when
   both consume a *shared* gas draw; differencing independent estimates loses
   that resolution. `gas_draw()` makes the shared draw an explicit object that
   several estimators can be handed, rather than an accident of a shared
   global generator.
"""

import hashlib

import numpy as np

from . import KB, MASTER_SEED, MG, T_GAS


def stream(label, seed=MASTER_SEED):
    """An independent Generator for a named purpose, reproducible from label.

    The label is hashed (stably across processes -- not Python's salted
    hash()) into the seed sequence, so `stream("gas")` and `stream("bootstrap")`
    are independent and neither depends on how many draws the other made.
    """
    h = hashlib.sha256(label.encode("utf-8")).digest()
    entropy = int.from_bytes(h[:8], "big")
    return np.random.default_rng([seed, entropy])


def gas_draw(shape, T=T_GAS, mg=MG, rng=None, label="gas"):
    """Maxwell-Boltzmann gas velocity vectors, the plain-MB pairing partner.

    Pass the *same* returned array to every estimator being compared, so that
    differences between them are not swamped by independent sampling noise
    (see requirement 2 above). `shape` is (n, 3).
    """
    if rng is None:
        rng = stream(label)
    return rng.normal(0.0, np.sqrt(KB * T / mg), shape)


def thermal_v(n, T_tr, mi_kg, rng=None, label="thermal"):
    """Isotropic Maxwell-Boltzmann ion velocity vectors at T_tr, shape (n, 3)."""
    if rng is None:
        rng = stream(label)
    return rng.normal(0.0, np.sqrt(KB * T_tr / mi_kg), (n, 3))


def block_bootstrap(n_events, ion_n=None, n_rep=100, rng=None,
                    label="bootstrap", n_blocks=None, min_ions=5):
    """Yield n_rep index arrays for a bootstrap over events.

    Three schemes, in decreasing order of preference:

    * `ion_n` given and containing at least `min_ions` distinct ions --
      resample whole ions;
    * `n_blocks` given -- resample contiguous blocks of events, which is what
      preserves the autocorrelation of a **single long trajectory**.  This is
      the scheme tasks 03, 04 and 08 actually used, and the only correct one
      for the `data-sample` files: all three of them are one ion (`Ion N` is
      constant), so ion-blocking is degenerate -- it would resample the same
      single block every time and report zero uncertainty.  Passing `ion_n`
      for such a file raises rather than silently doing that;
    * neither -- resample rows i.i.d.  Task 08 measured that this understates
      the sd of the fitted temperature by 3-29x on these trajectories, and it
      is what the published `bootstrap_temperature` does.
    """
    if rng is None:
        rng = stream(label)
    if ion_n is not None:
        ion_n = np.asarray(ion_n)
        ions, inverse = np.unique(ion_n, return_inverse=True)
        if len(ions) < min_ions:
            raise ValueError(
                "block_bootstrap got {} distinct ion(s): resampling ions is "
                "degenerate. Pass n_blocks=<N> to resample contiguous event "
                "blocks instead (see the docstring).".format(len(ions)))
        blocks = [np.flatnonzero(inverse == k) for k in range(len(ions))]
    elif n_blocks is not None:
        blocks = np.array_split(np.arange(n_events), n_blocks)
    else:
        for _ in range(n_rep):
            yield rng.integers(0, n_events, n_events)
        return
    for _ in range(n_rep):
        pick = rng.integers(0, len(blocks), len(blocks))
        yield np.concatenate([blocks[p] for p in pick])


def block_multiplicity(n_blocks, rng):
    """How many times each of `n_blocks` contiguous blocks appears in one
    block-bootstrap resample -- the draw `block_bootstrap(n_blocks=...)`
    makes, returned as counts instead of concatenated indices.

    A resample is then the original rows weighted by their block's count,
    which is how `mc.recorded_pool_shards` drives a bootstrap pool without
    materialising it (lab record, task 108).
    """
    pick = rng.integers(0, int(n_blocks), int(n_blocks))
    return np.bincount(pick, minlength=int(n_blocks))
