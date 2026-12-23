"""The signals that have a space. Every module ``sNN_<name>.py`` with these four names is one:

``PARAMETERS``
    name -> dict(lower, upper, real). ``real`` is the value at which ``inject``
    gives back the real MSA; the bounds are the range ``inject`` accepts.
``recover(msa, context) -> dict``
    Numbers that say how much of the signal an MSA holds. Runs on any MSA.
``remove(msa, context, rng) -> (baseline, state)``
    The MSA without the signal, and the arrays needed to put it back.
``inject(baseline, state, parameters, context, rng) -> msa``
    The baseline with the signal put back as the parameters say.

``context`` holds what a signal may need besides the MSA, per column of the
query, from the real-MSA model: ``core`` (buried), ``reduced`` (helix,
strand or coil) and ``accessibility``. The query row is never changed.

``SIGNALS`` maps ``<name>`` to its module, so a new file is a new signal.
"""
from __future__ import annotations

import importlib
from pathlib import Path

SIGNALS = {}
for _path in sorted(Path(__file__).parent.glob('s[0-9][0-9]_*.py')):
    _module = importlib.import_module(f'.{_path.stem}', __package__)
    if hasattr(_module, 'PARAMETERS'):      # s00_coupling.py only holds what several signals share
        SIGNALS[_path.stem[4:]] = _module

SEPARATOR = '__'    # between a signal and its parameter in a joint space


class Joint:
    """Several signals as one space (report, section 3.4).

    ``kept`` maps each signal to its parameters that stay free; the others
    stay at their real value. ``remove`` takes the signals out one after
    another and ``inject`` puts them back in reverse order, so the real
    parameters give the real MSA whenever every part does.
    """

    def __init__(self, kept: dict):
        self.kept = kept
        self.PARAMETERS = {name + SEPARATOR + key: SIGNALS[name].PARAMETERS[key]
                           for name, keys in kept.items() for key in keys}

    def recover(self, msa, context) -> dict:
        return {name + SEPARATOR + key: value
                for name in self.kept for key, value in SIGNALS[name].recover(msa, context).items()}

    def remove(self, msa, context, rng):
        state = {}
        for name in self.kept:
            msa, part = SIGNALS[name].remove(msa, context, rng)
            state.update({name + SEPARATOR + key: value for key, value in part.items()})
        return msa, state

    def inject(self, baseline, state, parameters, context, rng):
        msa = baseline
        for name in reversed(list(self.kept)):
            prefix = name + SEPARATOR
            msa = SIGNALS[name].inject(
                msa, {key[len(prefix):]: value for key, value in state.items() if key.startswith(prefix)},
                {key: parameters.get(prefix + key, spec['real']) for key, spec in SIGNALS[name].PARAMETERS.items()},
                context, rng)
        return msa
