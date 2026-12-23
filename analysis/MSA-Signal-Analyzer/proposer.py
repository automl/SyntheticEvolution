"""Where to evaluate next: the sampling rule of a signal space.

Nothing is minimized. The rule maps the space:

1. A space-filling start (Sobol).
2. The boundary: points where a model of the TM-score is least sure
   whether the fold is preserved.
3. A rotation over the boundary and the 11 categories. For a category the
   next point is where the model of its specific response is least sure,
   weighted by the probability that the fold is preserved there. So no
   single dominant category takes all trials.

``propose`` is plain numpy and scipy and keeps no state: everything follows
from the trials passed in, so several controllers agree. ``Proposer`` wraps
it for the NePS runtime.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from scipy.stats import norm, qmc

from hpo.pipeline.run import write_json

from .features.categories import NAMES

CANDIDATES = 2048
MIN_DISTANCE = 0.05     # between two points, in units of the diagonal of the space
SLOTS = ('boundary',) + NAMES
CACHE = 'proposer_cache.json'
# A problem counts as mapped when this many fits in a row changed no relevance by more than the tolerance.
STABLE_FITS = 2
STABLE_TOLERANCE = 0.05


class Space:
    """Parameters with bounds, mapped to the unit cube (``log`` parameters on a log scale)."""

    def __init__(self, bounds: dict):
        self.names = list(bounds)
        self.bounds = bounds

    def __len__(self):
        return len(self.names)

    def to_unit(self, point: dict) -> np.ndarray:
        values = []
        for name in self.names:
            spec, value = self.bounds[name], float(point[name])
            low, high = spec['lower'], spec['upper']
            if spec.get('log'):
                low, high, value = np.log(low), np.log(high), np.log(value)
            values.append((value - low) / (high - low) if high > low else 0.0)
        return np.clip(values, 0.0, 1.0)

    def from_unit(self, x) -> dict:
        point = {}
        for name, value in zip(self.names, x):
            spec = self.bounds[name]
            low, high = spec['lower'], spec['upper']
            if spec.get('log'):
                value = float(np.exp(np.log(low) + value * (np.log(high) - np.log(low))))
            else:
                value = float(low + value * (high - low))
            integer = isinstance(low, int) and isinstance(high, int)
            point[name] = int(round(min(max(value, low), high))) if integer else min(max(value, low), high)
        return point


class GP:
    """Gaussian process with a Matern 5/2 kernel and one length scale per dimension.

    ``noise`` is the known variance of every observation (the spread between
    the predictions of a trial); a common noise term is fitted on top.
    ``theta`` holds the log length scales, the log signal variance and the log
    noise variance; given, nothing is fitted.
    """
    BOUNDS = (np.log(0.05), np.log(20.0)), (np.log(1e-2), np.log(1e2)), (np.log(1e-4), np.log(10.0))

    def __init__(self, x, y, noise=None, theta=None):
        self.x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        self.offset, self.scale = float(y.mean()), float(y.std()) or 1.0
        self.y = (y - self.offset) / self.scale
        self.noise = np.zeros(len(y)) if noise is None else np.asarray(noise, dtype=float) / self.scale ** 2
        dimensions = self.x.shape[1]
        if theta is None:
            bounds = [self.BOUNDS[0]] * dimensions + [self.BOUNDS[1], self.BOUNDS[2]]
            start = np.array([0.0] * dimensions + [0.0, np.log(0.1)])
            theta = minimize(self._negative_likelihood, start, method='L-BFGS-B', bounds=bounds,
                             options=dict(maxiter=50)).x
        self.theta = np.asarray(theta, dtype=float)
        self.factor = cho_factor(self._covariance(self.theta), lower=True)
        self.alpha = cho_solve(self.factor, self.y)

    def _kernel(self, a, b, theta):
        scales = np.exp(theta[:-2])
        distance = np.sqrt(5.0) * cdist(a / scales, b / scales)
        return np.exp(theta[-2]) * (1 + distance + distance ** 2 / 3) * np.exp(-distance)

    def _covariance(self, theta):
        return self._kernel(self.x, self.x, theta) + np.diag(self.noise + np.exp(theta[-1]) + 1e-8)

    def _negative_likelihood(self, theta):
        try:
            factor = cho_factor(self._covariance(theta), lower=True)
        except np.linalg.LinAlgError:
            return 1e25
        alpha = cho_solve(factor, self.y)
        return 0.5 * self.y @ alpha + np.log(np.diag(factor[0])).sum()

    def predict(self, points):
        """Mean and standard deviation of the response (without observation noise)."""
        cross = self._kernel(np.asarray(points, dtype=float), self.x, self.theta)
        variance = np.exp(self.theta[-2]) - (cross * cho_solve(self.factor, cross.T).T).sum(axis=1)
        return self.offset + self.scale * (cross @ self.alpha), self.scale * np.sqrt(np.maximum(variance, 0.0))

    def with_points(self, points) -> 'GP':
        """The model as if ``points`` had been observed at their predicted mean.

        The uncertainty of a Gaussian process depends only on where the
        points are, so this is exact for trials that are still running.
        """
        if not len(points):
            return self
        mean, _ = self.predict(points)
        believed = GP.__new__(GP)
        believed.x = np.vstack([self.x, points])
        believed.offset, believed.scale, believed.theta = self.offset, self.scale, self.theta
        believed.y = np.concatenate([self.y, (mean - self.offset) / self.scale])
        believed.noise = np.concatenate([self.noise, np.zeros(len(points))])
        believed.factor = cho_factor(believed._covariance(self.theta), lower=True)
        believed.alpha = cho_solve(believed.factor, believed.y)
        return believed


def relevance(theta) -> list:
    """Share of each dimension in the inverse length scales: how much a response depends on it."""
    inverse = np.exp(-np.asarray(theta[:-2]))
    return (inverse / inverse.sum()).tolist()


def slot_of(sampled: int, dimensions: int, settings: dict) -> str:
    """What the trial with this running number is for: 'initial', 'boundary' or a category."""
    initial = max(1, round(settings['initial_per_parameter'] * dimensions))
    if sampled < initial:
        return 'initial'
    if sampled < initial + 2 * dimensions:
        return 'boundary'
    return SLOTS[(sampled - initial - 2 * dimensions) % len(SLOTS)]


def sobol(dimensions: int, seed: int, index: int, count: int = 1) -> np.ndarray:
    engine = qmc.Sobol(dimensions, scramble=True, seed=seed)
    if index:
        engine.fast_forward(index)
    return engine.random(count)


def propose(dimensions: int, finished: list, occupied: list, settings: dict, cache=None):
    """The next point in the unit cube, what it is for, and the updated cache.

    ``finished``: dicts with ``x``, ``tm``, and per category ``mean`` and
    ``spread`` of the specific response and the number of ``runs``.
    ``occupied``: points of trials that are running or failed.
    ``settings``: ``initial_per_parameter``, ``refit_every``, ``fold_tm``, ``seed``.
    ``cache``: the surrogate settings of the last fit.
    """
    cache = dict(cache or {})
    sampled = len(finished) + len(occupied)
    slot = slot_of(sampled, dimensions, settings)
    taken = np.array([trial['x'] for trial in finished] + list(occupied)).reshape(-1, dimensions)
    # Too few results to model anything: keep filling the space.
    if slot == 'initial' or len(finished) < max(4, dimensions + 1):
        return sobol(dimensions, settings['seed'], sampled)[0], 'initial', cache

    x = np.array([trial['x'] for trial in finished])
    runs = np.array([trial['runs'] for trial in finished], dtype=float)

    def model(name, theta=None):
        """The surrogate of the TM-score or of a category; None while it has fewer than four values."""
        if name == 'tm':
            values, noise = np.array([trial['tm'] for trial in finished], dtype=float), np.zeros(len(finished))
        else:
            values = np.array([np.nan if trial['mean'].get(name) is None else trial['mean'][name]
                               for trial in finished], dtype=float)
            spread = np.array([trial['spread'].get(name) or 0.0 for trial in finished], dtype=float)
            noise = spread ** 2 / runs
        known = ~np.isnan(values)
        return GP(x[known], values[known], noise[known], theta) if known.sum() >= 4 else None

    if len(finished) - cache.get('fitted_at', -len(finished) - settings['refit_every']) >= settings['refit_every']:
        # Fit the settings of every surrogate, and see whether they still move.
        fitted = {name: model(name) for name in ('tm',) + NAMES}
        thetas = {name: gp.theta.tolist() for name, gp in fitted.items() if gp is not None}
        before, now = cache.get('relevance', {}), {name: relevance(theta) for name, theta in thetas.items()}
        moved = max((abs(a - b) for name in now if name in before for a, b in zip(now[name], before[name])),
                    default=np.inf)
        cache = dict(theta=thetas, relevance=now, fitted_at=len(finished),
                     stable=cache.get('stable', 0) + 1 if moved < STABLE_TOLERANCE else 0)
    thetas = cache['theta']

    candidates = sobol(dimensions, settings['seed'] + 1 + sampled, 0, CANDIDATES)
    if len(taken):
        far = cdist(candidates, taken).min(axis=1) / np.sqrt(dimensions) >= MIN_DISTANCE
        candidates = candidates[far] if far.any() else candidates
    running = np.array(occupied).reshape(-1, dimensions)

    mean, sd = model('tm', thetas.get('tm')).with_points(running).predict(candidates)
    preserved = norm.cdf((mean - settings['fold_tm']) / np.maximum(sd, 1e-9))
    if slot == 'boundary':
        score = preserved * (1 - preserved)
        # No boundary in sight: go where the TM-score is least known.
        score = score if score.max() > 1e-3 else sd
    else:
        response = model(slot, thetas.get(slot))
        # A category without values yet (e.g. no samples): explore the TM-score instead.
        score = sd if response is None else response.with_points(running).predict(candidates)[1] * preserved
    return candidates[int(np.argmax(score))], slot, cache


def mapped(cache: dict) -> bool:
    """Whether the surrogate settings stopped moving (see STABLE_FITS)."""
    return cache.get('stable', 0) >= STABLE_FITS


def read_cache(directory) -> dict:
    path = Path(directory) / CACHE
    return json.loads(path.read_text()) if path.is_file() else {}


def parameter_name(path: str) -> str:
    """The parameter a NePS sampling path stands for.

    NePS 0.16 gives a custom optimizer its own kind of space, in which a value
    is stored under ``SAMPLING__Resolvable.<name>::<domain>``.
    """
    return path.split('Resolvable.', 1)[-1].split('::', 1)[0]


class Proposer:
    """``propose`` as a NePS optimizer (the ``AskFunction`` protocol of NePS 0.16).

    Created by NePS as ``Proposer(space, **keywords)``; the keywords are plain
    values so NePS can store them. ``bounds`` is the JSON of ``Problem.space()``,
    ``directory`` the problem directory, where the surrogate settings are cached.
    """

    def __init__(self, space, *, bounds: str, directory: str, initial_per_parameter: float,
                 refit_every: int, fold_tm: float, seed: int):
        self.neps_space = space
        self.space = Space(json.loads(bounds))
        self.directory = Path(directory)
        self.settings = dict(initial_per_parameter=initial_per_parameter, refit_every=refit_every,
                             fold_tm=fold_tm, seed=seed)

    def __call__(self, trials, budget_info=None, n=None):
        from neps.optimizers.utils.util import _get_max_trial_id
        from neps.space.neps_spaces.neps_space import _prepare_sampled_configs, resolve

        finished, occupied = [], []
        for trial in trials.values():
            x = self.space.to_unit({parameter_name(key): value for key, value in trial.config.items()})
            extra = getattr(trial.report, 'extra', None) or {}
            if trial.report is not None and trial.report.err is None and 'tm' in extra:
                finished.append(dict(x=x, **extra))
            else:
                occupied.append(x)
        cache = read_cache(self.directory)
        chosen = []
        for _ in range(1 if n is None else n):
            x, _, cache = propose(len(self.space), finished, occupied, self.settings, cache)
            occupied.append(x)
            point = self.space.from_unit(x)
            # NePS stores the values in its own format; it asks for each by its path.
            chosen.append(resolve(
                pipeline=self.neps_space,
                domain_sampler=lambda *, domain_obj, current_path: point[parameter_name(current_path)]))
        write_json(self.directory / CACHE, cache)
        return _prepare_sampled_configs(chosen, _get_max_trial_id(trials), n is None)

    def import_trials(self, external_evaluations, trials):
        return []
