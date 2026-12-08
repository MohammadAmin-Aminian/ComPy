# SPDX-License-Identifier: GPL-3.0-only
"""What a description of the gauges says about their noise, tested on deployment networks that were left out.

Gauges of one network share the sensor type, the region, the years and often the depth range, so they are not
independent samples: with 400 gauges of 20 networks a model can learn the networks instead of the physics. Every
test here leaves one whole network out, fits on the others and predicts the left-out one.

Skill
    For a level in dB: ``1 - SSE / SSE_ref``, where ``SSE`` is the summed squared error of the predictions over all
    left-out networks and ``SSE_ref`` that of the mean of the other networks. 1 is a perfect prediction, 0 is no
    better than the mean, negative is worse. For a class: ``(accuracy - a) / (1 - a)`` with ``a`` the accuracy of
    always saying the most frequent class of the other networks.

Models
    Deliberately small. Levels: ridge regression on the given columns (0/1 columns of classes from
    :func:`dummy_columns`, or the straight pieces of :func:`hinge_columns` for a continuous curve); the intercept
    is not penalised. Classes: multinomial logistic regression (scikit-learn, optional extra ``groups``).
    :func:`flexible_level_skill` scores a random forest the same way, as the ceiling of what a flexible model can
    learn from the same columns.

Also here: the same test at every period of a spectrum (:func:`skill_by_period`), forward selection, the share of
the level differences that lies between networks, and the comparison of two classes inside the same network
(:func:`within_group_contrast`), which is the only place where a sensor effect and a place effect can be told apart.
"""

from __future__ import annotations

import warnings
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .dependence import _categorical
from .groups import _sklearn


@dataclass
class Skill:
    """Result of a leave-one-group-out test.

    ``skill`` as defined in the module text; ``n`` items and ``n_groups`` groups tested; ``error`` and
    ``reference_error`` per left-out group (summed squared error for a level, number of wrong classes for a
    class); ``accuracy`` and ``reference_accuracy`` for a class (NaN for a level).
    """

    skill: float
    n: int
    n_groups: int
    error: pd.Series
    reference_error: pd.Series
    accuracy: float = float("nan")
    reference_accuracy: float = float("nan")

    def groups_better_worse(self, other: "Skill") -> tuple[int, int]:
        """Number of left-out groups in which this test has a smaller error than ``other``, and a larger one."""
        d = (self.error - other.error.reindex(self.error.index)).values
        return int((d < -1e-9).sum()), int((d > 1e-9).sum())


# ------------------------------------------------------------------------------------------------ columns
def dummy_columns(labels) -> np.ndarray:
    """0/1 columns, one per class that occurs. An item whose label is NaN or None has zeros everywhere."""
    c = _categorical(labels)
    codes = np.asarray(c.codes)
    used = [k for k in range(len(c.categories)) if (codes == k).any()]
    return (
        np.column_stack([(codes == k).astype(float) for k in used])
        if used
        else np.zeros((len(codes), 0))
    )


def hinge_columns(values, n_pieces: int = 3, knots=None) -> np.ndarray:
    """Columns of a continuous curve made of ``n_pieces`` straight pieces (a linear spline), standardised.

    The columns are ``x`` and ``max(x - knot, 0)`` for each knot; a linear model on them is a continuous broken
    line. Knots default to the quantiles ``1/n_pieces, 2/n_pieces, ...`` of the finite values. An item with a
    value that is not finite gets NaN in every column and is left out by the tests. Pass ``log10`` of a positive
    quantity (depth, distance) when the effect is expected per factor and not per unit.
    """
    x = np.asarray(values, dtype=float)
    finite = np.isfinite(x)
    x = np.where(finite, x, np.nan)  # one infinity would turn a whole column into NaN
    if finite.sum() < n_pieces + 1:
        raise ValueError("not enough finite values")
    if knots is None:
        knots = np.quantile(x[finite], np.arange(1, n_pieces) / n_pieces)
    cols = [x] + [np.maximum(x - k, 0.0) for k in np.atleast_1d(knots)]
    out = np.column_stack(cols)
    mean, std = np.nanmean(out, axis=0), np.nanstd(out, axis=0)
    return (out - mean) / np.where(std > 0, std, 1.0)


def stack(*columns) -> np.ndarray:
    """Column-stack arrays of one or two dimensions with the same number of rows (no argument: no column)."""
    cols = [np.asarray(c, dtype=float) for c in columns]
    cols = [c[:, None] if c.ndim == 1 else c for c in cols]
    return np.column_stack(cols) if cols else np.zeros((0, 0))


def ridge_predict(x_train, y_train, x_test, alpha: float = 1.0) -> np.ndarray:
    """Ridge regression with an unpenalised intercept, fitted on the training rows, evaluated on the test rows."""
    x_train, x_test = np.asarray(x_train, dtype=float), np.asarray(x_test, dtype=float)
    y_train = np.asarray(y_train, dtype=float)
    mean_y = y_train.mean()
    if x_train.shape[1] == 0:
        return np.full(len(x_test), mean_y)
    mean_x = x_train.mean(axis=0)
    xc = x_train - mean_x
    w = np.linalg.solve(
        xc.T @ xc + alpha * np.eye(xc.shape[1]), xc.T @ (y_train - mean_y)
    )
    return mean_y + (x_test - mean_x) @ w


def _rows(x, y, groups):
    y = np.asarray(y)
    groups = np.asarray(groups, dtype=object)
    x = np.zeros((len(y), 0)) if x is None else np.asarray(x, dtype=float)
    x = x[:, None] if x.ndim == 1 else x
    if not (len(x) == len(y) == len(groups)):
        raise ValueError("x, y and groups must have the same number of rows")
    return x, y, groups


def _present(values, what: str) -> np.ndarray:
    """Mask of the rows that have a ``what`` (not NaN or None); warns with the number that have none."""
    ok = np.asarray(pd.notna(np.asarray(values, dtype=object)), dtype=bool)
    if not ok.all():
        warnings.warn(
            f"{int((~ok).sum())} row(s) without a {what} are left out", stacklevel=3
        )
    return ok


# -------------------------------------------------------------------------------------------------- tests
def level_skill(
    x, y, groups, alpha: float = 1.0, predict: Callable | None = None
) -> Skill:
    """Leave-one-group-out skill of the columns ``x`` for a level ``y`` (dB).

    Rows with a value that is not finite in ``y`` or ``x``, or without a group, are left out. ``x = None`` (or no
    column) tests the mean. ``predict(x_train, y_train, x_test)`` replaces the ridge regression when given.
    """
    x, y, groups = _rows(x, y, groups)
    y = y.astype(float)
    ok = np.isfinite(y) & np.isfinite(x).all(axis=1) & _present(groups, "group")
    x, y, groups = x[ok], y[ok], groups[ok]
    names = pd.unique(groups)
    if len(names) < 2:
        raise ValueError("at least two groups are needed")
    err, ref = {}, {}
    for name in names:
        test = groups == name
        train = ~test
        if predict is None:
            p = ridge_predict(x[train], y[train], x[test], alpha)
        else:
            p = predict(x[train], y[train], x[test])
        err[name] = float(((y[test] - p) ** 2).sum())
        ref[name] = float(((y[test] - y[train].mean()) ** 2).sum())
    err, ref = pd.Series(err), pd.Series(ref)
    return Skill(
        float(1.0 - err.sum() / ref.sum()), int(ok.sum()), len(names), err, ref
    )


def class_skill(x, labels, groups, c: float = 1.0, max_iter: int = 3000) -> Skill:
    """Leave-one-group-out skill of the columns ``x`` for a class (multinomial logistic regression).

    Items whose label or group is NaN or None, or with a value that is not finite in ``x``, are left out. With no
    column the prediction is the most frequent class of the other groups (skill 0).
    """
    x, labels, groups = _rows(x, np.asarray(labels, dtype=object), groups)
    ok = pd.notna(labels) & np.isfinite(x).all(axis=1) & _present(groups, "group")
    x, groups = x[ok], groups[ok]
    y = pd.factorize(labels[ok])[0]
    names = pd.unique(groups)
    if len(names) < 2:
        raise ValueError("at least two groups are needed")
    if x.shape[1]:
        _sklearn()
        from sklearn.linear_model import LogisticRegression
    hit, hit_ref = np.zeros(len(y), bool), np.zeros(len(y), bool)
    for name in names:
        test = groups == name
        train = ~test
        most = np.bincount(y[train]).argmax()
        hit_ref[test] = y[test] == most
        if x.shape[1] and len(np.unique(y[train])) > 1:
            model = LogisticRegression(C=c, max_iter=max_iter).fit(x[train], y[train])
            hit[test] = model.predict(x[test]) == y[test]
        else:
            hit[test] = hit_ref[test]
    wrong = pd.Series({name: float((~hit[groups == name]).sum()) for name in names})
    wrong_ref = pd.Series(
        {name: float((~hit_ref[groups == name]).sum()) for name in names}
    )
    acc, acc_ref = float(hit.mean()), float(hit_ref.mean())
    return Skill(
        (acc - acc_ref) / (1.0 - acc_ref),
        int(ok.sum()),
        len(names),
        wrong,
        wrong_ref,
        acc,
        acc_ref,
    )


def flexible_level_skill(
    x, y, groups, seed: int = 0, n_trees: int = 300, min_leaf: int = 5
) -> Skill:
    """:func:`level_skill` with a random forest in place of the ridge regression (needs scikit-learn).

    A ceiling: what a flexible model, free to find thresholds and interactions, predicts for a network it has not
    seen. If it is not above the small model, the small model loses nothing that these columns contain.
    """
    _sklearn()
    from sklearn.ensemble import RandomForestRegressor

    def predict(x_train, y_train, x_test):
        forest = RandomForestRegressor(
            n_estimators=n_trees, min_samples_leaf=min_leaf, random_state=seed
        )
        return forest.fit(x_train, y_train).predict(x_test)

    return level_skill(x, y, groups, predict=predict)


def wave_plus_floor_skill(
    loss_db, level_db, groups, floor_class=None, free_slope: bool = False
) -> Skill:
    """:func:`level_skill` of the two-curve model of :func:`compy_pressure.atlas.swell.fit_wave_plus_floor`.

    At one period: the level the waves have at the surface and a floor (one per ``floor_class`` label when given)
    are fitted on the other groups; the levels of the left-out group follow from the theoretical loss of each of
    its gauges. With ``free_slope = False`` the depth dependence has no free parameter. Gauges without a
    ``floor_class`` or a group are left out.
    """
    from . import swell

    loss = np.asarray(loss_db, dtype=float)
    if floor_class is None:
        codes, names = np.zeros(len(loss)), None
    else:
        ok = _present(floor_class, "floor_class")
        codes, names = pd.factorize(np.asarray(floor_class, dtype=object))
        codes = np.where(ok, codes, np.nan)  # left out by level_skill

    def labels(c):
        return None if names is None else np.asarray(names, dtype=object)[c.astype(int)]

    def predict(x_train, y_train, x_test):
        fit = swell.fit_wave_plus_floor(
            x_train[:, 0], y_train, labels(x_train[:, 1]), free_slope
        )
        return swell.predict_wave_plus_floor(fit, x_test[:, 0], labels(x_test[:, 1]))

    return level_skill(
        np.column_stack([loss, codes]), level_db, groups, predict=predict
    )


def forward_selection(
    names: Sequence[str],
    score: Callable[[list], float],
    min_gain: float = 0.01,
    max_steps: int = 8,
) -> pd.DataFrame:
    """Add, one at a time, the candidate that most improves ``score``; stop under ``min_gain``.

    ``score(list_of_names)`` returns a number where larger is better (for example a leave-one-group-out skill); a
    NaN score counts as minus infinity, so that such a candidate is never added.
    Returns one line per step: the candidate added (or ``"(stop)"``), its gain, the score reached and the runner-up.
    """

    def value(chosen_names):
        s = score(chosen_names)
        return float("-inf") if np.isnan(s) else s

    chosen, current, out = [], value([]), []

    def gain_of(s):
        return s - current if s > float("-inf") else float("-inf")

    for step in range(1, max_steps + 1):
        ranked = sorted(
            ((value(chosen + [k]), k) for k in names if k not in chosen),
            reverse=True,
        )
        if not ranked:
            break
        reached, best = ranked[0]
        gain = gain_of(reached)
        second = (
            (gain_of(ranked[1][0]), ranked[1][1])
            if len(ranked) > 1
            else (float("nan"), "")
        )
        if gain < min_gain:
            out.append(
                dict(
                    step=step,
                    added="(stop)",
                    gain=gain,
                    score=current,
                    runner_up=best,
                    runner_up_gain=gain,
                )
            )
            break
        chosen.append(best)
        current = reached
        out.append(
            dict(
                step=step,
                added=best,
                gain=gain,
                score=current,
                runner_up=second[1],
                runner_up_gain=second[0],
            )
        )
    return pd.DataFrame(out)


def skill_by_period(
    features: Mapping[str, object],
    level_db,
    usable,
    groups,
    periods_s,
    base: Sequence[str] = (),
    min_items: int = 40,
    min_groups: int = 6,
    alpha: float = 1.0,
) -> pd.DataFrame:
    """Leave-one-group-out skill of each feature for the level at every period of a set of spectra.

    Parameters
    ----------
    features : mapping of name to columns
        For each feature an array with one row per gauge (one or two dimensions), or a function ``f(j)`` that
        returns such an array for the period of index ``j`` (for a quantity that depends on the period, such as
        the loss of wave pressure with depth).
    level_db : array (gauges, periods)
    usable : array of bool (gauges, periods)
        True where the period lies inside the usable band of the gauge.
    groups : array (gauges,)
    periods_s : array (periods,)
    base : names of features
        The features of the reference model. Each other feature is tested added to them, on the same gauges.
    min_items, min_groups : int
        A period is tested only with at least this many usable gauges from this many groups.

    Returns
    -------
    DataFrame with one line per feature and period: ``skill`` (of the reference plus the feature),
    ``base_skill`` (of the reference alone, on the same gauges; 0 without reference), ``gain``, ``n`` and
    ``n_groups``. Periods that are not tested are absent.
    """
    level = np.asarray(level_db, dtype=float)
    usable = np.asarray(usable, dtype=bool) & np.isfinite(level)
    groups = np.asarray(groups, dtype=object)
    periods = np.asarray(periods_s, dtype=float)
    if level.shape != usable.shape or level.shape != (len(groups), len(periods)):
        raise ValueError(
            "level_db and usable must have one row per gauge and one column per period"
        )
    usable = usable & _present(groups, "group")[:, None]

    def columns(name, j):
        f = features[name]
        f = f(j) if callable(f) else f
        f = np.asarray(f, dtype=float)
        return f[:, None] if f.ndim == 1 else f

    out = []
    for j, period in enumerate(periods):
        ok = usable[:, j]
        if ok.sum() < min_items or len(set(groups[ok])) < min_groups:
            continue
        x0 = (
            np.column_stack([columns(k, j) for k in base])
            if base
            else np.zeros((len(groups), 0))
        )
        for name in features:
            if name in base:
                continue
            x1 = columns(name, j)
            rows = ok & np.isfinite(x0).all(axis=1) & np.isfinite(x1).all(axis=1)
            if rows.sum() < min_items or len(set(groups[rows])) < min_groups:
                continue
            y, g = level[rows, j], groups[rows]
            s0 = level_skill(x0[rows], y, g, alpha).skill if base else 0.0
            s1 = level_skill(np.column_stack([x0[rows], x1[rows]]), y, g, alpha)
            out.append(
                dict(
                    feature=name,
                    period_s=period,
                    skill=s1.skill,
                    base_skill=s0,
                    gain=s1.skill - s0,
                    n=s1.n,
                    n_groups=s1.n_groups,
                )
            )
    return pd.DataFrame(out)


# ------------------------------------------------------------------------------ between and inside the groups
def between_group_share(y, groups) -> float:
    """Share of the variance of ``y`` that lies between the groups (adjusted for the number of groups; 0 to 1).

    ``1 - (SS_within / (n - k)) / (SS_total / (n - 1))`` with ``k`` groups, not below 0. A value near 1 means
    that the gauges of a network resemble each other far more than gauges of different networks do: whatever
    differs between networks (sensor, place, time, calibration) then carries most of the differences.
    """
    y = np.asarray(y, dtype=float)
    g = np.asarray(groups, dtype=object)
    ok = np.isfinite(y) & _present(g, "group")
    y, g = y[ok], g[ok]
    codes, names = pd.factorize(g)
    n, k = len(y), len(names)
    if k < 2 or n <= k:
        return float("nan")
    means = np.bincount(codes, y) / np.bincount(codes)
    within = ((y - means[codes]) ** 2).sum()
    total = ((y - y.mean()) ** 2).sum()
    if total <= 0:
        return float("nan")
    return float(max(0.0, 1.0 - (within / (n - k)) / (total / (n - 1))))


def within_group_contrast(
    y,
    labels,
    groups,
    first,
    second,
    strata=None,
    min_each: int = 2,
    n_boot: int = 1000,
    seed: int = 0,
) -> dict:
    """Mean difference of ``y`` between two classes, compared only inside the same group (and stratum).

    In every group (network) that has at least ``min_each`` items of both classes, the difference of the two class
    means is taken; with ``strata`` (for example depth classes) inside every cell of group and stratum. The
    differences are averaged with the weights ``n1 n2 / (n1 + n2)``. Whatever is common to a network (place,
    years, operator) cancels. The interval comes from resampling the contributing groups with replacement.

    Returns ``difference`` (``first`` minus ``second``), ``low`` and ``high`` (2.5 and 97.5 %), ``n_groups``,
    ``n_first``, ``n_second`` and ``by_group`` (a Series of the difference in each group). ``difference`` is NaN
    when no group has both classes.
    """
    y = np.asarray(y, dtype=float)
    labels = np.asarray(labels, dtype=object)
    groups = np.asarray(groups, dtype=object)
    strata = (
        np.zeros(len(y), dtype=object)
        if strata is None
        else np.asarray(strata, dtype=object)
    )
    ok = np.isfinite(y) & pd.notna(labels)
    cells = {}
    for g in pd.unique(groups[ok]):
        num = den = n1 = n2 = 0.0
        for s in pd.unique(strata[ok & (groups == g)]):
            m = ok & (groups == g) & (strata == s)
            a, b = y[m & (labels == first)], y[m & (labels == second)]
            if len(a) >= min_each and len(b) >= min_each:
                w = len(a) * len(b) / (len(a) + len(b))
                num += w * (a.mean() - b.mean())
                den += w
                n1 += len(a)
                n2 += len(b)
        if den > 0:
            cells[g] = (num, den, n1, n2)
    if not cells:
        nan = float("nan")
        return dict(
            difference=nan,
            low=nan,
            high=nan,
            n_groups=0,
            n_first=0,
            n_second=0,
            by_group=pd.Series(dtype=float),
        )
    t = np.array(list(cells.values()))
    estimate = t[:, 0].sum() / t[:, 1].sum()
    rng = np.random.default_rng(seed)
    pick = rng.integers(0, len(t), size=(n_boot, len(t)))
    boot = t[pick, 0].sum(axis=1) / t[pick, 1].sum(axis=1)
    low, high = np.percentile(boot, [2.5, 97.5]) if len(t) > 1 else (np.nan, np.nan)
    return dict(
        difference=float(estimate),
        low=float(low),
        high=float(high),
        n_groups=len(t),
        n_first=int(t[:, 2].sum()),
        n_second=int(t[:, 3].sum()),
        by_group=pd.Series({g: v[0] / v[1] for g, v in cells.items()}),
    )
