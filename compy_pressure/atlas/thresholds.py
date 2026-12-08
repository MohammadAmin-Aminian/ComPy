# SPDX-License-Identifier: GPL-3.0-only
"""Limits chosen by the data: the best single threshold of a variable, and small decision trees.

Classes need limits (a "shallow" gauge is shallower than what?). These tools let the data propose them, and say
how well the proposal is determined.

Best split
    The threshold of ``x`` that best separates the values of ``y`` into a low and a high side (the split of a
    regression tree with one node: it minimises the summed squared deviation from the two side means). The data
    fix it only between two neighbouring values of ``x``: both are returned, and a wide gap between them means that
    the limit lies somewhere in an interval without gauges. Resampling whole groups (networks) gives its spread.

Trees
    A decision tree of a few levels, as a readable list of rules, and its leave-one-group-out skill with the first
    threshold chosen in every fold (needs scikit-learn, optional extra ``groups``). A tree is a way of proposing
    thresholds and interactions; its skill on left-out networks says whether they generalise.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .groups import _sklearn
from .network_skill import Skill, _present, class_skill, level_skill


@dataclass
class Split:
    """Best threshold of ``x`` for ``y``: items with ``x <= threshold`` on one side, the others on the other.

    ``threshold`` is midway between ``lower`` and ``upper``, the two neighbouring values of ``x`` it separates;
    ``explained`` is the share of the variance of ``y`` removed by the two side means (0 to 1).
    """

    threshold: float
    lower: float
    upper: float
    explained: float
    mean_below: float
    mean_above: float
    n_below: int
    n_above: int


def best_split(x, y, min_leaf: int = 10) -> Split | None:
    """Best single threshold of ``x`` for ``y``, with at least ``min_leaf`` items on each side; None if impossible."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    if n < 2 * min_leaf:
        return None
    order = np.argsort(x, kind="stable")
    x, y = x[order], y[order]
    total = ((y - y.mean()) ** 2).sum()
    if total <= 0:
        return None
    left = np.arange(
        1, n
    )  # number of items on the low side for a split after item i - 1
    s = np.cumsum(y)[:-1]
    gain = s**2 / left + (y.sum() - s) ** 2 / (n - left) - y.sum() ** 2 / n
    allowed = (left >= min_leaf) & (n - left >= min_leaf) & (x[1:] > x[:-1])
    if not allowed.any():
        return None
    i = int(np.argmax(np.where(allowed, gain, -np.inf)))
    return Split(
        threshold=float((x[i] + x[i + 1]) / 2.0),
        lower=float(x[i]),
        upper=float(x[i + 1]),
        explained=float(gain[i] / total),
        mean_below=float(y[: i + 1].mean()),
        mean_above=float(y[i + 1 :].mean()),
        n_below=i + 1,
        n_above=n - i - 1,
    )


def best_split_groups(
    x, y, groups, min_leaf: int = 10, n_boot: int = 300, seed: int = 0
) -> dict | None:
    """:func:`best_split` with the spread of the threshold when whole groups (networks) are resampled.

    Returns the fields of :class:`Split` plus ``low`` and ``high``, the 16 and 84 % points of the threshold over
    ``n_boot`` resamples of the groups with replacement, and ``n_groups``. None if no split is possible. Rows
    without a group are left out with a warning: the resampling could never draw them.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    groups = np.asarray(groups, dtype=object)
    ok = np.isfinite(x) & np.isfinite(y) & _present(groups, "group")
    x, y, groups = x[ok], y[ok], groups[ok]
    split = best_split(x, y, min_leaf)
    if split is None:
        return None
    codes, names = pd.factorize(groups)
    members = [np.flatnonzero(codes == k) for k in range(len(names))]
    rng = np.random.default_rng(seed)
    found = []
    for _ in range(n_boot):
        rows = np.concatenate(
            [members[k] for k in rng.integers(0, len(names), len(names))]
        )
        s = best_split(x[rows], y[rows], min_leaf)
        if s is not None:
            found.append(s.threshold)
    low, high = np.percentile(found, [16, 84]) if found else (np.nan, np.nan)
    return dict(vars(split), low=float(low), high=float(high), n_groups=len(names))


def split_by_period(
    x,
    level_db,
    usable,
    groups,
    periods_s,
    min_items: int = 40,
    min_groups: int = 6,
    **kwargs,
) -> pd.DataFrame:
    """:func:`best_split_groups` of ``x`` (for example the water depth) for the level at every period.

    One line per period that has at least ``min_items`` usable gauges from ``min_groups`` groups; gauges without a
    group are left out with a warning. A threshold that
    moves with the period along a line of constant wave loss
    (:func:`compy_pressure.atlas.swell.depth_of_loss_m`) is the mark of the hydrodynamic filter.
    """
    level = np.asarray(level_db, dtype=float)
    usable = np.asarray(usable, dtype=bool) & np.isfinite(level)
    groups = np.asarray(groups, dtype=object)
    x = np.asarray(x, dtype=float)
    named = _present(groups, "group")
    out = []
    for j, period in enumerate(np.asarray(periods_s, dtype=float)):
        ok = usable[:, j] & np.isfinite(x) & named
        if ok.sum() < min_items or len(pd.unique(groups[ok])) < min_groups:
            continue
        s = best_split_groups(x[ok], level[ok, j], groups[ok], **kwargs)
        if s is not None:
            out.append(dict(period_s=period, n=int(ok.sum()), **s))
    return pd.DataFrame(out)


# ----------------------------------------------------------------------------------------------------- trees
def _tree(task, max_depth, min_leaf, seed):
    _sklearn()
    from sklearn.tree import DecisionTreeClassifier, DecisionTreeRegressor

    if task not in ("class", "level"):
        raise ValueError("task must be 'class' or 'level'")
    model = DecisionTreeClassifier if task == "class" else DecisionTreeRegressor
    return model(max_depth=max_depth, min_samples_leaf=min_leaf, random_state=seed)


def tree_rules(
    x,
    y,
    names,
    task: str = "class",
    max_depth: int = 2,
    min_leaf: int = 10,
    seed: int = 0,
) -> pd.DataFrame:
    """Fit a small decision tree and return its leaves as rules.

    ``x`` has one column per name; ``y`` holds class labels (``task="class"``) or levels (``task="level"``). One
    line per leaf: ``rule`` (the conditions from the root, joined by "and"), ``n`` items, ``prediction`` (the most
    frequent class or the mean level) and, for classes, ``share`` of the items of the leaf in that class.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=object if task == "class" else float)
    ok = np.isfinite(x).all(axis=1) & (
        pd.notna(y) if task == "class" else np.isfinite(y.astype(float))
    )
    x, y = x[ok], y[ok]
    if task == "class":
        codes, classes = pd.factorize(y)
        tree = _tree(task, max_depth, min_leaf, seed).fit(x, codes).tree_
    else:
        tree = _tree(task, max_depth, min_leaf, seed).fit(x, y.astype(float)).tree_
    out = []

    def walk(node, conditions):
        if tree.children_left[node] == -1:
            value = tree.value[node][0]
            row = dict(
                rule=" and ".join(conditions) or "all", n=int(tree.n_node_samples[node])
            )
            if task == "class":
                row.update(
                    prediction=classes[int(np.argmax(value))],
                    share=float(value.max() / value.sum()),
                )
            else:
                row.update(prediction=float(value[0]))
            out.append(row)
            return
        name, limit = names[tree.feature[node]], tree.threshold[node]
        walk(tree.children_left[node], conditions + [f"{name} <= {limit:.4g}"])
        walk(tree.children_right[node], conditions + [f"{name} > {limit:.4g}"])

    walk(0, [])
    return pd.DataFrame(out)


def tree_skill(
    x,
    y,
    groups,
    names,
    task: str = "class",
    max_depth: int = 2,
    min_leaf: int = 10,
    seed: int = 0,
) -> tuple[Skill, pd.DataFrame]:
    """Leave-one-group-out skill of a small tree, and the first split it chose in every fold.

    Returns the :class:`~compy_pressure.atlas.network_skill.Skill` (defined as for the other models) and a table
    with one line per left-out group: the variable and the threshold of the root of the tree fitted without it.
    The same first split in every fold means that the threshold does not rest on one network.
    """
    x = np.asarray(x, dtype=float)
    groups = np.asarray(groups, dtype=object)
    named = _present(groups, "group")
    if task == "class":
        y = np.asarray(y, dtype=object)
        ok = np.isfinite(x).all(axis=1) & pd.notna(y) & named
        target = pd.factorize(y[ok])[0]
    else:
        y = np.asarray(y, dtype=float)
        ok = np.isfinite(x).all(axis=1) & np.isfinite(y) & named
        target = y[ok]
    x, groups = x[ok], groups[ok]
    predicted = np.empty(len(target), dtype=target.dtype)
    roots = []
    for name in pd.unique(groups):
        test = groups == name
        model = _tree(task, max_depth, min_leaf, seed).fit(x[~test], target[~test])
        predicted[test] = model.predict(x[test])
        root = model.tree_
        roots.append(
            dict(
                left_out=name,
                variable=names[root.feature[0]] if root.feature[0] >= 0 else "",
                threshold=float(root.threshold[0])
                if root.feature[0] >= 0
                else float("nan"),
            )
        )
    names_out = pd.unique(groups)
    if task == "class":
        reference = class_skill(None, target.astype(object), groups)
        hit = predicted == target
        wrong = pd.Series({g: float((~hit[groups == g]).sum()) for g in names_out})
        acc = float(hit.mean())
        skill = Skill(
            (acc - reference.reference_accuracy) / (1.0 - reference.reference_accuracy),
            len(target),
            reference.n_groups,
            wrong,
            reference.reference_error,
            acc,
            reference.reference_accuracy,
        )
    else:
        reference = level_skill(None, target, groups)
        err = pd.Series(
            {
                g: float(((target - predicted)[groups == g] ** 2).sum())
                for g in names_out
            }
        )
        skill = Skill(
            float(1.0 - err.sum() / reference.reference_error.sum()),
            len(target),
            reference.n_groups,
            err,
            reference.reference_error,
        )
    return skill, pd.DataFrame(roots)
