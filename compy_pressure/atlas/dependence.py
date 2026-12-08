# SPDX-License-Identifier: GPL-3.0-only
"""Dependence between the classes of a set of gauges: which labels come together, and what is missing.

A set of gauges can be cut into classes in many ways (sensor type, water depth, ocean, ...). When two classes
always come together (every shallow gauge is in one ocean), a difference in noise found for one of them may belong
to the other, and no analysis can tell them apart. This module measures that.

Dependence matrix
    Cell ``(Y, X)`` is the percentage of the gauges of class ``Y`` that are also in class ``X`` (row percentages of
    the cross-table of every class with every other class). It is not symmetric: 68 % of the shallow gauges can be
    absolute gauges while 61 % of the absolute gauges are shallow. The share of *all* gauges in ``X`` is the
    reference: a row far from it depends on ``X``. The number of deployment networks behind each cell says whether
    a link is general or the choice of one or two experiments.

Strength of a link between two classifications
    Bias-corrected Cramer's V (Bergsma, 2013, J. Korean Stat. Soc. 42, 323-328), 0 for independent labels and 1 when
    one fixes the other; Theil's uncertainty coefficient for the direction; and the link that is left *inside*
    the networks (conditional mutual information given the network, compared with labels shuffled inside each
    network), because a network is deployed as one block with one sensor type in one place.

The functions take arrays or pandas objects and return numbers and tables; they read and write no files.
Leave-one-network-out tests of what the classes say about the noise are in
:mod:`compy_pressure.atlas.network_skill`; figures in :mod:`compy_pressure.atlas.dependence_figures`.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
import pandas as pd

MISSING = "no value"
"""Label of the items that have no value in a classification."""


# ------------------------------------------------------------------------------------------------- classes
def _number(x: float) -> str:
    return f"{x:g}"


def classes_from_edges(
    values, edges, unit: str = "", missing: str = MISSING
) -> pd.Categorical:
    """Cut numbers into ordered classes at the given limits (intervals closed on the left).

    ``edges = [350, 2000]`` with ``unit = "m"`` gives the classes ``< 350 m``, ``350–2000 m`` and ``> 2000 m``.
    A value equal to an edge goes to the class above it: 2000 m is in ``> 2000 m``, which holds the values from
    the last edge up, and ``350–2000 m`` holds 350 m but not 2000 m. Values that are not finite get the label
    ``missing``, which is a category only when it occurs.
    """
    v = np.asarray(values, dtype=float)
    e = np.asarray(edges, dtype=float)
    if (
        e.ndim != 1
        or len(e) == 0
        or not np.all(np.isfinite(e))
        or np.any(np.diff(e) <= 0)
    ):
        raise ValueError(
            "edges must be a non-empty, strictly increasing list of finite numbers"
        )
    u = f" {unit}" if unit else ""
    names = [f"< {_number(e[0])}{u}"]
    names += [f"{_number(a)}–{_number(b)}{u}" for a, b in zip(e[:-1], e[1:])]
    names += [f"> {_number(e[-1])}{u}"]
    finite = np.isfinite(v)
    index = np.searchsorted(e, np.where(finite, v, e[0]), side="right")
    labels = np.where(finite, np.array(names, dtype=object)[index], missing)
    return pd.Categorical(
        labels, categories=names + ([missing] if (~finite).any() else []), ordered=True
    )


def classes_from_quantiles(
    values, n_classes: int = 3, unit: str = "", digits: int = 3, missing: str = MISSING
) -> pd.Categorical:
    """Cut numbers into ``n_classes`` classes of equal size (terciles by default); see :func:`classes_from_edges`.

    The limits are the quantiles of the finite values, rounded to ``digits`` significant digits.
    """
    if n_classes < 2:
        raise ValueError("n_classes must be at least 2")
    v = np.asarray(values, dtype=float)
    if np.isfinite(v).sum() < n_classes:
        raise ValueError("not enough finite values")
    q = np.nanquantile(v, np.arange(1, n_classes) / n_classes)
    q = np.array([float(f"{x:.{digits}g}") for x in q])
    if np.any(np.diff(q) <= 0):
        raise ValueError(
            "the quantiles are not distinct: use fewer classes or classes_from_edges"
        )
    return classes_from_edges(v, q, unit=unit, missing=missing)


def merge_small_classes(
    labels, min_size: int, missing: str = MISSING, joiner: str = ", "
) -> pd.Categorical:
    """Merge the classes with fewer than ``min_size`` items into one class named after them.

    The ``missing`` label is never merged. With one small class or none the labels are returned unchanged.
    """
    c = _categorical(labels)
    sizes = c.value_counts()
    small = [k for k in c.categories if k != missing and sizes[k] < min_size]
    if len(small) < 2:
        return c
    name = joiner.join(str(k) for k in small)
    order = [k for k in c.categories if k not in small and k != missing] + [name]
    order += [missing] if missing in c.categories else []
    out = np.array(
        [name if x in small else x for x in np.asarray(c, dtype=object)], dtype=object
    )
    return pd.Categorical(out, categories=order, ordered=True)


def _categorical(labels) -> pd.Categorical:
    if isinstance(labels, pd.Series):
        labels = labels.values
    if isinstance(labels, pd.Categorical):
        return labels
    a = np.asarray(labels, dtype=object)
    return pd.Categorical(a, categories=list(pd.unique(a[pd.notna(a)])))


# ------------------------------------------------------------------------------------------ dependence matrix
@dataclass
class DependenceMatrix:
    """Row percentages of every class against every class; made by :func:`dependence_matrix`.

    Attributes
    ----------
    rows, columns : list of (classification, class)
    counts : ndarray (rows, columns)
        Number of items in both classes.
    row_size : ndarray (rows,)
        Number of items of each row class.
    percent : ndarray (rows, columns)
        ``100 * counts / row_size``; NaN for an empty row class.
    base_percent : ndarray (columns,)
        Share of all items in each column class, the reference for every row.
    groups : ndarray (rows, columns) or None
        Number of distinct groups (deployment networks) among the items of the cell.
    n_items : int
    """

    rows: list
    columns: list
    counts: np.ndarray
    row_size: np.ndarray
    percent: np.ndarray
    base_percent: np.ndarray
    groups: np.ndarray | None
    n_items: int

    @property
    def difference(self) -> np.ndarray:
        """Percentage of the row class in the column class minus the share of all items (percentage points)."""
        return self.percent - self.base_percent[None, :]

    @property
    def same_classification(self) -> np.ndarray:
        """True where the row class and the column class belong to the same classification."""
        return np.equal.outer([r[0] for r in self.rows], [c[0] for c in self.columns])

    def frame(self, what: str = "percent") -> pd.DataFrame:
        """One of ``percent``, ``counts``, ``groups`` or ``difference`` as a labelled table."""
        values = getattr(self, what)
        if values is None:
            raise ValueError("the matrix was made without groups")
        index = pd.MultiIndex.from_tuples(self.rows, names=["classification", "class"])
        columns = pd.MultiIndex.from_tuples(
            self.columns, names=["classification", "class"]
        )
        return pd.DataFrame(values, index=index, columns=columns)

    def long(self) -> pd.DataFrame:
        """One line per pair of classes of different classifications, with counts, percentage and reference."""
        out = []
        col_size = {
            c: n
            for c, n in zip(
                self.columns, np.round(self.base_percent * self.n_items / 100)
            )
        }
        for i, r in enumerate(self.rows):
            for j, c in enumerate(self.columns):
                if r[0] == c[0]:
                    continue
                out.append(
                    dict(
                        y_classification=r[0],
                        y=r[1],
                        x_classification=c[0],
                        x=c[1],
                        n_y=int(self.row_size[i]),
                        n_x=int(col_size[c]),
                        n_both=int(self.counts[i, j]),
                        groups=None if self.groups is None else int(self.groups[i, j]),
                        percent=self.percent[i, j],
                        base_percent=self.base_percent[j],
                        difference=self.percent[i, j] - self.base_percent[j],
                    )
                )
        return pd.DataFrame(out)


def dependence_matrix(
    classes: Mapping[str, object],
    groups=None,
    rows=None,
    columns=None,
    missing: str | None = None,
) -> DependenceMatrix:
    """Dependence matrix of several classifications of the same items.

    Parameters
    ----------
    classes : mapping of name to labels
        One array of labels per classification, all of the same length. A ``pandas.Categorical`` keeps its order
        of classes; other arrays are ordered by first appearance. Items whose label is NaN or None are in no class.
    groups : array_like, optional
        Group of each item (the deployment network). When given, the number of groups behind each cell is returned.
    rows, columns : list of names, optional
        Classifications on the rows and on the columns (all of them by default).
    missing : str, optional
        A label to leave out as a class (for example :data:`MISSING`); by default every label is a class.

    Returns
    -------
    DependenceMatrix
    """
    cats = {k: _categorical(v) for k, v in classes.items()}
    n = {len(c) for c in cats.values()}
    if len(n) != 1:
        raise ValueError("every classification must have one label per item")
    n = n.pop()
    if groups is not None:
        groups = np.asarray(groups, dtype=object)
        if len(groups) != n:
            raise ValueError("groups must have one value per item")

    def elements(names):
        out, masks = [], []
        for k in names:
            for cls in cats[k].categories:
                if missing is not None and cls == missing:
                    continue
                out.append((k, cls))
                masks.append(np.asarray(cats[k] == cls))
        return out, np.array(masks, dtype=bool).reshape(len(out), n)

    r_el, r_mask = elements(list(cats) if rows is None else rows)
    c_el, c_mask = elements(list(cats) if columns is None else columns)
    counts = (r_mask[:, None, :] & c_mask[None, :, :]).sum(-1)
    size = r_mask.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        percent = 100.0 * counts / size[:, None]
    n_groups = None
    if groups is not None:
        n_groups = np.array([[len(set(groups[r & c])) for c in c_mask] for r in r_mask])
    return DependenceMatrix(
        r_el, c_el, counts, size, percent, 100.0 * c_mask.sum(1) / n, n_groups, n
    )


def difference_test(matrix: DependenceMatrix) -> pd.DataFrame:
    """Fisher's exact test of every pair of classes against independence, with Benjamini-Hochberg q values.

    Returns :meth:`DependenceMatrix.long` with the columns ``p_fisher`` and ``q``. The test counts items, not
    groups: gauges of one network are not independent, so a small q is necessary for a link, not sufficient.
    """
    from scipy.stats import fisher_exact

    t = matrix.long()
    p = np.empty(len(t))
    for i, r in enumerate(t.itertuples()):
        a, b, c = r.n_both, r.n_y - r.n_both, r.n_x - r.n_both
        p[i] = fisher_exact([[a, b], [c, matrix.n_items - a - b - c]])[1]
    order = np.argsort(p)
    q = p[order] * len(p) / (np.arange(len(p)) + 1)
    out = np.empty(len(p))
    out[order] = np.minimum.accumulate(q[::-1])[::-1]
    t["p_fisher"] = p
    t["q"] = np.minimum(out, 1.0)
    return t


# -------------------------------------------------------------------------------- links between classifications
def _codes(labels, missing):
    c = _categorical(labels)
    codes = np.asarray(c.codes).copy()
    if missing is not None and missing in c.categories:
        codes[codes == list(c.categories).index(missing)] = -1
    return codes


def _entropy(*codes) -> float:
    """Entropy (nats) of the joint distribution of integer codes."""
    joint = np.zeros(len(codes[0]), dtype=np.int64)
    for x in codes:
        joint = joint * (int(x.max()) + 1) + x
    n = np.bincount(joint)
    p = n[n > 0] / n.sum()
    return float(-(p * np.log(p)).sum())


def _pair(a, b, missing):
    x, y = _codes(a, missing), _codes(b, missing)
    if len(x) != len(y):
        raise ValueError("the two classifications must have the same length")
    ok = (x >= 0) & (y >= 0)
    return pd.factorize(x[ok])[0], pd.factorize(y[ok])[0], ok


def cramers_v(a, b, missing: str | None = MISSING) -> float:
    """Bias-corrected Cramer's V between two classifications, over the items that have a value in both.

    0 for independent labels, 1 when each class of one lies in one class of the other. The correction of Bergsma
    (2013) removes the positive bias of the plain statistic for small tables. NaN when either has one class only.
    """
    x, y, _ = _pair(a, b, missing)
    table = pd.crosstab(x, y).values.astype(float)
    if min(table.shape) < 2:
        return float("nan")
    n = table.sum()
    expected = np.outer(table.sum(1), table.sum(0)) / n
    phi2 = ((table - expected) ** 2 / expected).sum() / n
    r, k = table.shape
    phi2c = max(0.0, phi2 - (k - 1) * (r - 1) / (n - 1))
    rc, kc = r - (r - 1) ** 2 / (n - 1), k - (k - 1) ** 2 / (n - 1)
    return float(np.sqrt(phi2c / min(kc - 1, rc - 1)))


def theils_u(a, b, missing: str | None = MISSING) -> float:
    """Share of the uncertainty of ``a`` that is removed by knowing ``b`` (0 to 1; not symmetric)."""
    x, y, _ = _pair(a, b, missing)
    hx = _entropy(x)
    if hx <= 0:
        return float("nan")
    return float((hx + _entropy(y) - _entropy(x, y)) / hx)


def association_table(
    classes: Mapping[str, object], missing: str | None = MISSING
) -> pd.DataFrame:
    """Bias-corrected Cramer's V of every pair of classifications (a symmetric table with ones on the diagonal)."""
    names = list(classes)
    v = pd.DataFrame(np.eye(len(names)), index=names, columns=names)
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            v.loc[a, b] = v.loc[b, a] = cramers_v(classes[a], classes[b], missing)
    return v


def fixed_by_group(labels, groups, missing: str | None = MISSING) -> float:
    """Share of the uncertainty of a classification that the group (the network) alone removes (0 to 1).

    1 means that every network lies in one class: the classification is then a list of networks.
    """
    return theils_u(labels, groups, missing)


def within_group_link(
    a,
    b,
    groups,
    n_shuffles: int = 500,
    seed: int = 0,
    min_entropy: float = 0.05,
    missing: str | None = MISSING,
) -> dict:
    """Link between two classifications that is left inside the groups (networks).

    The conditional mutual information of ``a`` and ``b`` given the group is compared with its values when ``b``
    is shuffled inside each group, which keeps what every group contains and breaks any link inside it.

    Returns a dict with ``link`` (observed minus shuffled mean, divided by the smaller of the two entropies inside
    the groups; 0 = no link inside the groups, 1 = one fixes the other inside them), ``p_value`` (share of shuffles
    that reach the observed value) and ``entropy_min``. ``link`` and ``p_value`` are NaN when one classification
    hardly varies inside the groups (``entropy_min < min_entropy``): the question can then not be asked.
    """
    x, y, ok = _pair(a, b, missing)
    g = pd.factorize(np.asarray(groups, dtype=object)[ok])[0]
    h_g = _entropy(g)
    hx, hy = _entropy(x, g) - h_g, _entropy(y, g) - h_g
    low = min(hx, hy)
    if low < min_entropy:
        return dict(link=float("nan"), p_value=float("nan"), entropy_min=low)

    def information(yy):
        return hx + _entropy(yy, g) - _entropy(x, yy, g)

    observed = information(y)
    rng = np.random.default_rng(seed)
    order = np.argsort(g, kind="stable")
    blocks = np.split(order, np.flatnonzero(np.diff(g[order])) + 1)
    null = np.empty(n_shuffles)
    for i in range(n_shuffles):
        yy = y.copy()
        for block in blocks:
            yy[block] = y[rng.permutation(block)]
        null[i] = information(yy)
    return dict(
        link=max(0.0, (observed - null.mean()) / low),
        # a shuffle that reproduces the observed table can differ from it by rounding
        p_value=float((1 + (null >= observed - 1e-12).sum()) / (n_shuffles + 1)),
        entropy_min=low,
    )
