# SPDX-License-Identifier: GPL-3.0-only
"""Spectrum groups: grouping of seafloor pressure gauges from the shape of their spectra, and checks of the grouping.

Method 1 (the grouping)
    Two features per gauge from its median spectrum inside the usable band, the differences between the mean levels
    (dB) of three period bands ``A``, ``B`` and ``C``::

        F1 = mean level in A - mean level in B
        F2 = mean level in B - mean level in C

    With the default bands (A 3-10 s, B 10-20 s, C 20-28 s) F1 contrasts the secondary microseism with the swell band
    and F2 the swell band with the start of the noise notch. They are differences of levels, so a gain error of a
    gauge, which adds the same number of dB at every period, cancels. A band counts only when at least 80 % of its
    periods lie inside the usable band of the gauge. The features are standardised (mean 0, standard deviation 1,
    over the grouped gauges) and grouped with k-means.

Method 2 (a check with another input and another algorithm)
    No feature. For each gauge, the distribution of its window levels (here the quantiles 5 to 95 %) at each period
    of the band, shifted by one number per gauge so that the gain cancels. The distance between two gauges is the mean
    absolute difference of their quantiles, averaged over the periods (the 1-Wasserstein distance between the two
    distributions). The grouping is k-medoids on this distance matrix.

Checks
    Silhouette, stability under resampling (adjusted Rand index of the grouping of the full set with the grouping
    refitted on resampled gauges), stability when one network is left out, agreement of the two methods, other
    methods on the same features, and how well one site variable alone predicts the group (logistic regression, one
    network left out at a time).

scikit-learn is needed for k-means, the silhouette, the adjusted Rand index and the location study; it is an optional
dependency (``pip install "seafloor-compy[groups]"``) imported only when such a function is called.
"""

from __future__ import annotations

import warnings

import numpy as np

DEFAULT_BANDS_S = {"A": (3.0, 10.0), "B": (10.0, 20.0), "C": (20.0, 28.0)}
"""Period bands (s) of the features: A secondary microseism, B swell band, C start of the noise notch."""


def _sklearn():
    try:
        import sklearn  # noqa: F401
    except ImportError as exc:  # pragma: no cover - exercised only without scikit-learn
        raise ImportError(
            "this function needs scikit-learn: pip install 'seafloor-compy[groups]'"
        ) from exc


# ---------------------------------------------------------------------------------------------------- method 1
def band_mean_level(
    periods_s, level_db, band_s: tuple[float, float], min_fraction: float = 0.8
) -> float:
    """Mean level (dB) of a spectrum between two periods, NaN if less than ``min_fraction`` of the band is usable.

    ``periods_s`` and ``level_db`` are one-dimensional; levels outside the usable band of the gauge are NaN.
    """
    p = np.asarray(periods_s, dtype=float)
    y = np.asarray(level_db, dtype=float)
    if p.ndim != 1 or y.shape != p.shape:
        raise ValueError(
            "periods_s and level_db must be one-dimensional arrays of the same length"
        )
    if not 0 < min_fraction <= 1:
        raise ValueError("min_fraction must be in (0, 1]")
    inside = (p >= band_s[0]) & (p <= band_s[1])
    if not inside.any() or np.isfinite(y[inside]).mean() < min_fraction:
        return float("nan")
    return float(np.nanmean(y[inside]))


def level_difference_features(
    periods_s, spectra_db, bands_s=None, min_fraction: float = 0.8
) -> np.ndarray:
    """The two features F1 = level(A) - level(B) and F2 = level(B) - level(C) of every spectrum, in dB.

    Parameters
    ----------
    periods_s : array_like, shape (n_periods,)
    spectra_db : array_like, shape (n_gauges, n_periods)
        Median spectrum of each gauge; NaN outside its usable band.
    bands_s : mapping of three (lower, upper) period pairs, optional
        Bands A, B, C in this order; :data:`DEFAULT_BANDS_S` by default.
    min_fraction : float
        Share of a band that must be usable.

    Returns
    -------
    ndarray, shape (n_gauges, 2)
        NaN in a row when one of the three bands is not usable.
    """
    bands = list((DEFAULT_BANDS_S if bands_s is None else bands_s).values())
    if len(bands) != 3:
        raise ValueError("three bands are needed")
    spectra = np.atleast_2d(np.asarray(spectra_db, dtype=float))
    levels = np.array(
        [
            [band_mean_level(periods_s, y, b, min_fraction) for b in bands]
            for y in spectra
        ]
    )
    return np.column_stack([levels[:, 0] - levels[:, 1], levels[:, 1] - levels[:, 2]])


def standardise(features):
    """Standardise each column: ``(x - mean) / standard deviation`` (population standard deviation, ``ddof=0``).

    Returns ``(z, mean, std)``. Rows with a NaN are not allowed: select the gauges with finite features first.
    """
    x = np.asarray(features, dtype=float)
    if x.ndim != 2 or not np.isfinite(x).all():
        raise ValueError("features must be a two-dimensional array without NaN")
    mean, std = x.mean(axis=0), x.std(axis=0)
    if np.any(std == 0):
        raise ValueError("a feature has zero spread")
    return (x - mean) / std, mean, std


def order_groups_by_depth(labels, depth_m) -> np.ndarray:
    """Renumber the groups 0, 1, ... by the median water depth of their gauges, shallowest first.

    Gauges without a finite depth are left out of the medians with a warning; a group with no finite depth is an
    error.
    """
    lab = np.asarray(labels)
    depth = np.asarray(depth_m, dtype=float)
    if lab.shape != depth.shape:
        raise ValueError("labels and depth_m must have the same shape")
    known = np.isfinite(depth)
    if not known.all():
        # one NaN would make its group's median NaN, and argsort would rank that group deepest
        warnings.warn(
            f"{int((~known).sum())} gauge(s) without a depth are left out of the group medians",
            stacklevel=2,
        )
    groups = np.unique(lab)
    if any(not known[lab == g].any() for g in groups):
        raise ValueError("a group has no gauge with a finite depth")
    rank = np.argsort(
        np.argsort([np.median(depth[(lab == g) & known]) for g in groups])
    )
    return rank[np.searchsorted(groups, lab)]


def kmeans_groups(
    z, k: int = 3, depth_m=None, n_init: int = 50, seed: int = 0
) -> np.ndarray:
    """k-means grouping of the standardised features ``z`` (scikit-learn, ``n_init`` starts, fixed ``seed``).

    With ``depth_m`` the groups are renumbered by median depth (:func:`order_groups_by_depth`).
    """
    _sklearn()
    from sklearn.cluster import KMeans

    z = np.asarray(z, dtype=float)
    if z.ndim != 2 or len(z) < k:
        raise ValueError("z must be two-dimensional with at least k rows")
    labels = KMeans(k, n_init=n_init, random_state=seed).fit_predict(z)
    return labels if depth_m is None else order_groups_by_depth(labels, depth_m)


def adjusted_rand_index(labels_a, labels_b) -> float:
    """Adjusted Rand index of two groupings (1: identical; about 0: no more agreement than chance)."""
    _sklearn()
    from sklearn.metrics import adjusted_rand_score

    return float(adjusted_rand_score(labels_a, labels_b))


def bootstrap_stability(
    z, k: int, reference=None, n_boot: int = 100, n_init: int = 5, seed: int = 0
) -> float:
    """Median adjusted Rand index between the grouping of all gauges and groupings refitted on bootstrap resamples.

    Each resample draws ``n`` gauges with replacement, refits k-means, and groups all gauges with the refitted centres.
    ``reference`` defaults to the k-means grouping of all gauges (50 starts, seed 0).
    """
    _sklearn()
    from sklearn.cluster import KMeans

    z = np.asarray(z, dtype=float)
    n = len(z)
    ref = kmeans_groups(z, k) if reference is None else np.asarray(reference)
    rng = np.random.default_rng(seed)
    scores = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        fit = KMeans(k, n_init=n_init, random_state=int(rng.integers(1e9))).fit(z[idx])
        scores.append(adjusted_rand_index(ref, fit.predict(z)))
    return float(np.median(scores))


def leave_one_network_out_stability(
    z, k: int, networks, reference=None, min_gauges: int = 5, n_init: int = 5
) -> np.ndarray:
    """Adjusted Rand index of the full grouping against the grouping refitted without one network, for each network.

    Networks with fewer than ``min_gauges`` gauges are skipped and have no entry. A low value means that the groups
    depend on one network. Returns one value per network with at least ``min_gauges`` gauges, in the order of
    ``numpy.unique(networks)`` restricted to those networks: when a network is skipped, the positions no longer
    match ``numpy.unique(networks)``.
    """
    _sklearn()
    from sklearn.cluster import KMeans

    z = np.asarray(z, dtype=float)
    nets = np.asarray(networks)
    if nets.shape != (len(z),):
        raise ValueError("networks must have one value per row of z")
    ref = kmeans_groups(z, k) if reference is None else np.asarray(reference)
    scores = []
    for net in np.unique(nets):
        if (nets == net).sum() >= min_gauges:
            fit = KMeans(k, n_init=n_init, random_state=0).fit(z[nets != net])
            scores.append(adjusted_rand_index(ref, fit.predict(z)))
    return np.array(scores)


# ---------------------------------------------------------------------------------------------------- method 2
def quantiles_from_histogram(
    counts, db_edges, quantiles, valid=None, min_count: int = 28
) -> np.ndarray:
    """Quantiles of the level distribution at each period of one gauge, from a histogram of window levels.

    Parameters
    ----------
    counts : array_like, shape (n_periods, n_bins)
        Number of windows in each level bin at each period.
    db_edges : array_like, shape (n_bins + 1,)
        Bin edges (dB).
    quantiles : array_like
        Probabilities in (0, 1), for example ``numpy.linspace(0.05, 0.95, 19)``.
    valid : array_like of bool, shape (n_periods,), optional
        Periods inside the usable band of the gauge; the others give NaN.
    min_count : int
        Periods with fewer windows give NaN (28 windows are 42 h of 3-hour windows).

    Returns
    -------
    ndarray, shape (n_periods, n_quantiles)
        Linear interpolation of the cumulative distribution over the bin edges.
    """
    h = np.asarray(counts, dtype=float)
    edges = np.asarray(db_edges, dtype=float)
    q = np.asarray(quantiles, dtype=float)
    if h.ndim != 2 or edges.shape != (h.shape[1] + 1,):
        raise ValueError(
            "counts must be (n_periods, n_bins) and db_edges (n_bins + 1,)"
        )
    if np.any((q <= 0) | (q >= 1)):
        raise ValueError("quantiles must lie strictly between 0 and 1")
    good = h.sum(axis=1) >= min_count
    if valid is not None:
        good &= np.asarray(valid, dtype=bool)
    cumulative = np.cumsum(h, axis=1)
    cumulative /= np.maximum(cumulative[:, -1:], 1)
    out = np.full((h.shape[0], len(q)), np.nan)
    for j in np.flatnonzero(good):
        out[j] = np.interp(q, np.r_[0.0, cumulative[j]], edges)
    return out


def remove_level_offset(quantiles, reference=None) -> np.ndarray:
    """Subtract from one gauge's quantiles the mean over periods of its middle quantile, so that a gain error cancels.

    ``quantiles`` has shape (n_periods, n_quantiles); a copy is returned. The offset is taken over the periods of
    ``reference`` (a mask or indices; default every period). Offsets of two gauges are comparable only when they
    come from the same periods, so a gauge without a value at every reference period gets all NaN: leave it out, or
    pass a ``reference`` that all gauges cover.
    """
    q = np.array(quantiles, dtype=float)
    if q.ndim != 2:
        raise ValueError("quantiles must be (n_periods, n_quantiles)")
    middle = q[:, q.shape[1] // 2]
    if reference is not None:
        middle = middle[reference]
    if not (middle.size and np.isfinite(middle).all()):
        return np.full(q.shape, np.nan)
    q -= middle.mean()
    return q


def wasserstein_distance_matrix(quantiles) -> np.ndarray:
    """Distances between gauges from their level quantiles: mean absolute difference over quantiles and periods.

    ``quantiles`` has shape (n_gauges, n_periods, n_quantiles) with NaN where a gauge has no value; periods with a NaN
    in either gauge are ignored. The matrix is made symmetric by averaging with its transpose.
    """
    q = np.asarray(quantiles, dtype=float)
    if q.ndim != 3:
        raise ValueError("quantiles must be (n_gauges, n_periods, n_quantiles)")
    n = len(q)
    d = np.empty((n, n))
    with warnings.catch_warnings():
        warnings.simplefilter(
            "ignore", RuntimeWarning
        )  # a gauge without values gives all-NaN slices, reported below
        for i in range(n):
            d[i] = np.nanmean(np.nanmean(np.abs(q - q[i]), axis=2), axis=1)
    if np.isnan(d).any():
        raise ValueError(
            "two gauges have no period in common (remove_level_offset returns all NaN for a gauge that lacks a "
            "reference period)"
        )
    return (d + d.T) / 2


def kmedoids(distance, k: int, n_init: int = 30, seed: int = 0):
    """k-medoids on a distance matrix (alternating assignment and update, k-means++ style starts).

    Returns ``(medoids, labels)``: the row index of the medoid of each group and the group of every row. The best of
    ``n_init`` random starts (lowest total distance to the medoids) is kept.
    """
    d = np.asarray(distance, dtype=float)
    if d.ndim != 2 or d.shape[0] != d.shape[1] or len(d) < k:
        raise ValueError("distance must be a square matrix with at least k rows")
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(n_init):
        medoids = [int(rng.integers(len(d)))]
        for _ in range(k - 1):
            nearest = d[:, medoids].min(axis=1) ** 2
            medoids.append(int(rng.choice(len(d), p=nearest / nearest.sum())))
        medoids = np.array(medoids)
        for _ in range(100):
            labels = d[:, medoids].argmin(axis=1)
            updated = medoids.copy()
            for c in range(k):
                members = np.flatnonzero(labels == c)
                updated[c] = members[d[np.ix_(members, members)].sum(axis=1).argmin()]
            if np.array_equal(updated, medoids):
                break
            medoids = updated
        labels = d[:, medoids].argmin(axis=1)
        cost = d[np.arange(len(d)), medoids[labels]].sum()
        if best is None or cost < best[0]:
            best = (cost, medoids, labels)
    return best[1], best[2]


# ---------------------------------------------------------------------------------------------------- checks
def select_number_of_groups(z, networks, ks=range(2, 7), distance=None) -> list[dict]:
    """Quality of the grouping for each number of groups: silhouette, bootstrap and leave-one-network-out stability.

    With a ``distance`` matrix (method 2) the same is computed for k-medoids: its silhouette, its stability over 40
    random subsamples of 80 % of the gauges, and its agreement with k-means. All random numbers are seeded from ``k``
    so that the results repeat.

    Returns one dictionary per ``k`` with the keys ``k``, ``silhouette``, ``boot``, ``lono_median``, ``lono_min`` and,
    with a distance matrix, ``silhouette2``, ``boot2``, ``agree``.
    """
    _sklearn()
    from sklearn.metrics import silhouette_score

    z = np.asarray(z, dtype=float)
    out = []
    for k in ks:
        km = kmeans_groups(z, k)
        lono = leave_one_network_out_stability(z, k, networks, reference=km)
        row = dict(
            k=int(k),
            silhouette=float(silhouette_score(z, km)),
            boot=bootstrap_stability(z, k, reference=km, seed=k),
            lono_median=float(np.median(lono)),
            lono_min=float(np.min(lono)),
        )
        if distance is not None:
            d = np.asarray(distance, dtype=float)
            n = len(d)
            _, lab = kmedoids(d, k)
            rng = np.random.default_rng(100 + k)
            scores = []
            for t in range(40):
                idx = rng.choice(n, int(0.8 * n), replace=False)
                med_b, _ = kmedoids(d[np.ix_(idx, idx)], k, n_init=5, seed=t)
                scores.append(adjusted_rand_index(lab, d[:, idx[med_b]].argmin(axis=1)))
            row.update(
                silhouette2=float(silhouette_score(d, lab, metric="precomputed")),
                boot2=float(np.median(scores)),
                agree=adjusted_rand_index(km, lab),
            )
        out.append(row)
    return out


def alternative_partitions(
    z, reference, k: int = 3, hdbscan_sizes=(10, 20, 30)
) -> dict:
    """Other methods on the same features: Ward clustering, a Gaussian mixture and HDBSCAN.

    Returns the adjusted Rand index of Ward and of the Gaussian mixture against ``reference`` and, for each minimum
    cluster size, the number of groups HDBSCAN finds on its own and its number of outliers (needs scikit-learn 1.3).
    """
    _sklearn()
    from sklearn.cluster import HDBSCAN, AgglomerativeClustering
    from sklearn.mixture import GaussianMixture

    z = np.asarray(z, dtype=float)
    ref = np.asarray(reference)
    hdb = []
    for size in hdbscan_sizes:
        with warnings.catch_warnings():
            warnings.simplefilter(
                "ignore", FutureWarning
            )  # scikit-learn 1.9 announces a new default of ``copy``
            found = HDBSCAN(min_cluster_size=size).fit_predict(z)
        hdb.append(
            dict(
                min_size=int(size),
                groups=int(len(set(found)) - (-1 in found)),
                outliers=int((found == -1).sum()),
            )
        )
    return dict(
        ward=adjusted_rand_index(
            ref, AgglomerativeClustering(k, linkage="ward").fit_predict(z)
        ),
        gaussian_mixture=adjusted_rand_index(
            ref, GaussianMixture(k, n_init=10, random_state=0).fit(z).predict(z)
        ),
        hdbscan=hdb,
    )


def predict_group_from_variable(values, groups, networks) -> dict:
    """How well one site variable alone predicts the group, tested on networks the model has not seen.

    The variable (a column or several columns, for example a dummy-coded category) is standardised and a logistic
    regression is fitted on all networks but one; it then predicts the groups of the left-out network. The share of
    gauges predicted into their own group is returned, with the number of gauges used (rows with a NaN are dropped).
    Compare it with ``max(bincount(groups)) / n``, the share obtained by always guessing the largest group.

    Returns ``{"share": float, "n": int}``.
    """
    _sklearn()
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import LeaveOneGroupOut

    v = np.asarray(values, dtype=float)
    v = v[:, None] if v.ndim == 1 else v
    y = np.asarray(groups)
    nets = np.asarray(networks)
    if not (len(v) == len(y) == len(nets)):
        raise ValueError("values, groups and networks must have the same length")
    ok = np.isfinite(v).all(axis=1)
    v, y, nets = v[ok], y[ok], nets[ok]
    if len(np.unique(nets)) < 2:
        raise ValueError("at least two networks are needed")
    v = (v - v.mean(axis=0)) / (v.std(axis=0) + 1e-9)
    predicted = np.full(len(y), -1)
    for train, test in LeaveOneGroupOut().split(v, y, nets):
        predicted[test] = (
            LogisticRegression(max_iter=2000).fit(v[train], y[train]).predict(v[test])
        )
    return dict(share=float(np.mean(predicted == y)), n=int(ok.sum()))
