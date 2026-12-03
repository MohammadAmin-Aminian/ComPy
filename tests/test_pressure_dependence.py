"""Tests of the dependence analysis of compy_pressure.atlas: dependence, network_skill, thresholds, wave theory.

Every test uses synthetic data with a known answer.
"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from scipy.optimize import brentq

from compy_pressure.atlas import dependence as dep
from compy_pressure.atlas import dependence_figures as dfig
from compy_pressure.atlas import network_skill as ns
from compy_pressure.atlas import swell
from compy_pressure.atlas import thresholds as th

G = 9.81


# -------------------------------------------------------------------------------------------------- classes
def test_classes_from_edges_names_order_and_missing():
    c = dep.classes_from_edges([10, 350, 1999, 2000, 5000, np.nan], [350, 2000], "m")
    assert list(c.categories) == ["< 350 m", "350–2000 m", "> 2000 m", dep.MISSING]
    assert list(c) == [
        "< 350 m",
        "350–2000 m",
        "350–2000 m",
        "> 2000 m",
        "> 2000 m",
        dep.MISSING,
    ]
    assert c.ordered
    assert dep.MISSING not in dep.classes_from_edges([1.0, 2.0], [1.5]).categories


def test_classes_from_edges_rejects_bad_limits():
    for edges in ([], [2, 1], [1, 1], [np.nan]):
        with pytest.raises(ValueError):
            dep.classes_from_edges([1.0, 2.0], edges)


def test_classes_from_quantiles_gives_equal_sizes():
    c = dep.classes_from_quantiles(np.arange(1.0, 301.0), 3)
    sizes = c.value_counts().values
    assert len(c.categories) == 3 and sizes.max() - sizes.min() <= 2
    with pytest.raises(ValueError):
        dep.classes_from_quantiles(np.ones(50), 3)
    with pytest.raises(ValueError):
        dep.classes_from_quantiles([1.0, 2.0, 3.0], 1)


def test_merge_small_classes():
    labels = ["a"] * 10 + ["b"] * 2 + ["c"] * 1 + [dep.MISSING] * 1
    c = dep.merge_small_classes(labels, 5)
    assert list(c.categories) == ["a", "b, c", dep.MISSING]
    assert (c == "b, c").sum() == 3 and (c == dep.MISSING).sum() == 1
    same = dep.merge_small_classes(["a"] * 10 + ["b"] * 2, 5)
    assert list(same.categories) == ["a", "b"]


# ---------------------------------------------------------------------------------------- dependence matrix
def _six_items():
    sensor = ["A", "A", "A", "A", "B", "B"]
    depth = ["shallow", "shallow", "shallow", "deep", "deep", "deep"]
    network = ["n1", "n1", "n2", "n2", "n3", "n3"]
    return dict(sensor=sensor, depth=depth), network


def test_dependence_matrix_known_percentages():
    classes, network = _six_items()
    m = dep.dependence_matrix(classes, groups=network)
    p = m.frame("percent")
    assert p.loc[("sensor", "A"), ("depth", "shallow")] == pytest.approx(75.0)
    assert p.loc[("depth", "shallow"), ("sensor", "A")] == pytest.approx(100.0)
    assert p.loc[("sensor", "B"), ("depth", "shallow")] == 0.0
    assert p.loc[("depth", "deep"), ("sensor", "B")] == pytest.approx(200.0 / 3.0)
    assert m.n_items == 6
    assert dict(zip(m.columns, m.base_percent))[("depth", "shallow")] == pytest.approx(
        50.0
    )
    # a class against itself is 100 %, against another class of its own classification 0 %
    assert p.loc[("sensor", "A"), ("sensor", "A")] == 100.0
    assert p.loc[("sensor", "A"), ("sensor", "B")] == 0.0
    assert m.same_classification.sum() == 8
    # networks behind the cells
    g = m.frame("groups")
    assert g.loc[("sensor", "A"), ("depth", "shallow")] == 2
    assert g.loc[("sensor", "B"), ("depth", "deep")] == 1
    assert m.frame("difference").loc[
        ("sensor", "A"), ("depth", "shallow")
    ] == pytest.approx(25.0)


def test_dependence_matrix_rows_columns_missing_and_errors():
    classes, network = _six_items()
    classes["age"] = ["old", "old", dep.MISSING, dep.MISSING, "young", None]
    m = dep.dependence_matrix(
        classes, rows=["sensor"], columns=["age"], missing=dep.MISSING
    )
    assert m.rows == [("sensor", "A"), ("sensor", "B")]
    assert m.columns == [("age", "old"), ("age", "young")]
    assert m.percent[0].tolist() == [50.0, 0.0]
    assert m.percent[1].tolist() == [
        0.0,
        50.0,
    ]  # the item without a label is in no class
    with pytest.raises(ValueError):
        m.frame("groups")
    with pytest.raises(ValueError):
        dep.dependence_matrix(dict(a=[1, 2], b=[1, 2, 3]))
    with pytest.raises(ValueError):
        dep.dependence_matrix(dict(a=[1, 2]), groups=[1, 2, 3])


def test_long_table_and_difference_test():
    rng = np.random.default_rng(0)
    a = rng.integers(0, 2, 400)
    linked = np.where(rng.random(400) < 0.9, a, 1 - a)
    free = rng.integers(0, 2, 400)
    m = dep.dependence_matrix(dict(a=a, linked=linked, free=free))
    long = m.long()
    assert (
        len(long) == 6 * 4
        and not (long.y_classification == long.x_classification).any()
    )
    row = long[(long.y_classification == "a") & (long.x_classification == "linked")]
    assert (row.n_both <= row.n_y).all() and (row.n_both <= row.n_x).all()
    t = dep.difference_test(m)
    q_linked = t[(t.y_classification == "a") & (t.x_classification == "linked")].q
    q_free = t[(t.y_classification == "a") & (t.x_classification == "free")].q
    assert q_linked.max() < 1e-10 and q_free.min() > 0.01
    assert ((t.q >= t.p_fisher - 1e-15) & (t.q <= 1)).all()


# ------------------------------------------------------------------------------ links between classifications
def test_cramers_v_limits():
    rng = np.random.default_rng(1)
    a = rng.integers(0, 3, 3000)
    assert dep.cramers_v(a, a) == pytest.approx(1.0)
    assert dep.cramers_v(a, np.array(["x", "y", "z"])[a]) == pytest.approx(1.0)
    assert dep.cramers_v(a, rng.integers(0, 4, 3000)) < 0.05
    assert np.isnan(dep.cramers_v(a, np.zeros(3000)))
    with pytest.raises(ValueError):
        dep.cramers_v([1, 2], [1, 2, 3])


def test_cramers_v_leaves_out_missing():
    a = np.array(["x", "y"] * 50, dtype=object)
    b = a.copy()
    b[:10] = dep.MISSING
    assert dep.cramers_v(a, b) == pytest.approx(1.0)
    assert dep.cramers_v(a, b, missing=None) < 1.0


def test_theils_u_is_directional():
    fine = np.arange(400) % 4
    coarse = fine // 2
    assert dep.theils_u(coarse, fine) == pytest.approx(1.0)
    assert dep.theils_u(fine, coarse) == pytest.approx(0.5)
    assert dep.fixed_by_group(coarse, fine) == pytest.approx(1.0)


def test_association_table_is_symmetric():
    rng = np.random.default_rng(2)
    a = rng.integers(0, 3, 500)
    t = dep.association_table(dict(a=a, same=a, other=rng.integers(0, 3, 500)))
    assert np.allclose(t.values, t.values.T) and np.allclose(np.diag(t.values), 1.0)
    assert t.loc["a", "same"] == pytest.approx(1.0) and t.loc["a", "other"] < 0.1


def test_within_group_link_separates_a_link_made_by_the_groups():
    rng = np.random.default_rng(3)
    groups = np.repeat(np.arange(10), 60)
    # (1) both labels follow the group, and nothing else: strong link overall, none inside the groups
    side = groups % 2
    a = np.where(rng.random(600) < 0.85, side, 1 - side)
    b = np.where(rng.random(600) < 0.85, side, 1 - side)
    assert dep.cramers_v(a, b) > 0.3
    r = dep.within_group_link(a, b, groups, n_shuffles=200)
    assert r["link"] < 0.05 and r["p_value"] > 0.01
    # (2) b follows a inside every group
    b2 = np.where(rng.random(600) < 0.95, a, 1 - a)
    r2 = dep.within_group_link(a, b2, groups, n_shuffles=200)
    assert r2["link"] > 0.4 and r2["p_value"] < 0.01
    # (3) a classification that is fixed by the group cannot be asked
    r3 = dep.within_group_link(side, b, groups, n_shuffles=50)
    assert np.isnan(r3["link"]) and r3["entropy_min"] < 0.05


# -------------------------------------------------------------------------------------------- columns, ridge
def test_dummy_columns_and_stack():
    d = ns.dummy_columns(["a", "b", None, "a"])
    assert d.tolist() == [[1, 0], [0, 1], [0, 0], [1, 0]]
    assert ns.stack(np.ones(4), d).shape == (4, 3)
    assert ns.stack().shape == (0, 0)


def test_hinge_columns_fit_a_broken_line_exactly():
    x = np.linspace(0.0, 3.0, 200)
    y = 2.0 * x - 3.0 * np.maximum(x - 1.0, 0) + 4.0 * np.maximum(x - 2.0, 0)
    h = ns.hinge_columns(x, 3, knots=[1.0, 2.0])
    assert h.shape == (200, 3)
    assert np.allclose(h.mean(axis=0), 0, atol=1e-12) and np.allclose(h.std(axis=0), 1)
    assert np.abs(ns.ridge_predict(h, y, h, alpha=1e-10) - y).max() < 1e-6
    x[5] = np.nan
    assert np.isnan(ns.hinge_columns(x)[5]).all()
    with pytest.raises(ValueError):
        ns.hinge_columns([1.0, 2.0, np.nan])


def test_ridge_predict_limits():
    rng = np.random.default_rng(4)
    x = rng.normal(size=(300, 2))
    y = 5.0 + x @ np.array([2.0, -1.0])
    assert np.allclose(ns.ridge_predict(x, y, x, alpha=1e-10), y, atol=1e-6)
    assert np.allclose(ns.ridge_predict(x, y, x, alpha=1e12), y.mean(), atol=1e-6)
    assert np.allclose(ns.ridge_predict(x[:, :0], y, x[:5, :0]), y.mean())


# ------------------------------------------------------------------------------- leave-one-group-out tests
def _networks(n_groups=12, per_group=30, seed=5):
    """Gauges of networks with a network offset (not predictable), a real effect of ``x`` and noise."""
    rng = np.random.default_rng(seed)
    groups = np.repeat(np.arange(n_groups), per_group)
    offset = rng.normal(0, 4.0, n_groups)[groups]
    x = rng.normal(size=len(groups))
    y = 10.0 * x + offset + rng.normal(0, 1.0, len(groups))
    return groups, x, y, offset


def test_level_skill_real_effect_noise_and_network_identity():
    groups, x, y, offset = _networks()
    real = ns.level_skill(x, y, groups)
    assert 0.8 < real.skill < 1.0
    assert real.n == len(y) and real.n_groups == 12
    assert len(real.error) == 12 and (real.error >= 0).all()
    # the mean alone has skill 0 by definition
    assert ns.level_skill(None, y, groups).skill == pytest.approx(0.0)
    # a column of noise does not help
    noise = np.random.default_rng(6).normal(size=len(y))
    assert ns.level_skill(noise, y, groups).skill < 0.02
    # the network itself explains its offset in the sample, but says nothing about a network left out
    net = ns.dummy_columns(groups)
    in_sample = (
        1
        - ((offset - ns.ridge_predict(net, offset, net)) ** 2).sum()
        / ((offset - offset.mean()) ** 2).sum()
    )
    assert in_sample > 0.95
    assert ns.level_skill(net, offset, groups).skill <= 1e-9
    better, worse = real.groups_better_worse(ns.level_skill(None, y, groups))
    assert better == 12 and worse == 0


def test_level_skill_leaves_out_rows_that_are_not_finite():
    groups, x, y, _ = _networks()
    y2, x2 = y.copy(), x.copy()
    y2[:7] = np.nan
    x2[10:15] = np.nan
    assert ns.level_skill(x2, y2, groups).n == len(y) - 12
    with pytest.raises(ValueError):
        ns.level_skill(x, y, np.zeros(len(y)))
    with pytest.raises(ValueError):
        ns.level_skill(x[:-1], y, groups)


def test_level_skill_custom_predict():
    groups, x, y, _ = _networks()
    s = ns.level_skill(x, y, groups, predict=lambda a, b, c: 10.0 * c[:, 0])
    assert s.skill > 0.8


def test_class_skill_known_cases():
    pytest.importorskip("sklearn")
    rng = np.random.default_rng(7)
    groups = np.repeat(np.arange(10), 40)
    x = rng.normal(size=400)
    labels = np.where(x > 0, "high", "low").astype(object)
    s = ns.class_skill(x, labels, groups)
    assert s.accuracy > 0.95 and s.skill > 0.9
    assert 0.4 < s.reference_accuracy < 0.6
    assert ns.class_skill(None, labels, groups).skill == pytest.approx(0.0)
    assert abs(ns.class_skill(rng.normal(size=400), labels, groups).skill) < 0.2
    labels[:5] = None
    assert ns.class_skill(x, labels, groups).n == 395


def test_flexible_level_skill_finds_a_step():
    pytest.importorskip("sklearn")
    rng = np.random.default_rng(8)
    groups = np.repeat(np.arange(8), 40)
    x = rng.uniform(0, 1, 320)
    y = np.where(x > 0.5, 20.0, 0.0) + rng.normal(0, 1, 320)
    forest = ns.flexible_level_skill(x, y, groups, n_trees=50)
    line = ns.level_skill(x, y, groups)
    assert forest.skill > 0.95 > line.skill


def test_forward_selection_picks_the_useful_columns_in_order():
    gains = dict(strong=0.5, weak=0.1, useless=0.001)
    t = ns.forward_selection(
        list(gains), lambda chosen: sum(gains[k] for k in chosen), min_gain=0.01
    )
    assert t.added.tolist() == ["strong", "weak", "(stop)"]
    assert t.score.tolist() == pytest.approx([0.5, 0.6, 0.6])
    assert t.runner_up.tolist() == ["weak", "useless", "useless"]
    assert len(ns.forward_selection(["a"], lambda c: float(len(c)), max_steps=3)) == 1


def test_skill_by_period_finds_the_period_where_a_feature_acts():
    rng = np.random.default_rng(9)
    n, groups = 240, np.repeat(np.arange(8), 30)
    periods = np.array([5.0, 20.0, 100.0])
    depth, sediment = rng.normal(size=n), rng.normal(size=n)
    level = rng.normal(0, 1, (n, 3))
    level[:, 1] += 8.0 * depth
    level[:, 2] += 8.0 * depth + 6.0 * sediment
    usable = np.ones((n, 3), bool)
    usable[:, 0] = (
        groups < 3
    )  # the first period is usable in three networks only: not tested
    t = ns.skill_by_period(
        dict(depth=depth, sediment=sediment), level, usable, groups, periods
    )
    assert sorted(t.period_s.unique()) == [20.0, 100.0]
    s = t.set_index(["feature", "period_s"]).skill
    assert s["depth", 20.0] > 0.9 and abs(s["sediment", 20.0]) < 0.1
    assert 0.4 < s["depth", 100.0] < 0.8
    added = ns.skill_by_period(
        dict(depth=depth, sediment=sediment),
        level,
        usable,
        groups,
        periods,
        base=["depth"],
    )
    a = added.set_index(["feature", "period_s"])
    assert list(added.feature.unique()) == ["sediment"]
    assert abs(a.gain["sediment", 20.0]) < 0.05 and a.gain["sediment", 100.0] > 0.25
    assert a.base_skill["sediment", 100.0] == pytest.approx(s["depth", 100.0])
    # a feature given as a function of the period index
    per_period = ns.skill_by_period(
        dict(f=lambda j: depth * (j == 1)), level, usable, groups, periods
    )
    assert per_period.set_index("period_s").skill[20.0] > 0.9
    with pytest.raises(ValueError):
        ns.skill_by_period(dict(depth=depth), level[:, :2], usable, groups, periods)


def test_between_group_share():
    rng = np.random.default_rng(10)
    groups = np.repeat(np.arange(20), 25)
    means = np.where(
        groups % 2 == 0, 3.0, -3.0
    )  # variance 9 between the groups, 1 inside them
    assert ns.between_group_share(
        means + rng.normal(0, 1, 500), groups
    ) == pytest.approx(0.9, abs=0.05)
    assert ns.between_group_share(rng.normal(0, 1, 500), groups) < 0.05
    assert np.isnan(ns.between_group_share(np.ones(500), groups))
    assert np.isnan(ns.between_group_share(rng.normal(size=5), np.zeros(5)))


def test_within_group_contrast_removes_what_is_common_to_a_network():
    rng = np.random.default_rng(11)
    groups = np.repeat(np.arange(6), 40)
    labels = np.where(np.arange(240) % 2 == 0, "DPG", "APG").astype(object)
    labels[groups >= 4] = "DPG"  # two networks have one sensor type only
    offset = np.array([0.0, 5.0, -5.0, 10.0, 30.0, 40.0])[groups]
    y = offset - 7.0 * (labels == "DPG") + rng.normal(0, 0.5, 240)
    naive = y[labels == "DPG"].mean() - y[labels == "APG"].mean()
    r = ns.within_group_contrast(y, labels, groups, "DPG", "APG")
    assert abs(naive + 7.0) > 5.0  # the plain difference of the means is wrong
    assert r["difference"] == pytest.approx(-7.0, abs=0.3)
    assert r["low"] <= r["difference"] <= r["high"] and r["high"] - r["low"] < 1.0
    assert r["n_groups"] == 4
    assert r["n_first"] == 80 and r["n_second"] == 80
    assert len(r["by_group"]) == 4
    none = ns.within_group_contrast(y, labels, groups, "DPG", "hydrophone")
    assert np.isnan(none["difference"]) and none["n_groups"] == 0


def test_within_group_contrast_with_strata():
    rng = np.random.default_rng(12)
    groups = np.repeat(np.arange(4), 60)
    deep = np.tile(np.repeat([0, 1], 30), 4)
    # the first class is mostly deep, and deep gauges are 20 dB lower: without strata the contrast is biased
    first = np.where(deep == 1, np.arange(240) % 5 != 0, np.arange(240) % 5 == 0)
    labels = np.where(first, "a", "b").astype(object)
    y = -20.0 * deep + 3.0 * first + rng.normal(0, 0.3, 240)
    plain = ns.within_group_contrast(y, labels, groups, "a", "b")
    strat = ns.within_group_contrast(y, labels, groups, "a", "b", strata=deep)
    assert plain["difference"] < -5.0
    assert strat["difference"] == pytest.approx(3.0, abs=0.3)


# -------------------------------------------------------------------------------------------------- limits
def test_best_split_finds_a_step_and_its_gap():
    rng = np.random.default_rng(13)
    x = np.concatenate([rng.uniform(0, 300, 100), rng.uniform(500, 3000, 200)])
    y = np.where(x < 400, 50.0, 0.0) + rng.normal(0, 1, 300)
    s = th.best_split(x, y)
    assert s.lower < 300 < 500 < s.upper + 1e-9 and s.lower < s.threshold < s.upper
    assert s.n_below == 100 and s.n_above == 200
    assert s.explained > 0.99
    assert s.mean_below == pytest.approx(50, abs=0.5) and s.mean_above == pytest.approx(
        0, abs=0.5
    )


def test_best_split_respects_the_smallest_side_and_degenerate_input():
    x = np.arange(100.0)
    y = np.where(x < 3, 100.0, 0.0)
    assert th.best_split(x, y, min_leaf=10).n_below >= 10
    assert th.best_split(x, y, min_leaf=3).n_below == 3
    assert th.best_split(x[:15], y[:15], min_leaf=10) is None
    assert th.best_split(x, np.ones(100)) is None
    assert th.best_split(np.ones(100), x) is None


def test_best_split_groups_and_split_by_period():
    rng = np.random.default_rng(14)
    n, groups = 400, np.repeat(np.arange(10), 40)
    depth = rng.uniform(50, 4000, n)
    periods = np.array([10.0, 20.0, 40.0])
    limits = np.array([300.0, 800.0, 2000.0])
    level = np.where(depth[:, None] < limits[None, :], 40.0, 0.0) + rng.normal(
        0, 1, (n, 3)
    )
    one = th.best_split_groups(depth, level[:, 1], groups, n_boot=50)
    assert one["threshold"] == pytest.approx(800, abs=40) and one["n_groups"] == 10
    assert one["low"] <= one["threshold"] <= one["high"]
    assert one["high"] - one["low"] < 100
    usable = np.ones((n, 3), bool)
    usable[:, 2] = groups < 7
    t = th.split_by_period(depth, level, usable, groups, periods, n_boot=30)
    assert np.allclose(t.threshold, limits, atol=60)
    assert t.n.tolist() == [400, 400, 280]
    assert (
        len(th.split_by_period(depth, level, usable, groups, periods, min_groups=8))
        == 2
    )


def test_tree_rules_and_tree_skill():
    pytest.importorskip("sklearn")
    rng = np.random.default_rng(15)
    n, groups = 480, np.repeat(np.arange(12), 40)
    depth = rng.uniform(0, 4000, n)
    dpg = rng.integers(0, 2, n).astype(float)
    labels = np.where(depth < 1500, "shallow", np.where(dpg == 1, "deep notch", "weak"))
    x = np.column_stack([depth, dpg])
    rules = th.tree_rules(x, labels, ["depth", "DPG"], max_depth=2)
    assert len(rules) == 3 and rules.n.sum() == n and (rules.share > 0.99).all()
    assert set(rules.prediction) == {"shallow", "deep notch", "weak"}
    first = rules[rules.prediction == "shallow"].rule.iloc[0]
    assert (
        first.startswith("depth <= ") and abs(float(first.split("<= ")[1]) - 1500) < 40
    )
    skill, roots = th.tree_skill(x, labels, groups, ["depth", "DPG"], max_depth=2)
    assert skill.accuracy > 0.97 and skill.skill > 0.9 and skill.n_groups == 12
    assert (roots.variable == "depth").all() and len(roots) == 12
    assert np.abs(roots.threshold - 1500).max() < 60
    # levels
    y = np.where(depth < 1500, 40.0, 0.0) + rng.normal(0, 1, n)
    rules = th.tree_rules(x, y, ["depth", "DPG"], task="level", max_depth=1)
    assert len(rules) == 2 and sorted(rules.prediction.round(0)) == [0.0, 40.0]
    skill, _ = th.tree_skill(x, y, groups, ["depth", "DPG"], task="level", max_depth=1)
    assert skill.skill > 0.95 and np.isnan(skill.accuracy)
    with pytest.raises(ValueError):
        th.tree_rules(x, y, ["depth", "DPG"], task="other")


# -------------------------------------------------------------------------------------- linear wave theory
def test_wavenumber_against_an_independent_solution_and_the_limits():
    for period, depth in ((2.0, 5000.0), (15.0, 100.0), (20.0, 345.0), (300.0, 4000.0)):
        omega = 2 * np.pi / period
        exact = brentq(lambda k: G * k * np.tanh(k * depth) - omega**2, 1e-12, 50.0)
        assert swell.wavenumber(period, depth, G) == pytest.approx(exact, rel=1e-10)
    # deep water: k = omega^2 / g; shallow water: k = omega / sqrt(g h)
    assert swell.wavenumber(3.0, 5000.0, G) == pytest.approx(
        (2 * np.pi / 3.0) ** 2 / G, rel=1e-12
    )
    assert swell.wavenumber(3000.0, 10.0, G) == pytest.approx(
        2 * np.pi / 3000.0 / np.sqrt(G * 10.0), rel=1e-4
    )
    k = swell.wavenumber(
        np.array([5.0, 50.0])[None, :], np.array([100.0, 1000.0, 4000.0])[:, None]
    )
    assert k.shape == (3, 2) and (k > 0).all()
    assert swell.relative_depth(20.0, 345.0) == pytest.approx(
        swell.wavenumber(20.0, 345.0) * 345.0
    )
    for bad in ((0.0, 100.0), (10.0, -5.0), (np.nan, 100.0)):
        with pytest.raises(ValueError):
            swell.wavenumber(*bad)


def test_loss_table_matches_the_scalar_function_and_does_not_overflow():
    periods = np.array([1.0, 8.0, 19.0, 100.0])
    depths = np.array([50.0, 345.0, 6000.0])
    table = swell.bottom_pressure_loss_table_db(periods, depths)
    assert table.shape == (3, 4) and np.isfinite(table).all()
    for i, h in enumerate(depths):
        for j, p in enumerate(periods):
            assert table[i, j] == pytest.approx(
                swell.bottom_pressure_loss_db(p, h), rel=1e-9, abs=1e-9
            )
    assert (np.diff(table, axis=0) > 0).all() and (np.diff(table, axis=1) < 0).all()
    with pytest.raises(ValueError):
        swell.bottom_pressure_loss_table_db(periods[None, :], depths)


def test_depth_of_loss_is_the_inverse_of_the_loss():
    for period in (8.0, 19.0, 60.0):
        for loss in (0.5, 6.0, 27.4, 80.0):
            depth = swell.depth_of_loss_m(period, loss)
            assert swell.bottom_pressure_loss_db(period, depth) == pytest.approx(
                loss, rel=1e-9
            )
    assert swell.depth_of_loss_m(10.0, 0.0) == 0.0
    # in deep water the depth of a given loss grows as the period squared
    assert swell.depth_of_loss_m(20.0, 60.0) / swell.depth_of_loss_m(
        10.0, 60.0
    ) == pytest.approx(4.0, rel=1e-3)
    assert swell.depth_of_loss_m(np.array([10.0, 20.0]), 30.0).shape == (2,)
    with pytest.raises(ValueError):
        swell.depth_of_loss_m(10.0, -1.0)


def test_surface_equivalent_removes_the_depth_effect_of_waves():
    periods = np.array([15.0, 30.0, 100.0])
    depths = np.array([100.0, 500.0, 2000.0])
    surface = np.array([70.0, 50.0, 45.0])
    floor_level = surface[None, :] - swell.bottom_pressure_loss_table_db(
        periods, depths
    )
    back = swell.surface_equivalent_db(periods, floor_level, depths)
    assert np.allclose(back, surface[None, :])
    capped = swell.surface_equivalent_db(periods, floor_level, depths, max_loss_db=40.0)
    assert np.isnan(capped[2, 0]) and np.isfinite(capped[0]).all()
    with pytest.raises(ValueError):
        swell.surface_equivalent_db(periods, floor_level[:, :2], depths)


def test_wave_plus_floor_limits():
    assert swell.wave_plus_floor_db(0.0, 60.0, -200.0) == pytest.approx(60.0)
    assert swell.wave_plus_floor_db(300.0, 60.0, -10.0) == pytest.approx(-10.0)
    assert swell.wave_plus_floor_db(70.0, 60.0, -10.0) == pytest.approx(
        -10.0 + 10 * np.log10(2.0)
    )
    assert swell.wave_plus_floor_db(20.0, 60.0, -200.0, slope=0.5) == pytest.approx(
        50.0
    )


def test_fit_wave_plus_floor_recovers_known_values():
    rng = np.random.default_rng(16)
    loss = rng.uniform(0, 150, 400)
    level = swell.wave_plus_floor_db(loss, 72.0, -11.0) + rng.normal(0, 2.0, 400)
    level[:3] = np.nan
    fit = swell.fit_wave_plus_floor(loss, level)
    assert fit["surface_db"] == pytest.approx(72.0, abs=1.0)
    assert fit["floor_db"]["all"] == pytest.approx(-11.0, abs=0.6)
    assert fit["threshold_loss_db"] == pytest.approx(83.0, abs=1.5)
    assert fit["slope"] == 1.0 and fit["n"] == 397
    assert fit["rms_db"] == pytest.approx(2.0, abs=0.3)
    free = swell.fit_wave_plus_floor(loss, level, free_slope=True)
    assert free["slope"] == pytest.approx(1.0, abs=0.05)
    with pytest.raises(ValueError):
        swell.fit_wave_plus_floor(loss[:2], level[3:5])


def test_fit_wave_plus_floor_one_floor_per_class_and_prediction():
    rng = np.random.default_rng(17)
    loss = rng.uniform(0, 150, 600)
    sensor = np.array(["DPG", "APG", "hydrophone"], dtype=object)[
        rng.integers(0, 3, 600)
    ]
    floors = dict(DPG=-15.0, APG=2.0, hydrophone=-5.0)
    level = swell.wave_plus_floor_db(
        loss, 65.0, np.array([floors[s] for s in sensor])
    ) + rng.normal(0, 1.0, 600)
    fit = swell.fit_wave_plus_floor(loss, level, sensor)
    assert fit["surface_db"] == pytest.approx(65.0, abs=0.7)
    for name, value in floors.items():
        assert fit["floor_db"][name] == pytest.approx(value, abs=0.6)
    p = swell.predict_wave_plus_floor(
        fit, np.array([0.0, 200.0, 200.0]), ["DPG", "DPG", "new"]
    )
    assert p[0] == pytest.approx(65.0, abs=0.7)
    assert p[1] == pytest.approx(-15.0, abs=0.6)
    assert p[2] == pytest.approx(np.mean(list(fit["floor_db"].values())))
    one = swell.fit_wave_plus_floor(loss, level)
    assert swell.predict_wave_plus_floor(one, np.array([300.0]))[0] == pytest.approx(
        one["floor_db"]["all"]
    )


def test_wave_plus_floor_skill_on_left_out_networks():
    rng = np.random.default_rng(18)
    groups = np.repeat(np.arange(8), 50)
    depth = np.exp(rng.uniform(np.log(50), np.log(5000), 400))
    loss = swell.bottom_pressure_loss_table_db([20.0], depth)[:, 0]
    sensor = np.where(groups % 2 == 0, "DPG", "APG").astype(object)
    floor = np.where(sensor == "DPG", -15.0, 0.0)
    level = swell.wave_plus_floor_db(loss, 60.0, floor) + rng.normal(0, 2.0, 400)
    one = ns.wave_plus_floor_skill(loss, level, groups)
    two = ns.wave_plus_floor_skill(loss, level, groups, sensor)
    assert one.skill > 0.85 and two.skill > one.skill and two.skill > 0.97
    free = ns.wave_plus_floor_skill(loss, level, groups, sensor, free_slope=True)
    assert free.skill == pytest.approx(two.skill, abs=0.01)


# ------------------------------------------------------------------------------------------------- figures
def test_figures_draw_without_error():
    classes, network = _six_items()
    m = dep.dependence_matrix(classes, groups=network)
    ax = dfig.plot_dependence_matrix(m)
    assert len(ax.texts) >= 12
    plt.close(ax.figure)

    table = pd.DataFrame(
        dict(
            feature=["depth"] * 3 + ["sensor"] * 2,
            period_s=[5.0, 20.0, 100.0, 5.0, 20.0],
            skill=[0.0, 0.9, 0.5, 0.1, 0.4],
            gain=[0.0, 0.1, 0.2, 0.0, 0.1],
        )
    )
    ax = dfig.plot_skill_by_period(table)
    assert [t.get_text() for t in ax.get_yticklabels()] == ["depth", "sensor"]
    plt.close(ax.figure)

    loss = np.linspace(0, 200, 50)
    level = swell.wave_plus_floor_db(loss, 60.0, -10.0)
    ax = dfig.plot_level_against_loss(
        loss, level, fit=swell.fit_wave_plus_floor(loss, level)
    )
    assert ax.get_xlim()[1] >= 120
    plt.close(ax.figure)

    limits = pd.DataFrame(
        dict(
            period_s=[10.0, 20.0],
            threshold=[200.0, 500.0],
            lower=[180.0, 450.0],
            upper=[220.0, 550.0],
            low=[150.0, 400.0],
            high=[260.0, 640.0],
        )
    )
    ax = dfig.plot_depth_limit_by_period(limits)
    low, high = ax.get_ylim()
    assert low > high  # depth increases downwards
    assert ax.get_yscale() == "linear" and ax.get_xscale() == "log"
    plt.close(ax.figure)

    fig, ax = plt.subplots()
    ax.set_xscale("log")
    ax.set_xlim(2, 300)
    dfig.set_period_axis(ax)
    top = dfig.add_frequency_axis(ax)
    assert "Hz" in top.get_xlabel()
    fig.canvas.draw()
    shown = [t.get_text() for t in ax.get_xticklabels() if t.get_text()]
    assert {"2", "5", "10", "100"} <= set(shown) and not any("^" in t for t in shown)
    plt.close(fig)
