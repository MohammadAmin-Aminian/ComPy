# SPDX-License-Identifier: GPL-3.0-only
"""Figures of the dependence analysis: the matrix, skill against period, level against wave loss, depth limits.

Every function draws into a Matplotlib axes (made when none is given) and returns it; none reads or writes a file.
A period axis is logarithmic and gets a frequency axis on the opposite side; a depth axis is linear.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Polygon, Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

INK = "#1a1a1a"
MUTED = "#8a8d93"
FRAME = "#b02a6b"
SEQUENTIAL = LinearSegmentedColormap.from_list(
    "compy_ink", ["#ffffff", "#dfe3ea", "#a9b2c2", "#66718a", "#2b3348", "#10131c"]
)
"""One hue from white to dark: the colour scale of percentages and of skill."""


def _plain_log_axis(axis, steps, fontsize):
    """Ticks at ``steps`` times every power of ten, written as plain numbers (5, 20, 0.05), no minor ticks."""
    ticks = [m * 10.0**e for e in range(-5, 7) for m in steps]
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_minor_locator(NullLocator())
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_tick_params(labelsize=fontsize)


def set_period_axis(ax, fontsize: float = 7.5):
    """Make the x axis a logarithmic period axis with plain tick labels at 1, 2, 3 and 5 times the powers of ten."""
    ax.set_xscale("log")
    _plain_log_axis(ax.xaxis, (1, 2, 3, 5), fontsize)
    return ax


def add_frequency_axis(ax, label: str = "Frequency (Hz)", fontsize: float = 7.5):
    """Frequency axis on top of an axes whose x axis is the period in seconds (ticks at 1, 2, 5 times powers of ten)."""
    top = ax.secondary_xaxis(
        "top",
        functions=(
            lambda p: 1.0 / np.maximum(p, 1e-12),
            lambda f: 1.0 / np.maximum(f, 1e-12),
        ),
    )
    top.set_xlabel(label, fontsize=fontsize)
    _plain_log_axis(top.xaxis, (1, 2, 5), fontsize - 0.5)
    top.tick_params(length=3)
    return top


def _text_colour(rgba) -> str:
    return (
        "white" if 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2] < 0.55 else INK
    )


def plot_dependence_matrix(
    matrix,
    ax=None,
    cell=(0.30, 0.20),
    fontsize: float = 6.5,
    few_groups: int | None = 2,
    reference_row: bool = True,
    missing: str = "no value",
):
    """Draw a :class:`~compy_pressure.atlas.dependence.DependenceMatrix`: one cell per pair of classes.

    The number in a cell is the percentage of the row class that is also in the column class; empty cells have no
    gauge. A first row gives the share of all items in each column class. Blocks of one classification against
    itself are framed. A corner marks a cell of 50 % or more that rests on ``few_groups`` groups or fewer (when the
    matrix has groups). ``cell`` is the width and height of a cell in inches, used when the axes is made here.
    """
    rows, cols = matrix.rows, matrix.columns
    nr, nc = len(rows), len(cols)
    if ax is None:
        left, top = 2.2, 1.5
        fig = plt.figure(figsize=(left + nc * cell[0] + 0.9, top + nr * cell[1] + 0.3))
        ax = fig.add_axes(
            [
                left / fig.get_figwidth(),
                0.3 / fig.get_figheight(),
                nc * cell[0] / fig.get_figwidth(),
                nr * cell[1] / fig.get_figheight(),
            ]
        )
    norm = Normalize(0, 100)
    ax.imshow(
        matrix.percent,
        cmap=SEQUENTIAL,
        norm=norm,
        aspect="auto",
        extent=(0, nc, nr, 0),
        interpolation="nearest",
    )
    same = matrix.same_classification
    for i in range(nr):
        for j in range(nc):
            n, p = matrix.counts[i, j], matrix.percent[i, j]
            if n > 0:
                text = "<1" if p < 0.5 else f"{p:.0f}"
                ax.text(
                    j + 0.5,
                    i + 0.5,
                    text,
                    ha="center",
                    va="center",
                    fontsize=fontsize,
                    color=_text_colour(SEQUENTIAL(norm(p))),
                )
            if few_groups is not None and matrix.groups is not None and not same[i, j]:
                if n > 0 and p >= 50 and matrix.groups[i, j] <= few_groups:
                    ax.add_patch(
                        Polygon(
                            [(j + 0.62, i), (j + 1, i), (j + 1, i + 0.38)],
                            closed=True,
                            facecolor="#e0a100",
                            edgecolor="none",
                            zorder=4,
                        )
                    )
    ax.set_xlim(0, nc)
    ax.set_ylim(nr, 0)
    ax.set_xticks(np.arange(nc + 1), minor=True)
    ax.set_yticks(np.arange(nr + 1), minor=True)
    ax.grid(False, which="major")
    ax.grid(which="minor", color="#d9dbe0", lw=0.4)
    ax.tick_params(which="both", length=0)
    ax.set_xticks(np.arange(nc) + 0.5)
    ax.set_yticks(np.arange(nr) + 0.5)
    ax.xaxis.tick_top()
    ax.set_xticklabels([c[1] for c in cols], rotation=90, fontsize=fontsize + 0.5)
    ax.set_yticklabels(
        [f"{r[1]}   n = {int(n)}" for r, n in zip(rows, matrix.row_size)],
        fontsize=fontsize + 0.5,
    )
    for label, element in list(zip(ax.get_xticklabels(), cols)) + list(
        zip(ax.get_yticklabels(), rows)
    ):
        if element[1] == missing:
            label.set_color(MUTED)
            label.set_fontstyle("italic")

    def edges(elements):
        names = [e[0] for e in elements]
        return [
            i
            for i in range(len(names) + 1)
            if i in (0, len(names)) or names[i] != names[i - 1]
        ]

    er, ec = edges(rows), edges(cols)
    for q in er:
        ax.axhline(q, color="#222222", lw=1.0, zorder=5)
    for q in ec:
        ax.axvline(q, color="#222222", lw=1.0, zorder=5)
    for a, b in zip(er[:-1], er[1:]):
        for c, d in zip(ec[:-1], ec[1:]):
            if rows[a][0] == cols[c][0]:
                ax.add_patch(
                    Rectangle(
                        (c, a),
                        d - c,
                        b - a,
                        facecolor="none",
                        edgecolor=FRAME,
                        linewidth=1.6,
                        zorder=6,
                    )
                )
    for c, d in zip(ec[:-1], ec[1:]):
        ax.text(
            (c + d) / 2,
            nr + 0.35,
            cols[c][0],
            ha="center",
            va="top",
            fontsize=fontsize + 0.8,
            fontweight="bold",
            color=INK,
        )
    if reference_row:
        for j, b in enumerate(matrix.base_percent):
            ax.text(
                j + 0.5,
                -0.18,
                f"{b:.0f}",
                ha="center",
                va="bottom",
                fontsize=fontsize,
                fontweight="bold",
                color=FRAME,
                clip_on=False,
            )
        ax.tick_params(axis="x", pad=fontsize + 6)
        ax.text(
            -0.25,
            -0.18,
            f"all {matrix.n_items}:",
            ha="right",
            va="bottom",
            fontsize=fontsize,
            fontweight="bold",
            color=FRAME,
            clip_on=False,
        )
    for s in ax.spines.values():
        s.set_color("#222222")
    return ax


def plot_skill_by_period(
    table,
    features=None,
    value: str = "skill",
    ax=None,
    vmax: float = 1.0,
    fontsize: float = 7.5,
    colorbar_label: str | None = None,
):
    """Heat map of a table of :func:`compy_pressure.atlas.network_skill.skill_by_period`: features against period.

    ``value`` is the column shown (``skill`` or ``gain``). White is zero or less: no information on a network that
    was left out. Periods that were not tested stay blank (hatched grey). A cell is as wide as the smallest step
    between tested periods (1/8 octave when there is only one).
    """
    features = list(table.feature.unique()) if features is None else list(features)
    periods = np.sort(table.period_s.unique())
    grid = (
        table.pivot(index="feature", columns="period_s", values=value)
        .reindex(index=features, columns=periods)
        .values
    )
    log = np.log(periods)
    width = np.diff(log).min() if len(log) > 1 else np.log(2.0) / 8.0
    edges, columns = [log[0] - width / 2], []  # -1 marks a stretch that was not tested
    for i, x in enumerate(log):
        if x - width / 2 - edges[-1] > 1e-6:
            edges.append(x - width / 2)
            columns.append(-1)
        edges.append(x + width / 2)
        columns.append(i)
    cells = np.full((len(features), len(columns)), np.nan)
    for k, i in enumerate(columns):
        if i >= 0:
            cells[:, k] = grid[:, i]
    if ax is None:
        _, ax = plt.subplots(figsize=(8.0, 0.4 + 0.24 * len(features) + 0.8))
    ax.set_facecolor("#ececee")
    ax.add_patch(
        Rectangle(
            (0, 0),
            1,
            1,
            transform=ax.transAxes,
            facecolor="none",
            edgecolor="#c4c6cb",
            hatch="////",
            linewidth=0,
            zorder=0,
        )
    )
    mesh = ax.pcolormesh(
        np.exp(edges),
        np.arange(len(features) + 1),
        np.ma.masked_invalid(np.clip(cells, 0, None)),
        cmap=SEQUENTIAL,
        vmin=0,
        vmax=vmax,
        shading="flat",
    )
    set_period_axis(ax, fontsize)
    ax.set_ylim(len(features), 0)
    ax.set_yticks(np.arange(len(features)) + 0.5)
    ax.set_yticklabels(features, fontsize=fontsize)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Period (s)", fontsize=fontsize + 0.5)
    ax.grid(False)
    for k in range(1, len(features)):
        ax.axhline(k, color="white", lw=0.8)
    bar = ax.figure.colorbar(mesh, ax=ax, pad=0.012, fraction=0.025)
    bar.set_label(colorbar_label or value, fontsize=fontsize)
    bar.ax.tick_params(labelsize=fontsize - 0.5)
    bar.outline.set_linewidth(0.5)
    return ax


def plot_level_against_loss(
    loss_db,
    level_db,
    fit=None,
    ax=None,
    max_loss_db: float = 120.0,
    fontsize: float = 7.5,
    **scatter,
):
    """Level of every gauge at one period against its theoretical wave loss, with a fitted two-curve model.

    Gauges whose loss exceeds ``max_loss_db`` are drawn at that value (the waves are far under any floor there).
    ``fit`` is a result of :func:`compy_pressure.atlas.swell.fit_wave_plus_floor`; the line drawn uses the mean
    floor. Where the points follow the falling line the seafloor pressure is that of surface waves.
    """
    from .swell import mean_floor_db, wave_plus_floor_db

    if ax is None:
        _, ax = plt.subplots(figsize=(3.4, 2.8))
    x = np.minimum(np.asarray(loss_db, dtype=float), max_loss_db)
    options = dict(s=9, color="#2b3348", alpha=0.75, linewidths=0)
    options.update(scatter)
    ax.scatter(x, level_db, **options)
    if fit is not None:
        grid = np.linspace(0, max_loss_db, 200)
        floor = mean_floor_db(fit["floor_db"])
        ax.plot(
            grid,
            wave_plus_floor_db(grid, fit["surface_db"], floor, fit["slope"]),
            color=FRAME,
            lw=1.4,
        )
    ax.set_xlim(-3, max_loss_db + 3)
    ax.set_xlabel(
        "Loss of wave pressure, surface to seafloor (dB, theory)", fontsize=fontsize
    )
    ax.set_ylabel("Level (dB)", fontsize=fontsize)
    ax.tick_params(labelsize=fontsize - 0.5)
    return ax


def plot_depth_limit_by_period(
    table, ax=None, fontsize: float = 7.5, color: str = "#2b3348"
):
    """Depth limits of :func:`compy_pressure.atlas.thresholds.split_by_period` against period (depth downwards).

    The marker is the limit; the thick bar joins the two gauges it lies between (``lower``, ``upper``); the thin
    bar is the spread when networks are resampled (``low``, ``high``).
    """
    if ax is None:
        _, ax = plt.subplots(figsize=(5.0, 3.6))
    ax.vlines(table.period_s, table.low, table.high, color=color, lw=0.7, alpha=0.6)
    ax.vlines(table.period_s, table.lower, table.upper, color=color, lw=2.4, alpha=0.9)
    ax.plot(
        table.period_s, table.threshold, "o", ms=3.4, color=color, mec="white", mew=0.5
    )
    set_period_axis(ax, fontsize)
    ax.invert_yaxis()
    ax.set_xlabel("Period (s)", fontsize=fontsize + 0.5)
    ax.set_ylabel("Water depth (m)", fontsize=fontsize + 0.5)
    ax.tick_params(axis="y", labelsize=fontsize)
    return ax
