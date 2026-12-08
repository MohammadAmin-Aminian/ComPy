# Dependence analysis of seafloor pressure noise

What controls the noise of a seafloor pressure gauge: the water depth, the sensor, the place, the waves above it?
The gauges of a global archive do not answer that directly, because their properties come together. A shallow gauge is
often an absolute gauge in one ocean, deployed by one experiment. The tools on this page measure those links, test what
each property says about the noise of a network that the model has not seen, and compare the result with linear wave
theory.

They work on tables that the atlas already makes ([PRESSURE_ATLAS.md](PRESSURE_ATLAS.md)): one median spectrum per gauge
with its usable band, and one line of properties per gauge. They take arrays or data frames and return numbers and tables.
They read and write no files.

| Module (`compy_pressure.atlas`) | What it does |
|---|---|
| `dependence` | Classes from numbers; the dependence matrix; strength of a link between two classifications; the link left inside the networks |
| `network_skill` | Tests on networks left out: levels, classes, period by period, forward selection; comparison of two classes inside one network |
| `thresholds` | The depth limit the data choose (best split) with its spread; small decision trees |
| `swell` | Linear wave theory on arrays: wavenumber, loss table, depth of a given loss; the waves-plus-floor model |
| `dependence_figures` | The four standard figures |

`numpy`, `pandas`, `scipy` and `matplotlib` are enough for most of it. The class tests, the trees and the random forest need
scikit-learn (`pip install "seafloor-compy[groups]"`); it is imported only when one of them is called.

A complete run on generated data: `python examples/7_Dependence_analysis.py --output dependence-example`.

## 1. Why the network is left out

A network is deployed as one block: one sensor type, one region, a few years, often one depth range. Its gauges are not
independent samples. With 400 gauges of 20 networks a flexible model can learn the networks and look excellent on gauges
it has seen. Every test here therefore leaves one whole network out, fits on the others and predicts the left-out one.
Uncertainties come from resampling networks, not gauges.

**Skill** of a prediction of a level (dB):

    skill = 1 - SSE / SSE_ref

`SSE` is the summed squared error over all left-out networks and `SSE_ref` that of the mean of the other networks. 1 is
perfect, 0 is no better than the mean, negative is worse. For a class the skill is `(accuracy - a) / (1 - a)`, with `a` the
accuracy of always saying the most frequent class of the other networks.

The models are small on purpose: ridge regression on 0/1 columns of classes or on a broken line of three straight pieces
(`hinge_columns`), with an intercept that is not penalised, and multinomial logistic regression for classes.

## 2. Dependence matrix (`dependence`)

Cell `(Y, X)` is the percentage of the gauges of class `Y` that are also in class `X`. The matrix is not symmetric. The
share of all gauges in `X` is the reference for every row. The number of networks behind a cell says whether a link is
general or the choice of one or two experiments.

```python
from compy_pressure.atlas import dependence as dep
from compy_pressure.atlas import dependence_figures as dfig

classes = {
    "Sensor type": sensor_type,  # labels, one per gauge
    "Water depth": dep.classes_from_edges(
        depth_m, [350, 2000], "m"
    ),  # < 350 m, 350–2000 m, > 2000 m
    "Sediment": dep.classes_from_quantiles(sediment_m, 3, "m"),  # terciles
}
matrix = dep.dependence_matrix(classes, groups=network)
matrix.frame("percent")  # also "counts", "groups", "difference"
dep.difference_test(
    matrix
)  # Fisher's exact test of every pair of classes, Benjamini-Hochberg q
dfig.plot_dependence_matrix(matrix)
```

Strength of the link between two classifications:

- `cramers_v(a, b)`: bias-corrected Cramér's V (Bergsma, 2013), 0 for independent labels, 1 when one fixes the other.
- `theils_u(a, b)`: the share of the uncertainty of `a` removed by knowing `b`. It has a direction.
- `fixed_by_group(labels, network)`: how much of a classification the network alone fixes. 1 means the classification is a
  list of networks.
- `within_group_link(a, b, network)`: the link that is left inside the networks. The conditional mutual information of `a`
  and `b` given the network is compared with its value when `b` is shuffled inside each network. A link that exists only
  because networks differ gives 0 here. When one of the two hardly varies inside the networks the answer is NaN: the
  question cannot be asked of these data.

Gauges without a value carry the label `dependence.MISSING` (`"no value"`). The link measures leave them out; the matrix
keeps them as a class unless `missing=` is given.

## 3. What each property says about the noise (`network_skill`)

```python
from compy_pressure.atlas import network_skill as ns

x = ns.stack(ns.dummy_columns(depth_class), ns.dummy_columns(sensor_type))
ns.level_skill(x, band_level_db, network).skill  # a level
ns.class_skill(x, spectrum_group, network).accuracy  # a class
ns.flexible_level_skill(x, band_level_db, network).skill  # random forest: the ceiling

features = {
    "Water depth": ns.hinge_columns(
        np.log10(depth_m)
    ),  # a curve of three straight pieces
    "Sensor type": ns.dummy_columns(sensor_type),
    "Sediment": ns.hinge_columns(np.log10(sediment_m + 1)),
}
alone = ns.skill_by_period(features, level_db, usable, network, periods_s)
added = ns.skill_by_period(
    features, level_db, usable, network, periods_s, base=["Water depth", "Sensor type"]
)
dfig.plot_skill_by_period(alone)
dfig.plot_skill_by_period(added, value="gain", vmax=0.4)
```

`skill_by_period` runs the test at every period of the spectra. A period is tested only when at least `min_items` gauges of
`min_groups` networks have it inside their usable band (40 and 6 by default). With `base` each feature is scored by what it
adds to a reference model, on the same gauges. A feature may be a function of the period index, for a quantity that changes
with the period.

`forward_selection(names, score)` adds, one at a time, the candidate that most improves a score and stops under `min_gain`.

Two tools say how far the networks limit the analysis:

- `between_group_share(y, network)`: the share of the variance of a level that lies between networks.
- `within_group_contrast(y, labels, network, first, second, strata=...)`: the mean difference between two classes, taken only
  inside networks (and strata, for example depth classes) that have both. Whatever is common to a network cancels. This is
  the only comparison of two sensor types that a place effect cannot explain.

## 4. Limits chosen by the data (`thresholds`)

Classes need limits. `best_split(x, y)` finds the threshold of `x` that best separates `y` into a low and a high side (the
split of a regression tree with one node). The data fix it only between two neighbouring values of `x`; both are returned as
`lower` and `upper`. `best_split_groups` adds the spread when whole networks are resampled, and `split_by_period` does it at
every period:

```python
from compy_pressure.atlas import thresholds as th

limits = th.split_by_period(depth_m, level_db, usable, network, periods_s)
dfig.plot_depth_limit_by_period(limits)  # depth axis linear, increasing downwards
```

`tree_rules` fits a decision tree of a few levels and returns its leaves as readable rules. `tree_skill` scores it on
left-out networks and lists the first split of every fold: the same first split in every fold means the limit does not rest
on one network. A tree proposes limits. Its skill on left-out networks says whether they generalise.

## 5. Wave theory as a model (`swell`)

The pressure of a linear surface gravity wave of period `T` falls between the surface and the seafloor at depth `h` by

    loss(T, h) = 20 log10(cosh(k h))   dB,      omega**2 = g k tanh(k h),   omega = 2 pi / T,   g = 9.81 m/s²

- `wavenumber(period_s, depth_m)` solves the dispersion relation on arrays (Newton's method on `k h`).
- `bottom_pressure_loss_table_db(periods_s, depths_m)` gives the loss for every gauge (rows) and period (columns).
- `depth_of_loss_m(period_s, loss_db)` is the inverse, in closed form: `x = arccosh(10**(loss / 20))`,
  `h = g x tanh(x) / omega**2`. A line of constant loss is a line of constant `k h`.
- `surface_equivalent_db` adds the loss back to seafloor levels.

**Waves plus a floor.** At one period the level of a gauge is modelled as the power sum of two terms:

    level = 10 log10( 10**((S - slope * loss) / 10) + 10**(F / 10) )

`S` is the level the waves have at the surface and `F` a floor: everything that does not fall with depth in that way
(microseisms, instrument noise). With `slope = 1` the dependence on depth has no free parameter; it is linear wave theory.
`fit_wave_plus_floor(loss_db, level_db, floor_class=None, free_slope=False)` fits `S` and `F` (one floor per label of
`floor_class`, for example the sensor type) and returns also `threshold_loss_db = (S - F) / slope`, the loss at which the
waves sink to the floor (with several floors, `F` is their mean); with the fixed slope it is `S - F`.
`depth_of_loss_m(T, threshold_loss_db)` is then the depth where that happens.

```python
from compy_pressure.atlas import swell

loss = swell.bottom_pressure_loss_table_db(periods_s, depth_m)  # gauges x periods
j = 30  # one period
fit = swell.fit_wave_plus_floor(loss[:, j], level_db[:, j], sensor_type)
swell.depth_of_loss_m(
    periods_s[j], fit["threshold_loss_db"]
)  # where the waves sink to the floor
ns.wave_plus_floor_skill(loss[:, j], level_db[:, j], network, sensor_type).skill
dfig.plot_level_against_loss(loss[:, j], level_db[:, j], fit)
```

Three tests of the theory follow from it: (1) its skill on left-out networks against a free curve of depth, which has more
parameters; (2) the slope when it is left free, which theory says is 1; (3) whether the depth limit of `split_by_period`
moves with the period along a line of constant loss.

A floor is known only where some gauges lie deeper than the depth at which the waves reach it. The fit counts them for each
floor (`floor_gauges`). A floor without such a gauge is returned as NaN and does not enter the mean floor;
`threshold_loss_db` is NaN when no floor is constrained. A floor that rests on a few gauges is still poorly known: read
the count with the value.

## 6. What it gave on the archive of November 2026

418 gauges of 22 networks (the build with rule V and `min_windows = 28`, see
[PRESSURE_ATLAS.md](PRESSURE_ATLAS.md)); 58 periods from 2.1 to 289 s; every number is a skill on left-out networks,
averaged over the periods of a range. The table compares the four models on the same gauges, those that have every
property: 322 to 330 gauges per period at 3-8 s, 228 to 308 at 10-60 s, 188 to 222 at 100-320 s.

| | 3–8 s | 10–60 s | 100–320 s |
|---|---|---|---|
| Six classifications of the dependence matrix | 0.43 | 0.78 | 0.11 |
| Curve of depth + sensor type | 0.04 | 0.88 | 0.51 |
| Wave theory + one floor per sensor type | 0.02 | 0.92 | 0.25 |
| Random forest on every property | 0.38 | 0.90 | 0.40 |

- Between 10 and 60 s, on all gauges usable at each period (228 to 323), wave theory with two numbers per period (0.87)
  predicts an unseen network as well as a free curve of depth with four (0.85); with one floor per sensor type it reaches
  0.90 (curve of depth + sensor type on the same gauges: 0.84). The slope left free is 0.94 (median, 7.6 to 56 s).
- The depth limit the data choose moves with the period along the theoretical line: 230 m at 12 s, 490 m at 20 s, 740 m at
  28 s, 1430 m at 39 s, 2990 m at 56 s. Fixed classes (350 m, 2000 m) are right for two periods only.
- Between 17 and 43 s the floor is -18 to -14 dB on differential gauges, -7 to +1 dB on hydrophones and -1 to +6 dB on
  absolute gauges. Inside the networks that carry two sensor types at the same depth the differential gauges are quieter at
  14 to 30 s, but each comparison rests on two networks only: against absolute gauges 8.9 dB (7D) and 16.0 dB (XO),
  10.5 dB combined; against hydrophones 4.0 dB (YV) and 12.3 dB (Z3), 8.7 dB combined.
- At 3 to 8 s nothing predicts an unseen network well (0.5 at best). Distance from the shelf break, wave height and sediment
  thickness each add about 0.2 to depth and sensor, mostly between 4 and 6 s.
- Beyond 100 s the theory alone falls behind a free curve of depth: the level with the loss added back still falls with
  depth (median 7.4 dB per tenfold depth over 13 periods), and only 6 to 9 networks reach these periods. That slope is
  weakly constrained: the 95 % interval from resampling the networks (median -9.2 to +2.8 dB) includes zero at 8 of the 13
  periods.
- A flexible model does not beat the small ones above 8 s. What limits the prediction is the number of networks, not the
  model.

## 7. Limits

- A link between labels is not a cause. Only the wave-theory result predicts a number from physics; the rest are
  associations that hold on networks left out.
- The skill is a statement about these networks. 21 of the 22 lie in one ocean basin each and 18 carry one sensor type.
- Depth, ocean and sensor type cannot be separated where the deployments did not separate them (every gauge shallower than
  350 m of the archive is in the north-east Pacific). `within_group_link` returns NaN for such pairs.
- `within_group_contrast` rests on the few networks that mix two classes; give its `n_groups` with every number.
- The usable band differs between gauges, so different periods are tested on different gauges; `n` and `n_groups` are in
  every table.

## 8. Tests

`tests/test_pressure_dependence.py` (synthetic data with known answers): class limits and names; known percentages
of a small matrix; Cramér's V and Theil's U at their limits; a link made only by the networks that vanishes inside them; a
broken line fitted exactly; a network label that explains its network in the sample and nothing on a network left out; the
period at which a feature acts; a sensor contrast recovered when the plain difference of means is wrong by 5 dB; a step
found with its gap; the wavenumber against an independent root of the dispersion relation and its deep- and shallow-water
limits; the depth of a loss as the exact inverse of the loss; the waves-plus-floor fit recovering its surface level and
floors; and the figures.

## Coverage: rejected windows and the depth of the gauges

`compy_pressure.atlas.coverage` answers how well the gauges sample the ocean (added after 1.3.5.0, December 2026).

| Function | What it gives |
|---|---|
| `rejected_windows_per_network(screened, gauges)` | per network: windows of its gauges rejected by the window screens, by reason (no level, clipped, dead sensor, edge days, day screen), and the rejected share |
| `windows_used_and_lost(channels, windows, screened)` | per network, over all pressure channels: windows used, rejected by the screens, lost because the whole channel was removed |
| `depth_distribution(depth, sensor)` | % of the gauges in each depth class (250 m by default), all gauges and each sensor type |
| `depth_summary(depth, sensor)` | number, median, quartiles, % shallower than 350 m and at or deeper than 2000 m |
| `seafloor_hypsometry(grid)` | % of the world's seafloor area in 50 m classes from a global grid (GEBCO: every cell below sea level, every 8th row and column, cos-latitude weights) |
| `seafloor_share`, `seafloor_median_m`, `compare_with_seafloor(depth, hyp, edges)` | the seafloor and the gauges in the same classes, with their ratio |

On the 418 gauges of the November 2026 atlas (rule V): 2.5 % of the windows are rejected (42,037 of 1,655,221; XE the
most, 13.6 %); 1,432,462 windows are lost with removed channels, counted over the 917 pressure channels of 33
networks in `population.csv` (`pa_units` true, type not "Other"), with the windows from `channel_windows.csv` and the
kept windows from `channel_windows_screened.csv`. Of these, 511,020 belong to channels removed as the second channel
of a gauge; 457,772 of them are at gauges that are in the atlas through another channel, so they are not lost
recording time. Median depth: all gauges 2860.5 m, DPG 3123.5 m, hydrophone 3310.5 m, APG 176 m. Cells below sea level cover 71.0 % of the Earth on the GEBCO 2024 ice-surface grid
(inland seas, lakes whose bottom lies below sea level and land depressions are counted; the seafloor under ice shelves
is not), and the median seafloor depth is 4104 m; the gauges over-sample 350–2000 m (19 % of the gauges, 7 % of the
seafloor) and under-sample depths beyond 4000 m (34 % against 53 %). `seafloor_hypsometry` needs `netCDF4` only when it
reads a file.

Class edges: `depth_summary` counts below 350 m as shallower and at or deeper than 2000 m as deeper (as
`classes_from_edges`); `compare_with_seafloor` classes are [a, b); `depth_distribution` classes are [a, b) except the
last, which is closed on the right (`np.histogram`). Their percentages are of all gauges given, with a warning for the
gauges in no class (depth not finite, or outside the edges); `depth_summary` leaves depths that are not finite out, with
a warning. The window functions stop on a gauge missing from a table, a missing network or a repeated `seed_id`.

## Reference

Bergsma, W. (2013). A bias-correction for Cramér's V and Tschuprow's T. *Journal of the Korean Statistical Society*, 42,
323–328.
