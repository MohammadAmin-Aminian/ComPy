"""Fill the tables of the report from the files of the repository.

The .tex in docs/reports holds marks such as @@LIMITS@@ in ``template.tex``; this writes the report itself.
python docs/reports/scripts_2026-12-31/r02_tables.py && cd docs/reports && pdflatex seafloor_pressure_2026-12-31.tex  (twice)
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DOCS = HERE.parents[1]
FIG = DOCS / "figures" / "report_2026-12-31"


def num(x, digits=0):
    return "--" if pd.isna(x) else f"{x:,.{digits}f}".replace("-", "$-$") if x < 0 else f"{x:,.{digits}f}"  # fmt: skip


def lines(rows):
    return "\n".join(" & ".join(r) + r" \\" for r in rows)


def limits():
    t = pd.read_csv(FIG / "limits_table.csv")
    out = []
    for i, r in t.iterrows():
        out.append([f"{r.period_s:.0f} s" if i % 2 == 0 else "", r.kind] + [num(r[c], 1) for c in t.columns[2:]])  # fmt: skip
    return "\n".join(lines([r]) + (r"\addlinespace[2pt]" if i % 2 else "") for i, r in enumerate(out))  # fmt: skip


def sizes():
    t = pd.read_csv(DOCS / "acquisition" / "scenarios.csv").astype({"priority": str})
    names = {"1": "1. DPG and APG, 7 days or more", "2": "2. Hydrophones, 30 days or more", "3": "3. Others, 7 days or more", "4": "4. Shorter than 7 days", "all": r"\textbf{All}"}  # fmt: skip
    out = []
    for p, name in names.items():
        g = t[t.priority == p]
        out.append([name, num(g.gauges.iloc[0])] + [f"{num(s)} ({h:.0f})" for s, h in zip(g.size_gb, g.hours_at_10_MB_s, strict=True)])  # fmt: skip
    return lines(out)


def at(g, period):
    k = (np.log(g.period_s / period)).abs()
    return g.p50_db[k.idxmin()] if k.min() < 0.06 else np.nan


def levels(kind):
    t = pd.read_csv(DOCS / "acquisition" / "ppsd_percentiles.csv")
    t = t[t.kind == kind]
    if kind.startswith("gauges"):
        return lines([name.replace("-", "--"), str(g.places.iloc[0])] + [num(at(g, p)) for p in (8, 12, 16, 60)] for name, g in t.groupby("depth", sort=False))  # fmt: skip
    return lines([f"{p} s"] + [num(at(t[t.depth == f"{d} m"], p)) for d in (30, 50, 100, 200, 300, 500, 1000)] for p in (8, 12, 16))  # fmt: skip


def inside():
    n = json.loads((FIG / "numbers.json").read_text())["inside the depth limits"]
    return lines([k.replace("< ", "$<$ ").replace("> ", "$>$ ").replace("-", "--"), *(str(v[c]) for c in ("places", "below", "inside", "above"))] for k, v in n.items())  # fmt: skip


def oceans():
    t = pd.read_csv(FIG / "buoys_by_ocean.csv")
    return lines([f"{r.depth_m:.0f} m, {r.period_s:.0f} s", r.ocean, str(r.buoys), "$<$" if r.median_db < -900 else num(r.median_db, 1), f"{r.low_limit} / {r.high_limit}", str(r.below), str(r.above)] for r in t.itertuples())  # fmt: skip


def per_ocean():
    t = pd.read_csv(DOCS / "ocean_limits" / "limits_by_ocean.csv")
    t = t[t.depth_m.isin([30, 100, 250]) & t.period_s.isin([8, 12, 16])]
    out = []
    for i, r in enumerate(t.itertuples(index=False)):
        out.append(lines([[f"{r[0]:.0f} m, {r[1]:.0f} s" if i % 2 == 0 else "", r[2], *(num(v, 0) for v in r[3:])]]) + (r"\addlinespace[2pt]" if i % 2 else ""))  # fmt: skip
    return "\n".join(out)


text = (HERE / "template.tex").read_text()
for mark, value in dict(LIMITS=limits(), SIZES=sizes(), GROUPS=levels("gauges, measured"), BUOYS=levels("buoys, predicted"), INSIDE=inside(), OCEANS=oceans(), PEROCEAN=per_ocean()).items():  # fmt: skip
    assert text.count(f"@@{mark}@@") == 1, mark
    text = text.replace(f"@@{mark}@@", value)
(HERE.parent / "seafloor_pressure_2026-12-31.tex").write_text(text)
