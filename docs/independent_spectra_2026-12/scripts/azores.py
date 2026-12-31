import sys, numpy as np, pandas as pd

sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
import importlib.util as u

s = u.spec_from_file_location("b", sys.argv[1] + "/../code/bpr_psd.py")
b = u.module_from_spec(s)
s.loader.exec_module(b)
for f, n in (("83815", "AZORES_WEST"), ("83817", "AZORES_EAST")):
    D = pd.read_csv(
        f"{sys.argv[1]}/az/{f}.csv", sep=";", encoding="latin1", usecols=[1, 2, 3]
    )
    D.columns = ["d", "t", "p"]
    t = pd.to_datetime(D.d + " " + D.t, errors="coerce", format="%m/%d/%Y %H:%M:%S")
    p = pd.to_numeric(D.p, errors="coerce").values * 6894.757
    k = np.round((t - t.iloc[0]).dt.total_seconds() / 120)
    ok = k.notna() & np.isfinite(p) & (k >= 0)
    k = k[ok].astype(int).values
    p = p[ok]
    x = np.full(k.max() + 1, np.nan)
    x[k] = p
    md = np.nanmedian(x)
    x[abs(x - md) > 4e4] = np.nan
    g = np.where(~np.isnan(x))[0]
    x[: g[0] + 720] = np.nan
    x[g[-1] - 720 :] = np.nan
    print(t.iloc[0], t.iloc[-1], len(x), md / 1e4, b.ppsd(x, 120, 43200, n, 480, 1500))
