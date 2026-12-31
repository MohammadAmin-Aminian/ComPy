"""Add the stations of the whole-archive audit (Nov 2026) to the list of what the archive holds, then mark the catalogue again.

The audit computed the coherence of pressure and vertical motion from the 3-h windows of the archive. A station in those tables
therefore has pressure data in the archive. Running this twice changes nothing.
"""

from pathlib import Path

import pandas as pd

from compy_pressure.acquisition import cli, holdings

ROOT = Path(__file__).resolve().parents[3]
REF = ROOT / "compy_pressure" / "reference_data"
AUDIT = ROOT / "docs" / "audit_2026-11-data" / "data"
SOURCE = "whole-archive audit, Nov 2026"

held = holdings.shipped()
held = held[held.source != SOURCE]
audit = pd.concat([pd.read_csv(AUDIT / "coherence_stations.csv")[["sid", "depth_m"]], pd.read_csv(AUDIT / "stations.csv")[["sid", "depth_m"]]]).drop_duplicates("sid")  # fmt: skip
kind = (
    pd.read_csv(AUDIT / "phase_metadata.csv")
    .set_index("sid")
    .pressure_type.str.split(" ")
    .str[0]
)
listed = set(held.net + "." + held.sta)
path = REF / holdings.TABLE.replace("archive_holdings", "acquisition_catalogue")
catalogue = cli.read_catalogue(path)
order = {"APG": 0, "DPG": 1, "Hydrophone": 2, "Unverified": 3}
rows = []
for sid, depth in audit[~audit.sid.isin(listed)].itertuples(index=False):
    net, sta = sid.split(".")
    c = catalogue[(catalogue.net == net) & (catalogue.sta == sta) & ((catalogue.depth_m - depth).abs() < 50)]  # fmt: skip
    c = c.sort_values("type", key=lambda x: x.map(order))
    family = catalogue[catalogue.net == net].type.mode()
    first = c.iloc[0] if len(c) else None
    rows.append(dict(net=net, sta=sta, lat=first.lat if len(c) else None, lon=first.lon if len(c) else None, depth_m=depth,
                     type=kind.get(sid) or (first.type if len(c) else family.iloc[0]), year=first.start.year if len(c) else None, source=SOURCE))  # fmt: skip
new = pd.DataFrame(rows)
table = pd.concat([held, new], ignore_index=True).sort_values(["net", "sta", "type"], kind="stable")  # fmt: skip
table["year"] = table.year.astype("Int64")
table[holdings.COLUMNS].to_csv(REF / holdings.TABLE, index=False)
before = len(cli.downloadable(catalogue))
catalogue["status"] = holdings.mark(catalogue, holdings.shipped()).to_numpy()
text = pd.read_csv(
    path, dtype=str, keep_default_na=False
)  # as text: only the column status changes
text["status"] = catalogue.status.to_numpy()
text.to_csv(path, index=False)
print(f"{len(new)} stations added ({new.lat.isna().sum()} without a position); gauges to download: {before} -> {len(cli.downloadable(catalogue))}")  # fmt: skip
print(new.groupby(["net", "type"]).size().to_string())
