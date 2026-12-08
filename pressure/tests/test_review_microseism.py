"""Regression checks for the microseism diagnostic, campaign and comparison."""

import warnings
from pathlib import Path

import numpy as np
import pytest

from compy_pressure import microseism_campaign as campaign
from compy_pressure import microseism_compare as compare
from compy_pressure import microseism_diagnostic as diagnostic


def window_arrays(starts, coherent, seed=0):
    """Per-window spectra of pressure and vertical, related or unrelated."""
    rng = np.random.default_rng(seed)
    f = np.linspace(0.05, 0.25, 41)
    shape = (len(starts), len(f))
    p = rng.normal(size=shape) + 1j * rng.normal(size=shape)
    noise = rng.normal(size=shape) + 1j * rng.normal(size=shape)
    z = 2 * p + 0.1 * noise if coherent else noise
    pp, dd, dp = abs(p) ** 2, abs(z) ** 2, z * p.conj()
    mean_pp, mean_dd, mean_dp = pp.mean(axis=0), dd.mean(axis=0), dp.mean(axis=0)
    return {
        "frequency_hz": f,
        "valid": np.ones(len(f), dtype=bool),
        "pressure_window_psd": pp,
        "displacement_window_psd": dd,
        "cross_window_dp": dp,
        "transfer_dp": mean_dp / mean_pp,
        "coherence_squared": abs(mean_dp) ** 2 / (mean_pp * mean_dd),
        "retained_window_starts": np.array(starts),
    }


def test_day_with_one_window_cannot_pass_the_daily_reference():
    """A day holding one window has coherence 1 and used to pass the 0.8 rule."""
    starts = [f"2020-01-01T{hour:02d}:00:00Z" for hour in range(24)]
    starts.append("2020-01-02T00:00:00Z")
    arrays = window_arrays(starts, coherent=False)
    daily = diagnostic.daily_products(arrays)
    assert [item["segments"] for item in daily] == [24, 1]
    assert daily[1]["band_mean_coherence_squared"] == pytest.approx(1.0)
    assert not daily[1]["passes_saikia_reference"]
    summary = diagnostic.diagnostic_metrics(arrays, daily, pressure_multiplier=1.0)
    reference = summary["summary"]["saikia_daily_reference"]
    assert reference["selected_days"] == 0
    assert reference["selected_dates_utc"] == []
    assert reference["available_days"] == 2
    assert reference["assessable_days"] == 1


def test_full_coherent_day_still_passes_the_daily_reference():
    """Full days of related signals keep passing the daily rule."""
    starts = [f"2020-01-01T{hour:02d}:00:00Z" for hour in range(24)]
    arrays = window_arrays(starts, coherent=True)
    daily = diagnostic.daily_products(arrays)
    assert daily[0]["passes_saikia_reference"]
    summary = diagnostic.diagnostic_metrics(arrays, daily, pressure_multiplier=1.0)
    assert summary["summary"]["saikia_daily_reference"]["selected_days"] == 1


def saved_comparison_manifest(tmp_path):
    """Manifest row whose paired run is designated as saved."""
    comparison = tmp_path / "comparison.json"
    comparison.write_text(
        '{"pressure_epoch":{"Seed_id":"XX.ONE..LDH"},"vertical_seed_id":"XX.ONE..LHZ"}'
    )
    manifest = tmp_path / "manifest.csv"
    manifest.write_text(
        "network,station,pressure_seed_id,vertical_seed_id,"
        "fixed_pressure_multiplier,comparison_direction,published_coefficient,"
        "published_reference,published_comparison_status,master_dir,data_dir,"
        "event_resample_rate_hz,native_rate_tolerance_ppm,saved_comparison\n"
        f"XX,ONE,XX.ONE..LDH,XX.ONE..LHZ,0.75,g,,,none,unused,unused,,,{comparison}\n"
    )
    return comparison, manifest


def test_saved_comparison_warns_when_an_interval_is_given(tmp_path, monkeypatch):
    """An explicit start/days was dropped without a word when a saved run existed."""
    comparison, manifest = saved_comparison_manifest(tmp_path)
    sources = []

    def fake_diagnostic(source, output, *, pressure_multiplier, comparison_context):
        sources.append(source)
        return Path(output) / "diagnostic.json"

    def no_pairing(*args, **kwargs):
        raise AssertionError("a saved comparison must not be recomputed")

    monkeypatch.setattr(campaign, "run_diagnostic", fake_diagnostic)
    monkeypatch.setattr(campaign, "run_paired_spectra", no_pairing)
    with pytest.warns(UserWarning, match=r"start, days ignored.*--fresh-pair"):
        campaign.run_station(
            "XX.ONE", manifest_path=manifest, start="2013-02-01", days=3
        )
    assert sources == [comparison]

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        campaign.run_station("XX.ONE", manifest_path=manifest)
    assert sources == [comparison, comparison]


def comparison_row(station, coherence, phase, difference=None):
    """One station row with the fields the summary and report read."""
    return {
        "network": station.split(".")[0],
        "station": station,
        "retained_segments": 168,
        "selected_days": 3,
        "available_days": 7,
        "median_coherence_squared": coherence,
        "ruan_high_coherence_bins": 2,
        "valid_band_bins": 40,
        "ruan_high_coherence_fraction": 0.05,
        "median_nominal_transfer_amplitude_m_pa": 1e-7,
        "median_fixed_reference_transfer_amplitude_m_pa": 2e-7,
        "median_nominal_transfer_phase_deg": phase,
        "phase_family": compare.phase_family(phase)[0],
        "published_coefficient": None if difference is None else 1.0,
        "first_method_publication_difference_percent": difference,
        "publication_comparison_status": "matched" if difference else "none",
    }


def campaign_rows(with_reference_stations=True):
    rows = [
        comparison_row("YV.RR01", 0.95, 178, difference=2.0),
        comparison_row("YL.A02W", 0.90, 179, difference=-4.0),
        comparison_row("7D.J30A", 0.85, 2),
        comparison_row("XO.LA33", 0.70, 177),
    ]
    if with_reference_stations:
        rows += [
            comparison_row("YV.RR52", 0.80, 3),
            comparison_row("YL.C07W", 0.88, 181, difference=-5.0),
        ]
    return rows


def test_report_statements_follow_the_rows():
    """Segment range, C07W difference and phase split were fixed text."""
    rows = campaign_rows()
    text = compare.markdown_report(rows, compare.summarize(rows), "summary.tsv")
    assert "24 to 168" not in text
    assert "Coverage ranges from 168 to 168 hourly segments" in text
    assert "+86.76%" not in text
    assert "C07W remains the known mixed-state outlier at -5.00%." in text
    assert "The split is by network" not in text
    assert "The split does not follow the networks" in text
    assert "coherence² 0.800 (YV network median 0.875)" in text


def test_report_without_phase_split_claims_no_split():
    """With every station near 180°, the report still claimed a split by network."""
    rows = campaign_rows()
    for row in rows:
        row["median_nominal_transfer_phase_deg"] = 179.0
        row["phase_family"] = compare.phase_family(179.0)[0]
    text = compare.markdown_report(rows, compare.summarize(rows), "summary.tsv")
    assert "The phase separates into" not in text
    assert "The split is by network" not in text
    assert "fall in one phase family, so there is no split." in text


def test_report_without_rr52_or_c07w_is_written():
    """A campaign without YV.RR52 stopped the report with StopIteration."""
    rows = campaign_rows(with_reference_stations=False)
    text = compare.markdown_report(rows, compare.summarize(rows), "summary.tsv")
    assert "RR52, the pilot reference" not in text
    assert "C07W remains" not in text
    assert "in reciprocal `1/g`. These numbers come from method 1" in text
