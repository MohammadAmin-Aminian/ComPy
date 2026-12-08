# SPDX-License-Identifier: GPL-3.0-only
"""Seafloor compliance estimation from vertical and pressure records.

Two generations of the estimator live here:

* ``estimate_compliance`` / ``stacked_compliance`` (current): Welch spectra
  stacked over non-overlapping windows, quality selection, gravity and
  wave-attraction corrections and Bendat & Piersol errors.
* ``calculate_compliance`` / ``calculate_compliance_gated`` (Aminian et al.
  2025 interface): thin wrappers that return the historical tuples.

Window selection helpers (``select_coherent_windows``,
``select_windows_by_rms``) and the gravitational-attraction correction are
kept with the estimator they serve. All quantities are SI: m, Pa, Hz.
"""

import warnings
from dataclasses import dataclass, field

import numpy as np
from scipy import signal

from compy._deprecation import renamed
from compy.numerics import (
    FREE_AIR_GRADIENT,
    GRAVITATIONAL_CONSTANT,
    GRAVITY,
    integer,
    positive,
    rms,
    wavenumber,
    welch_averages,
)
from compy.streams import cut_stream_with_overlap, validate_stream


def channel_pair(stream):
    """Select one vertical and one pressure channel, independently of order."""
    vertical, pressure = stream.select(component="Z"), stream.select(component="H")
    if len(vertical) != 1 or len(pressure) != 1:
        raise ValueError(
            "exactly one vertical (*Z) and pressure (*H, e.g. BDH) trace are required"
        )
    validate_stream(vertical + pressure)
    return vertical[0], pressure[0]


def spectra(stream, nseg=4096):
    """Consistent mean-Welch auto/cross spectra and amplitude coherence.

    Means are used for all spectra so |S_zp|^2/(S_zz*S_pp) follows the same
    estimator, without mixing median autospectra and mean cross-spectra.
    The cross-spectrum is S_pz = E[conj(P) Z], so S_pz / S_pp is Z/P.
    """
    z, p = channel_pair(stream)
    nseg = integer(nseg, "nseg", minimum=2)
    if len(z) != len(p) or z.stats.starttime != p.stats.starttime:
        raise ValueError(
            "vertical and pressure traces must have identical time coverage"
        )
    if len(z) < nseg:
        raise ValueError("processing window is shorter than nseg")
    kw = dict(
        fs=z.stats.sampling_rate,
        nperseg=nseg,
        noverlap=nseg // 2,
        window="hann",
        detrend="constant",
    )
    f, zz = signal.welch(z.data, **kw)
    _, pp = signal.welch(p.data, **kw)
    _, zp = signal.csd(p.data, z.data, **kw)
    coh = np.zeros_like(zz)
    np.divide(np.abs(zp), np.sqrt(zz * pp), out=coh, where=(zz * pp) > 0)
    return f, zz, pp, zp, np.clip(coh, 0, 1)


def gravity_corrected_compliance(f, depth, displacement_per_pressure, pressure_amp):
    """Normalized compliance from a measured |Z/P| ratio, with gravity terms.

    A seismometer measures a_d - a_w + a_e: the wave attraction a_w opposes
    the loading acceleration and the free-air term a_e follows it (Crawford et
    al. 1998, eqs 4-6; Zha & Webb 2016, section 2.4). The true displacement is
    therefore (omega² |Z/P| + a_w/p) / (omega² + FREE_AIR_GRADIENT) per pascal.

    Checked against the original of Crawford et al. (1998) in November 2026.
    Their eqs 4-6 give the three terms as upward accelerations (a_d = -omega²
    D, a_e = +(2g/R) D, a_w up under a crest); a sensor reads the frame
    acceleration minus the change of gravity, which gives the signs above.
    Their eq. 6 prints the decay of a_w as exp(-2 pi k H) with k = 2 pi/lambda;
    the exponent is k H, as in Zha & Webb (2016) and here.

    Args:
        f (array): Frequencies [Hz].
        depth (float): Water depth [m].
        displacement_per_pressure (array): Coherent |Z/P| [m/Pa], already
            multiplied by coherence if it comes from an autospectral ratio.
        pressure_amp (array): Pressure amplitude used for a_w [Pa/sqrt(Hz)].

    Returns:
        array: Normalized compliance k Z/P [1/Pa].
    """
    from compy.numerics import wavenumber

    f = np.asarray(f, float)
    k = wavenumber(2 * np.pi * f, depth)
    gravity_ratio, _, _ = gravitational_attraction(pressure_amp, depth, f)
    omega2 = (2 * np.pi * f) ** 2
    return (
        k
        * (omega2 * displacement_per_pressure + gravity_ratio)
        / (omega2 + FREE_AIR_GRADIENT)
    )


@dataclass(frozen=True)
class SelectionCriteria:
    """Per-window quality gates evaluated in the compliance band.

    Coherence is amplitude coherence |S_zp|/sqrt(S_zz S_pp). PSD limits are
    band means in dB of calibrated pressure [Pa²/Hz] and vertical acceleration
    [(m/s²)²/Hz]; ``None`` disables a limit.

    Attributes:
        min_median_coherence (float): Lower bound on the band median coherence.
        pressure_psd_db (tuple or None): (low, high) pressure PSD limits.
        acceleration_psd_db (tuple or None): (low, high) acceleration limits.
        name (str): Label written to run records.
    """

    min_median_coherence: float = 0.8
    pressure_psd_db: tuple = (10.0, 50.0)
    acceleration_psd_db: tuple = (-170.0, -150.0)
    name: str = "gji2025"

    def check(self, f, zz, pp, coh, band):
        """Return the reason a window fails, or ``None`` if it passes."""
        if np.median(coh[band]) < self.min_median_coherence:
            return "coherence"
        if self.pressure_psd_db is not None:
            level = 10 * np.log10(np.mean(pp[band]))
            if not self.pressure_psd_db[0] <= level <= self.pressure_psd_db[1]:
                return "pressure_psd"
        if self.acceleration_psd_db is not None:
            level = 10 * np.log10(np.mean(zz[band] * (2 * np.pi * f[band]) ** 4))
            low, high = self.acceleration_psd_db
            if not low <= level <= high:
                return "acceleration_psd"
        return None


#: Aminian et al. (2025, GJI) section 4.2: median coherence > 0.8 (0.9 for
#: better stations), pressure PSD 10–50 dB, acceleration PSD -170 to -150 dB.
GJI2025 = SelectionCriteria()


@dataclass
class ComplianceResult:
    """Stacked compliance estimate and the windows that produced it.

    Attributes:
        freqs (ndarray): Frequencies [Hz] of the returned band.
        compliance (ndarray): Normalized compliance from stacked spectra [1/Pa];
            NaN in bins that no accepted window kept (exclusive gate).
        uncertainty (ndarray): Bendat & Piersol one-sigma error [1/Pa].
        coherence (ndarray): Amplitude coherence of the stacked spectra.
        phase_deg (ndarray): Phase of Z/P [degrees]; ±180 means downward
            displacement under positive pressure.
        window_mean (ndarray): Mean of per-window compliance curves [1/Pa].
        window_std (ndarray): Standard deviation across windows [1/Pa].
        n_windows (int): Accepted windows.
        n_averages (float): Effective independent spectral averages.
        window_starts (list): UTCDateTime start of each accepted window.
        rejected (dict): Rejected window counts by reason.
        band (tuple): (f_min, f_max) band used for window gates [Hz].
        gain (float): Pressure gain applied.
        depth (float): Water depth [m].
        criteria (SelectionCriteria): Gates used.
        all_freqs (ndarray): Full frequency axis [Hz].
        mean_coherence_all (ndarray): Mean per-window coherence, full axis.
        stack (dict): Stacked S_zz, S_pp, S_pz on the full axis (SI units).
        gate (str): Coherence gate used ("inclusive" or "exclusive").
        bin_counts (ndarray or None): Windows stacked in each bin of
            ``all_freqs`` (all equal to ``n_windows`` for the inclusive gate).
    """

    freqs: np.ndarray
    compliance: np.ndarray
    uncertainty: np.ndarray
    coherence: np.ndarray
    phase_deg: np.ndarray
    window_mean: np.ndarray
    window_std: np.ndarray
    n_windows: int
    n_averages: float
    window_starts: list
    rejected: dict
    band: tuple
    gain: float
    depth: float
    criteria: SelectionCriteria
    all_freqs: np.ndarray = field(repr=False)
    mean_coherence_all: np.ndarray = field(repr=False)
    stack: dict = field(repr=False)
    gate: str = "inclusive"
    bin_counts: np.ndarray | None = field(default=None, repr=False)

    def to_csv(self, path):
        """Write the curve as the CSV that ``compy-invert`` reads.

        Only the bins of the gate band ``band`` are written: bins returned
        beyond it (``output_band``) were not gated and must not be inverted.
        Band bins that no accepted window kept (exclusive gate) are left out,
        with a warning.
        Columns ``freq_hz``, ``compliance`` [1/Pa] and ``uncertainty`` (one
        sigma, Bendat & Piersol). Give the water depth to the command with
        ``--depth``. This CSV carries no covariance between frequencies; for
        the measured covariance use ``compy.inversion.errors.stack_covariance``
        and ``compy.inversion.auto`` from Python.
        """
        lo, hi = self.band
        keep = (self.freqs >= lo) & (self.freqs <= hi)
        if self.bin_counts is not None:
            counts = self.bin_counts[np.isin(self.all_freqs, self.freqs)]
            empty = keep & (counts == 0)
            if empty.any():
                # Exclusive gate: bins that no window kept hold no measurement.
                warnings.warn(
                    f"{int(empty.sum())} band bins hold no accepted window and are "
                    f"not written: {np.round(self.freqs[empty], 6).tolist()} Hz",
                    UserWarning,
                    stacklevel=2,
                )
                keep &= ~empty
        columns = np.column_stack(
            [self.freqs[keep], self.compliance[keep], self.uncertainty[keep]]
        )
        np.savetxt(path, columns, delimiter=",", fmt="%.10g", comments="",
                   header="freq_hz,compliance,uncertainty")  # fmt: skip


#: Coherence gates of :func:`stacked_compliance`.
GATES = ("inclusive", "exclusive")


def _gate_statistic(coh, band_index, n_freqs):
    """Per-bin median coherence over band bins at least two bins away.

    With a Hann window, power estimates one bin apart are strongly correlated
    (r about 0.44) and two bins apart weakly (r about 0.03). Leaving out k and
    its neighbours makes the statistic of bin k nearly independent of the
    noise at k: windows are hardly selected for noise that raised |S_pz| there.
    Bins farther than one bin from the band get the plain band median.
    """
    band_coh = coh[band_index]
    stat = np.full(n_freqs, np.median(band_coh))
    lo, hi = band_index[0], band_index[-1]
    for k in range(max(lo - 1, 0), min(hi + 2, n_freqs)):
        keep = np.abs(band_index - k) >= 2
        stat[k] = np.median(band_coh[keep]) if keep.any() else np.nan
    return stat


class _ComplianceStack:
    """Streaming gate-and-stack of per-window spectra (see stacked_compliance)."""

    def __init__(self, depth, gain, band, criteria, gate, gravity_correction):
        if gate not in GATES:
            raise ValueError(f"gate must be one of {GATES}")
        if gate == "exclusive" and not hasattr(criteria, "min_median_coherence"):
            raise ValueError("the exclusive gate needs criteria.min_median_coherence")
        self.depth, self.gain, self.band = depth, gain, band
        self.criteria, self.gate = criteria, gate
        self.gravity_correction = gravity_correction
        self.rejected = {"coherence": 0, "pressure_psd": 0, "acceleration_psd": 0}
        self.f = None
        self.zz_sum = self.pp_sum = self.zp_sum = self.coh_sum = self.counts = None
        self.curves, self.starts, self.n_samples = [], [], None

    def add(self, f, zz, pp, zp, coh, start, n_samples):
        """Gate one window (``pp``, ``zp`` before gain) and stack it if accepted."""
        if self.f is None:
            self.f = f
        elif len(f) != len(self.f) or not np.allclose(f, self.f, rtol=1e-12, atol=0):
            raise ValueError("windows differ in sampling rate or nseg")
        f = self.f
        f_min, f_max = self.band
        sel = (f >= f_min) & (f <= f_max)
        if not sel.any():
            raise ValueError("band contains no spectral bins; increase nseg")
        pp, zp = pp * self.gain**2, zp * self.gain
        if self.gate == "inclusive":
            reason = self.criteria.check(f, zz, pp, coh, sel)
            mask = None
        else:
            reason = self.criteria.check(f, zz, pp, np.ones_like(coh), sel)
            mask = None
            if reason is None:
                stat = _gate_statistic(coh, np.flatnonzero(sel), len(f))
                mask = (stat >= self.criteria.min_median_coherence).astype(float)
                if not mask[sel].any():
                    reason = "coherence"
        if reason is not None:
            self.rejected[reason] = self.rejected.get(reason, 0) + 1
            return reason
        if self.n_samples is None:
            self.n_samples = n_samples
        elif n_samples != self.n_samples:
            raise ValueError("all windows must have the same length")
        if self.zz_sum is None:
            self.zz_sum, self.pp_sum = np.zeros_like(zz), np.zeros_like(pp)
            self.zp_sum, self.coh_sum = np.zeros_like(zp), np.zeros_like(coh)
            self.counts = np.zeros_like(zz)
        ratio = np.zeros_like(f)
        np.divide(np.abs(zp), pp, out=ratio, where=pp > 0)
        curve = _compliance(f, self.depth, ratio, pp, self.gravity_correction)
        if mask is None:
            self.zz_sum += zz
            self.pp_sum += pp
            self.zp_sum += zp
            self.coh_sum += coh
            self.counts += 1
        else:
            self.zz_sum += zz * mask
            self.pp_sum += pp * mask
            self.zp_sum += zp * mask
            self.coh_sum += coh * mask
            self.counts += mask
            curve = np.where(mask > 0, curve, np.nan)
        self.curves.append(curve)
        self.starts.append(start)
        return None

    def result(self, nseg, output_band):
        """The ComplianceResult of the accepted windows."""
        from compy.numerics import compliance_uncertainty, wavenumber

        if not self.curves:
            raise ValueError(
                f"no windows passed compliance quality thresholds {self.rejected}"
            )
        f, depth, gc = self.f, self.depth, self.gravity_correction
        n = len(self.curves)
        if self.gate == "inclusive":
            szz, spp, spz = self.zz_sum / n, self.pp_sum / n, self.zp_sum / n
            coh_mean = self.coh_sum / n
            counts = np.full(len(f), float(n))
        else:
            counts = self.counts
            with np.errstate(invalid="ignore", divide="ignore"):
                szz, spp = self.zz_sum / counts, self.pp_sum / counts
                spz, coh_mean = self.zp_sum / counts, self.coh_sum / counts
            szz, spp, coh_mean = (np.nan_to_num(v) for v in (szz, spp, coh_mean))
            spz = np.nan_to_num(spz)
        coherence = np.zeros_like(szz)
        np.divide(np.abs(spz), np.sqrt(szz * spp), out=coherence, where=szz * spp > 0)
        coherence = np.clip(coherence, 0, 1)
        ratio = np.zeros_like(szz)
        np.divide(np.abs(spz), spp, out=ratio, where=spp > 0)
        eta = _compliance(f, depth, ratio, spp, gc)
        if self.gate == "exclusive":
            # A bin that no window kept has a zero stack; eta would be the gravity term.
            eta = np.where(counts > 0, eta, np.nan)
        per_window = welch_averages(self.n_samples, nseg)
        lo, hi = output_band if output_band is not None else self.band
        keep = (f >= lo) & (f <= hi)
        omega2 = (2 * np.pi * f[keep]) ** 2
        # Only the measured transfer function is random; gravity terms are scaled.
        measured = (
            wavenumber(2 * np.pi * f[keep], depth)
            * omega2
            * ratio[keep]
            / (omega2 + (FREE_AIR_GRADIENT if gc else 0))
        )
        curves = np.asarray(self.curves)
        if self.gate == "inclusive":
            averages = n * per_window
            uncertainty = compliance_uncertainty(measured, coherence[keep], averages)
            window_mean = curves[:, keep].mean(axis=0)
            window_std = curves[:, keep].std(axis=0, ddof=1 if n > 1 else 0)
            n_windows = n
        else:
            bins = np.maximum(counts[keep], 1)
            averages = (
                float(
                    np.median(
                        counts[keep & ((f >= self.band[0]) & (f <= self.band[1]))]
                    )
                )
                * per_window
            )
            uncertainty = np.array([
                compliance_uncertainty(m, c, b * per_window)
                for m, c, b in zip(measured, coherence[keep], bins)
            ])  # fmt: skip
            with np.errstate(invalid="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                window_mean = np.nanmean(curves[:, keep], axis=0)
                window_std = np.nanstd(curves[:, keep], axis=0, ddof=1)
            n_windows = n
        return ComplianceResult(
            freqs=f[keep],
            compliance=eta[keep],
            uncertainty=uncertainty,
            coherence=coherence[keep],
            phase_deg=np.degrees(np.angle(spz[keep])),
            window_mean=window_mean,
            window_std=window_std,
            n_windows=n_windows,
            n_averages=averages,
            window_starts=self.starts,
            rejected=self.rejected,
            band=tuple(self.band),
            gain=self.gain,
            depth=depth,
            criteria=self.criteria,
            all_freqs=f,
            mean_coherence_all=coh_mean,
            stack={"S_zz": szz, "S_pp": spp, "S_pz": spz},
            gate=self.gate,
            bin_counts=counts,
        )


def _warn_single_segment(n_samples, nseg, stacklevel=3):
    """Warn when a window holds one Welch segment (its coherence is then 1)."""
    if n_samples < nseg + (nseg - nseg // 2):
        warnings.warn(
            f"a window of {n_samples} samples holds one segment of {nseg}: its coherence "
            "is 1 by construction, so the coherence gate rejects nothing. Use longer "
            "windows or a shorter nseg.",
            UserWarning,
            stacklevel=stacklevel,
        )


def stacked_compliance(
    windows,
    depth,
    gain,
    band,
    criteria=GJI2025,
    nseg=1024,
    *,
    output_band=None,
    gravity_correction=True,
    gate="inclusive",
):
    """Compliance from cross-spectra stacked over quality-selected windows.

    Each window must contain one *Z displacement trace [m] and one *H
    pressure trace [Pa, before gain]. Windows passing ``criteria`` in
    ``band`` are stacked: S_zz, S_pp and complex S_pz are averaged, then
    eta = k |S_pz| / S_pp, gravity corrected. The uncertainty follows Bendat
    & Piersol (1993) with n the effective number of independent Welch
    averages over all accepted windows (non-overlapping windows assumed).

    Gates. ``"inclusive"`` (default, Aminian et al. 2025) accepts a window
    when the median coherence over the band reaches the threshold. Because
    the same noise sets the coherence and |S_pz|, it favours windows whose
    noise raised |S_pz|, and biases the stacked H1 high: by 0.03–1 % for
    realistic sea-state variability and up to several per cent when few
    windows pass at steady noise (``compy.anomaly.simulate_gate_bias``;
    docs/audit_2026-11/REPORT.md). ``"exclusive"`` decides per frequency
    bin, from the median coherence of the band bins at least two bins away,
    which removes nearly all of the bias; windows then count per bin
    (``bin_counts``), and the compliance of a bin that no window kept is NaN
    (its coherence and phase are 0, its uncertainty inf).

    Args:
        windows (iterable of Stream): Equal-length, non-overlapping windows.
        depth (float): Water depth [m].
        gain (float): Factor multiplying nominal pressure.
        band (tuple): (f_min, f_max) [Hz] used for the window gates.
        criteria (SelectionCriteria): Window gates.
        nseg (int): Welch segment length in samples.
        output_band (tuple or None): Frequency range returned; defaults to band.
        gravity_correction (bool): Apply wave-attraction and free-air terms.
        gate (str): ``"inclusive"`` or ``"exclusive"`` (see above).

    Returns:
        ComplianceResult: Stacked estimate and per-window statistics.

    Raises:
        ValueError: If no window passes, the band holds no frequency bins,
            or windows differ in length, sampling rate or nseg.
    """
    depth, gain = positive(depth, "water depth"), positive(gain, "gain factor")
    f_min, f_max = band
    if not 0 < f_min < f_max:
        raise ValueError("band must satisfy 0 < f_min < f_max")
    stack = _ComplianceStack(depth, gain, (f_min, f_max), criteria, gate,
                             gravity_correction)  # fmt: skip
    for i, window in enumerate(windows):
        f, zz, pp, zp, coh = spectra(window, nseg)
        if i == 0:
            _warn_single_segment(len(window[0]), nseg)
        stack.add(f, zz, pp, zp, coh, window[0].stats.starttime, len(window[0]))
    return stack.result(nseg, output_band)


def stacked_compliance_from_spectra(
    f,
    windows,
    depth,
    gain,
    band,
    criteria=GJI2025,
    nseg=1024,
    *,
    n_samples,
    output_band=None,
    gravity_correction=True,
    gate="inclusive",
):
    """:func:`stacked_compliance` on precomputed per-window spectra.

    Args:
        f (array): Frequencies [Hz] shared by all windows.
        windows (iterable): ``(start, S_zz, S_pp, S_pz, coherence)`` per
            window, with S_pp and S_pz of nominal pressure (before gain),
            e.g. from ``compy.timefreq.window_spectra``.
        n_samples (int): Samples per window (for the Welch average count).
        Other arguments: as :func:`stacked_compliance`.

    Returns:
        ComplianceResult: As :func:`stacked_compliance`.
    """
    depth, gain = positive(depth, "water depth"), positive(gain, "gain factor")
    f_min, f_max = band
    if not 0 < f_min < f_max:
        raise ValueError("band must satisfy 0 < f_min < f_max")
    stack = _ComplianceStack(depth, gain, (f_min, f_max), criteria, gate,
                             gravity_correction)  # fmt: skip
    f = np.asarray(f, float)
    _warn_single_segment(n_samples, nseg)
    for start, zz, pp, zp, coh in windows:
        stack.add(f, np.asarray(zz, float), np.asarray(pp, float),
                  np.asarray(zp, complex), np.asarray(coh, float), start, n_samples)  # fmt: skip
    return stack.result(nseg, output_band)


def _compliance(f, depth, ratio, pp, gravity_correction):
    if gravity_correction:
        return gravity_corrected_compliance(f, depth, ratio, np.sqrt(pp))
    from compy.numerics import wavenumber

    return wavenumber(2 * np.pi * f, depth) * ratio


def coherent_band(f, coherence, threshold, search):
    """Widest contiguous band inside ``search`` with coherence >= threshold.

    Implements the band definition of Aminian et al. (2025, section 4.2).

    Args:
        f (array): Frequencies [Hz].
        coherence (array): Mean amplitude coherence on ``f``.
        threshold (float): Coherence threshold.
        search (tuple): (low, high) frequencies [Hz] to search within.

    Returns:
        tuple or None: (f_low, f_high) [Hz], or None if no bin qualifies.
    """
    f, coherence = np.asarray(f), np.asarray(coherence)
    inside = (f >= search[0]) & (f <= search[1])
    ok = inside & (coherence >= threshold)
    best, run = None, None
    for i, flag in enumerate(ok):
        if flag:
            run = (run[0], i) if run else (i, i)
            if best is None or run[1] - run[0] > best[1] - best[0]:
                best = run
        else:
            run = None
    if best is None:
        return None
    return float(f[best[0]]), float(f[best[1]])


def _covered_samples(windows, width):
    """Distinct samples covered by possibly overlapping, time-ordered windows."""
    starts = sorted(w[0].stats.starttime for w in windows)
    fs = windows[0][0].stats.sampling_rate
    total = 0
    for a, b in zip(starts, starts[1:]):
        total += min(width, int(round((b - a) * fs)))
    return total + width


def estimate_compliance(stream, depth, gain, hours, f_min, f_max, beta, nseg=4096):
    """Return selected compliance spectra and matching window metadata."""
    from compy.numerics import compliance_uncertainty

    depth, gain = positive(depth, "water depth"), positive(gain, "gain factor")
    hours = positive(hours, "time_window")
    if not np.isfinite(f_min) or not np.isfinite(f_max) or not 0 < f_min < f_max:
        raise ValueError("frequency band must satisfy 0 < f_min < f_max")
    # Historical step lengths are retained: beta 5 minutes, main 1 minute.
    step = min(hours * 3600, 300 if beta else 60)
    windows = cut_stream_with_overlap(stream, hours * 3600, hours * 3600 - step)
    if not windows:
        raise ValueError("no complete processing windows")
    _warn_single_segment(len(windows[0][0]), nseg, stacklevel=4)
    selected, coherences, accepted, pressure_psds, vertical_psds = [], [], [], [], []
    coupled = []
    for window in windows:
        f, zz, pp, _, coh = spectra(window, nseg)
        band = (f >= f_min) & (f <= f_max)
        secondary = (f >= (0.02 if beta else 0.03)) & (f <= (0.05 if beta else 0.08))
        if not np.any(band) or not np.any(secondary):
            raise ValueError(
                "frequency bands contain no spectral bins; increase nseg or adjust bands"
            )
        calibrated_pp = pp * gain**2
        if beta:
            acc = zz[band] * (2 * np.pi * f[band]) ** 4
            valid = (
                np.median(coh[band]) > 0.9
                and np.mean(coh[band]) > 0.9
                and np.min(coh[band]) > 0.6
                and 100 < np.median(calibrated_pp[band]) < 1e5
                and np.median(calibrated_pp[secondary]) < 1e5
                and np.all(acc > 0)
                and -180 < np.mean(10 * np.log10(acc)) < -110
            )
        else:
            # Historical RR52-specific gates on uncalibrated pressure; see
            # SelectionCriteria/GJI2025 for the published, station-independent set.
            fc1 = np.sqrt(GRAVITY / (2 * np.pi * 0.5 * depth))
            fc2 = np.sqrt(GRAVITY / (2 * np.pi * 2 * depth))
            ig = (f >= fc2) & (f <= fc1)
            if not np.any(ig):
                raise ValueError("depth-dependent IG band contains no spectral bins")
            valid = (
                np.median(coh[band]) > 0.9
                and np.mean(coh[secondary]) > 0.8
                and 0.5 < np.mean(pp[secondary]) < 1
                and np.mean(zz[secondary]) > 1e-16
                and np.mean(zz[ig]) < 1e-11
            )
        if not valid:
            continue
        ratio = np.zeros_like(f)
        np.divide(
            np.sqrt(zz), np.sqrt(calibrated_pp), out=ratio, where=calibrated_pp > 0
        )
        # Coherence scales only the measured ratio: coh*sqrt(zz/pp) = |S_zp|/S_pp.
        # The deterministic gravity term must not be multiplied by coherence.
        compliance = gravity_corrected_compliance(
            f, depth, coh * ratio, np.sqrt(calibrated_pp)
        )
        selected.append(compliance)
        coupled.append(coh * ratio)
        coherences.append(coh)
        accepted.append(window)
        pressure_psds.append(calibrated_pp)
        vertical_psds.append(zz)
    if not selected:
        raise ValueError("no windows passed compliance quality thresholds")
    keep = (f >= (0.001 if beta else 0.005)) & (f <= (0.1 if beta else 0.025))
    curves = np.asarray(selected)[:, keep]
    # Scatter is not the uncertainty on the mean and overlap is not independent.
    scatter = np.std(curves, axis=0) if beta else np.ptp(curves, axis=0)
    # Bendat & Piersol error of the averaged curve. Overlapping processing
    # windows share samples, so only the distinct samples they cover count.
    width = len(accepted[0][0])
    averages = welch_averages(_covered_samples(accepted, width), nseg)
    # Only the measured part is random; the gravity terms carry no noise.
    omega2 = (2 * np.pi * f[keep]) ** 2
    measured = (
        wavenumber(2 * np.pi * f[keep], depth)
        * omega2
        * np.asarray(coupled)[:, keep].mean(axis=0)
        / (omega2 + FREE_AIR_GRADIENT)
    )
    theory = compliance_uncertainty(
        measured, np.asarray(coherences)[:, keep].mean(axis=0), averages
    )
    return (
        curves,
        coherences,
        accepted,
        f[keep],
        f,
        scatter,
        theory,
        pressure_psds,
        vertical_psds,
    )


def _water_depth(stream, depth):
    if depth is not None:
        return positive(depth, "water depth")
    if not stream:
        raise ValueError("stream must be nonempty")
    z = stream.select(component="Z")
    if len(z) != 1:
        raise ValueError("exactly one vertical trace is required")
    stats = z[0].stats
    from obspy.clients.fdsn import Client  # network access only when depth is not given

    inventory = Client("RESIF").get_stations(
        network=stats.network,
        station=stats.station,
        location=stats.location,
        channel=stats.channel,
        starttime=stats.starttime,
        endtime=stats.endtime,
        level="channel",
    )
    return positive(
        -inventory.get_coordinates(z[0].id, stats.starttime)["elevation"], "water depth"
    )


def _plot_compliance(result, stream):
    curves, coherence, _, fc, f, scatter, _, pressure, vertical = result
    import matplotlib.pyplot as plt  # computation modules do not import plotting at load time

    fig, axes = plt.subplots(2, 2, figsize=(14, 10), constrained_layout=True)
    fig.suptitle(f"{stream[0].stats.network}.{stream[0].stats.station}")
    for ax, values, label in zip(
        axes.flat[:3],
        (vertical, pressure, coherence),
        ("Displacement PSD [m²/Hz]", "Pressure PSD [Pa²/Hz]", "Amplitude coherence"),
    ):
        ax.semilogx(f[1:], np.asarray(values)[:, 1:].T, alpha=0.2)
        ax.semilogx(f[1:], np.median(values, axis=0)[1:], color="black")
        ax.set(xlabel="Frequency [Hz]", ylabel=label)
        ax.grid(True)
    axes.flat[3].errorbar(
        fc, np.mean(curves, axis=0), yerr=scatter, label="Window scatter"
    )
    axes.flat[3].set(xlabel="Frequency [Hz]", ylabel="Normalized compliance [1/Pa]")
    axes.flat[3].grid(True)
    return fig


#: Pressure gain used by the two functions below when none is given.
LEGACY_GAIN = 0.66


def _given_gain(gain_factor):
    """``gain_factor``, or the historical value with a warning."""
    if gain_factor is not None:
        return gain_factor
    warnings.warn(
        f"gain_factor not given: using {LEGACY_GAIN}, a value measured for particular "
        "gauges. Pass the gain of your gauge (1.0 for the nominal response).",
        UserWarning,
        stacklevel=3,
    )
    return LEGACY_GAIN


def calculate_compliance(
    stream,
    f_min_com=0.007,
    f_max_com=0.017,
    gain_factor=None,
    time_window=1,
    *,
    depth=None,
    nseg=4096,
    plot=True,
):
    """Compliance from displacement (*Z, m) and nominal pressure (*H, Pa).

    gain_factor multiplies nominal pressure; without it 0.66 is used and a
    warning is given, because that value belongs to particular gauges. depth is positive water depth in
    metres. Without it the RESIF FDSN station service is queried and the depth
    is minus the elevation of the vertical channel: pass depth for data that
    RESIF does not serve, or when offline. Return
    the legacy seven-tuple. uncertainty_theory is the Bendat & Piersol error
    of the measured part (the gravity terms carry no noise), with the mean of
    the per-window amplitude coherences.
    """

    result = estimate_compliance(
        stream,
        _water_depth(stream, depth),
        _given_gain(gain_factor),
        time_window,
        f_min_com,
        f_max_com,
        False,
        nseg,
    )
    if plot:
        _plot_compliance(result, stream)
    return result[:7]


def calculate_compliance_gated(
    stream,
    f_min_com=0.007,
    f_max_com=0.02,
    gain_factor=None,
    time_window=2,
    *,
    depth=None,
    nseg=4096,
    plot=True,
):
    """Compliance with historical beta quality gates; returns six-tuple.

    Input must already have instrument responses removed: vertical
    displacement in m, nominal pressure in Pa. s returned here is standard
    deviation across selected windows, not standard error of the mean.
    depth as in ``calculate_compliance``: without it the RESIF station
    service is queried.
    """

    result = estimate_compliance(
        stream,
        _water_depth(stream, depth),
        _given_gain(gain_factor),
        time_window,
        f_min_com,
        f_max_com,
        True,
        nseg,
    )
    if plot:
        _plot_compliance(result, stream)
    return result[:6]


def gravitational_attraction(High_Dp, depth_s, f, pw=1025):
    """Surface-wave gravity correction, using pressure amplitude and SI units.

    The pressure/acceleration correction is evaluated without multiplying an
    overflowing cosh by an underflowing exponential. Surface height itself
    may be infinite outside the physically useful infragravity band.
    """
    pw = positive(pw, "water density")
    pressure = np.asarray(High_Dp, dtype=float)
    f = np.asarray(f, dtype=float)
    if np.any(~np.isfinite(pressure)) or np.any(pressure < 0):
        raise ValueError("pressure amplitude must be finite and nonnegative")
    kh = wavenumber(2 * np.pi * f, depth_s) * depth_s
    # a_w = 2 pi G rho h_w exp(-kH) with h_w = p cosh(kH) / (rho g); the same g
    # as the dispersion relation keeps the two terms consistent.
    pa_ratio = (
        2 * np.pi * (GRAVITATIONAL_CONSTANT / GRAVITY) * (1 + np.exp(-2 * kh)) / 2
    )
    aw = pa_ratio * pressure
    with np.errstate(over="ignore"):
        hw = pressure * np.cosh(kh) / (pw * GRAVITY)
    return pa_ratio, aw, hw


def select_coherent_windows(
    Com,
    Czp,
    stream,
    f,
    alpha=0.95,
    beta=0.70,
    zeta=0.4,
    f_min_com=0.007,
    f_max_com=0.018,
):
    """Keep windows with high Z-P coherence in the compliance band and low coherence at 25-30 mHz.

    A window passes when its mean coherence in ``[f_min_com, f_max_com]``
    exceeds ``alpha``, its minimum there exceeds ``zeta``, and its mean
    coherence at 0.025-0.03 Hz is below ``beta``. Returns the kept
    ``(compliance, coherence, streams)`` lists.
    """
    coherence_mask = (f >= f_min_com) & (f <= f_max_com)
    coherence_mask2 = (f >= 0.025) & (f <= 0.03)
    High_Czp = []
    High_Com = []
    High_Com_Stream = []
    for i in range(0, len(Czp)):
        if np.mean(Czp[i][coherence_mask]) > alpha:
            if np.mean(Czp[i][coherence_mask2]) < beta:
                if np.min(Czp[i][coherence_mask]) > zeta:
                    High_Czp.append(Czp[i])

                    High_Com.append(Com[i])

                    High_Com_Stream.append(stream[i])

    return (High_Com, High_Czp, High_Com_Stream)


def select_windows_by_rms(
    Com, Czp, stream, f, a1, a2, percentage=10, alpha=0.9, beta=0.5
):
    """Keep windows whose compliance RMS is within ``percentage`` % of the median curve's.

    RMS and coherence are taken over the index range ``[a1, a2)``; the median
    and mean coherence there must also exceed ``alpha`` and ``beta``. Returns
    the kept ``(compliance, coherence, streams)`` lists.
    """

    High_Czp = []
    High_Com = []
    High_Com_Stream = []

    rms_data = rms(np.median(Com, axis=0)[a1:a2])
    for i in range(0, len(Com)):
        if (
            rms_data * (1 - (percentage) / 100)
            < rms(Com[i][a1:a2])
            < rms_data * (1 + (percentage) / 100)
        ):
            if 1 > np.median(Czp[i][a1:a2]) > alpha:
                if 1 > np.mean(Czp[i][a1:a2]) > beta:
                    High_Czp.append(Czp[i])

                    High_Com.append(Com[i])

                    High_Com_Stream.append(stream[i])

    return (High_Com, High_Czp, High_Com_Stream)


def uncorrected_compliance(st, depth, nseg=2**13):
    """Uncorrected normalized compliance using consistent amplitude coherence.

    Assumes vertical displacement (m), calibrated pressure (Pa). This quick
    diagnostic omits gravity corrections and quality selection.
    """

    f, zz, pp, _, coherence = spectra(st, nseg)
    ratio = np.zeros_like(f)
    np.divide(np.sqrt(zz), np.sqrt(pp), out=ratio, where=pp > 0)
    return wavenumber(2 * np.pi * f, depth) * coherence * ratio


__getattr__ = renamed(__name__, {"estimate": "estimate_compliance"})
