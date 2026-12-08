# SPDX-License-Identifier: GPL-3.0-only
"""Spectral figures for OBS records: PSDs, coherence, spectrograms, coherograms.

Functions take ObsPy streams with vertical (Z), pressure (H) and horizontal
channels and draw on the current Matplotlib figure. ``nhnm`` and ``nlnm``
are Peterson's new high and low noise models.

Coherence panels show the magnitude-squared coherence |S_zp|^2 / (S_zz S_pp)
of ``scipy.signal.coherence``. The compliance code uses the amplitude
coherence, its square root, so the 0.8 and 0.9 thresholds used here (0.8
in the coherograms, 0.9 in plot_coherence_windows) are amplitude 0.89 and
0.95.
"""

import functools
import warnings

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import obspy
import obspy.signal
import scipy
import scipy.signal
import scipy.stats

from compy.numerics import plot_smooth, sliding_window

nhnm = obspy.signal.spectral_estimation.get_nhnm()


nlnm = obspy.signal.spectral_estimation.get_nlnm()


def _keep_rcparams(func):
    """Undo the function's rcParams changes (font size) when it returns."""

    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        with mpl.rc_context():
            return func(*args, **kwargs)

    return wrapper


def plot_psd(st, nseg=2**12):
    """Welch PSDs of the vertical, horizontal and pressure channels of ``st`` with Peterson's noise models."""

    f, Dz = scipy.signal.welch(
        st.select(component="Z")[0],
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        nfft=nseg,
        scaling="density",
        average="median",
    )

    f, Dh1 = scipy.signal.welch(
        st.select(component="1")[0],
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        nfft=nseg,
        scaling="density",
        average="median",
    )

    f, Dh2 = scipy.signal.welch(
        st.select(component="2")[0],
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        nfft=nseg,
        scaling="density",
        average="median",
    )

    f, Dp = scipy.signal.welch(
        st.select(component="H")[0],
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        nfft=nseg,
        scaling="density",
        average="median",
    )

    plt.figure(dpi=300, figsize=(25, 20))
    plt.plot(f, 10 * np.log10(Dz * (2 * np.pi * f) ** 4), label="BHZ", linewidth=5)
    plt.plot(f, 10 * np.log10(Dh1 * (2 * np.pi * f) ** 4), label="BH1", linewidth=5)
    plt.plot(f, 10 * np.log10(Dh2 * (2 * np.pi * f) ** 4), label="BH2", linewidth=5)
    plt.plot(f, 10 * np.log10(Dp) - 140, label="BDH - 140dB", linewidth=5)

    plt.xscale("log")
    plt.title(
        st[0].stats.network
        + "."
        + st[0].stats.station
        + "  "
        + str(st[0].stats.starttime)[0:10]
        + "--"
        + str(st[0].stats.endtime)[0:10]
    )
    plt.xlabel("Frequency [Hz]")
    plt.ylabel("Pressure $(Pa^2/Hz)$[dB]\n or Acceleration$((m/s^2)^2/Hz)$ [dB] ")
    plt.grid(True)
    plt.ylim([-200, -80])
    plt.xlim([0.005, 1])

    plt.plot(1 / nhnm[0], nhnm[1], "--k")
    plt.plot(1 / nlnm[0], nlnm[1], "--k")
    plt.legend(loc="lower right")
    plt.tight_layout()


@_keep_rcparams
def plot_psd_processing_stages(st, st1, st2, st3, nseg=2**13):
    """Vertical PSDs of four processing stages with the noise models.

    Stages in the order of the pipeline: ``st`` raw with earthquake spans
    removed, ``st1`` deglitched, ``st2`` tilt-rotated with local events
    removed, ``st3`` with horizontal-coherent noise removed.
    """
    f, Dz = scipy.signal.welch(
        st.select(component="Z")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
    )
    f, Dz1 = scipy.signal.welch(
        st1.select(component="Z")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
    )
    f, Dz2 = scipy.signal.welch(
        st2.select(component="Z")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
    )
    f, Dz3 = scipy.signal.welch(
        st3.select(component="Z")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
    )

    plt.rcParams.update({"font.size": 40})
    plt.figure(dpi=300, figsize=(20, 16))
    plt.plot(
        f,
        10 * np.log10(Dz * (2 * np.pi * f) ** 4),
        label="Z (Raw - EQ)",
        linewidth=3,
        color="red",
    )
    plt.plot(
        f,
        10 * np.log10(Dz1 * (2 * np.pi * f) ** 4),
        label="Z' (Z - glitch)",
        linewidth=3,
        color="blue",
    )
    plt.plot(
        f,
        10 * np.log10(Dz2 * (2 * np.pi * f) ** 4),
        label="Z'' (Rotated Z' - events)",
        linewidth=3,
        color="orange",
    )
    plt.plot(
        f,
        10 * np.log10(Dz3 * (2 * np.pi * f) ** 4),
        label="Z''' (Z''- H1 - H2)",
        linewidth=3,
        color="green",
    )

    plt.xscale("log")
    plt.title(
        st[0].stats.network
        + "."
        + st[0].stats.station
        + ".BHZ  "
        + str(st[0].stats.starttime)[0:10]
        + "--"
        + str(st[0].stats.endtime)[0:10]
    )
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Acceleration$((m/s^2)^2/Hz)$ [dB] ")
    plt.grid(True)
    plt.ylim([-200, -80])
    plt.xlim([0.005, 1])

    plt.plot(1 / nhnm[0], nhnm[1], "--k", label="New Low/High Noise Model")
    plt.plot(1 / nlnm[0], nlnm[1], "--k")
    plt.legend(loc="upper left", fontsize=30)
    plt.tight_layout()


@_keep_rcparams
def plot_psd_windows(st, tw=6, nseg=2**11):
    """PSDs of the vertical and pressure channels in ``tw``-hour windows, as curves and as spectrogram images."""

    ws = int(tw * 60 * 60 * st[0].stats.sampling_rate)
    # No outer taper: it would lower the Welch PSD by about 4 dB (mean Hann^2 = 3/8).
    Z, nd = sliding_window(st.select(component="Z")[0].data, ws=ws, hann=False)
    f, Dz = scipy.signal.welch(
        Z, fs=st[0].stats.sampling_rate, nperseg=nseg, noverlap=(nseg / 2)
    )

    P, nd = sliding_window(st.select(component="H")[0].data, ws=ws, hann=False)
    f, Dp = scipy.signal.welch(
        P, fs=st[0].stats.sampling_rate, nperseg=nseg, noverlap=(nseg / 2)
    )

    plt.rcParams.update({"font.size": 40})
    plt.figure(dpi=300, figsize=(16, 20))
    plt.subplot(211)
    for i in range(0, len(Z)):
        plt.plot(
            f, 10 * np.log10(Dz[i] * (2 * np.pi * f) ** 4), linewidth=0.5, color="r"
        )

    plt.xscale("log")
    plt.title(
        st[0].stats.network
        + "."
        + st[0].stats.station
        + "  "
        + str(st[0].stats.starttime)[0:10]
        + "--"
        + str(st[0].stats.endtime)[0:10]
        + " every "
        + str(tw)
        + " hours"
    )
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Acc [dB] ")
    plt.grid(True)
    plt.ylim([-200, -80])
    plt.xlim([((st[0].stats.sampling_rate * 2) / nseg), 1])
    plt.plot(1 / nhnm[0], nhnm[1], "--k", label="New Low/High Noise Model")
    plt.plot(1 / nlnm[0], nlnm[1], "--k")
    plt.legend(loc="upper right")

    plt.subplot(212)
    for i in range(0, len(Z)):
        plt.plot(f, 10 * np.log10(Dp[i]), linewidth=0.5, color="r")

    plt.xscale("log")
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Pressure [dB] ")
    plt.grid(True)
    plt.xlim([((st[0].stats.sampling_rate * 2) / nseg), 1])
    plt.legend(loc="upper right")
    plt.tight_layout()

    plt.rcParams.update({"font.size": 40})
    plt.figure(dpi=300, figsize=(25, 25))
    plt.subplot(121)
    # Row 0 is the first window: draw it at 0 h, not at the top.
    plt.imshow(
        10 * np.log10(Dz * (2 * np.pi * f) ** 4),
        aspect="auto",
        extent=[f[0], f[len(f) - 1], 0, nd * tw],
        origin="lower",
    )
    plt.xscale("log")
    plt.xlim([((st[0].stats.sampling_rate * 2) / nseg), 1])
    plt.ylabel("Time (Hour)")
    plt.xlabel("Frequency (Hz)")
    plt.title("Acceleration Spectrogram")
    plt.tight_layout()
    color_bar = plt.colorbar(format="%.0f dB")  # You can adjust the format as needed
    color_bar.set_label("ACC (dB)")

    plt.subplot(122)
    plt.imshow(
        10 * np.log10(Dp),
        aspect="auto",
        extent=[f[0], f[len(f) - 1], 0, nd * tw],
        origin="lower",
    )
    plt.xscale("log")
    plt.xlim([((st[0].stats.sampling_rate * 2) / nseg), 1])
    plt.xlabel("Frequency (Hz)")
    plt.title("Pressure Spectrogram")
    plt.tight_layout()
    color_bar = plt.colorbar(format="%.0f dB")  # You can adjust the format as needed
    color_bar.set_label("Pressure (dB)")


def plot_psd_windows_processing_stages(
    st, st1, st2, st3, tw=6, nseg=2**11, treshhold_high=1e-14, treshhold_low=1e-17
):
    # Initialize lists for filtered data
    """Per-window vertical PSDs and their median for four processing stages; ``treshhold_*`` bound the plotted windows.

    Stages in the order of the pipeline: ``st`` raw with earthquake spans
    removed, ``st1`` deglitched, ``st2`` tilt-rotated with local events
    removed, ``st3`` with horizontal-coherent noise removed.

    In panels c) and d) (``st2``, ``st3``) the 0.048 to 0.052 Hz bins of each
    window are replaced by linear interpolation; panels a) and b) and the st
    and st1 medians of panel e) keep them, so a real 20 s line shows only in
    those curves. Panels b) to e) use only windows whose median acceleration
    PSD at 1 to 10 mHz lies between ``treshhold_low`` and
    ``treshhold_high``; panel a) and the st median of panel e) use all
    windows. A
    warning gives the number of windows kept when some are dropped.
    """
    Dz1_filtered = []
    Dz2_filtered = []
    Dz3_filtered = []

    # Window size calculation
    ws = int(tw * 60 * 60 * st[0].stats.sampling_rate)

    # Compute for st
    # No outer taper: it would lower the Welch PSD by about 4 dB (mean Hann^2 = 3/8).
    Z, _ = sliding_window(st.select(component="Z")[0].data, ws=ws, hann=False)
    f, Dz = scipy.signal.welch(
        Z, fs=st[0].stats.sampling_rate, nperseg=nseg, noverlap=(nseg / 2)
    )
    Dz = Dz * (2 * np.pi * f) ** 4
    Dz1 = Dz.copy()

    Clip_indices = np.where((f >= 0.001) & (f <= 0.01))[0]

    # Compute for st1
    Z1, _ = sliding_window(st1.select(component="Z")[0].data, ws=ws, hann=False)
    _, Dz1 = scipy.signal.welch(
        Z1, fs=st1[0].stats.sampling_rate, nperseg=nseg, noverlap=(nseg / 2)
    )
    Dz1 = Dz1 * (2 * np.pi * f) ** 4

    for i in range(0, len(Dz1)):
        if treshhold_low < np.median(Dz1[i][Clip_indices]) < treshhold_high:
            Dz1_filtered.append(Dz1[i])

    # Compute for st2
    Z2, _ = sliding_window(st2.select(component="Z")[0].data, ws=ws, hann=False)
    _, Dz2 = scipy.signal.welch(
        Z2, fs=st2[0].stats.sampling_rate, nperseg=nseg, noverlap=(nseg / 2)
    )
    Dz2 = Dz2 * (2 * np.pi * f) ** 4

    for i in range(0, len(Dz2)):
        if treshhold_low < np.median(Dz2[i][Clip_indices]) < treshhold_high:
            Dz2_filtered.append(Dz2[i])
    # Compute for st3
    Z3, _ = sliding_window(st3.select(component="Z")[0].data, ws=ws, hann=False)
    _, Dz3 = scipy.signal.welch(
        Z3, fs=st3[0].stats.sampling_rate, nperseg=nseg, noverlap=(nseg / 2)
    )
    Dz3 = Dz3 * (2 * np.pi * f) ** 4

    for i in range(0, len(Dz3)):
        if treshhold_low < np.median(Dz3[i][Clip_indices]) < treshhold_high:
            Dz3_filtered.append(Dz3[i])

    kept = (len(Dz1_filtered), len(Dz2_filtered), len(Dz3_filtered))
    if min(kept) < len(Dz):
        warnings.warn(
            "plot_psd_windows_processing_stages: windows kept inside the "
            f"thresholds: st1 {kept[0]}, st2 {kept[1]}, st3 {kept[2]} "
            f"of {len(Dz)} (panel a uses all)",
            stacklevel=2,
        )

    # PPSD Bug Cleaner
    buggy_indices = np.where((f >= 0.048) & (f <= 0.052))[0]
    if buggy_indices.size > 0:
        # Use interpolation to estimate the correct values for buggy data points
        good_indices = np.where((f < 0.048) | (f > 0.052))[0]

        # for ii in range(0,len(Dz_filtered)):

        # for ii in range(0,len(Dz1_filtered)):

        for ii in range(0, len(Dz2_filtered)):
            correct_values2 = np.interp(
                buggy_indices, good_indices, Dz2_filtered[ii][good_indices]
            )
            Dz2_filtered[ii][buggy_indices] = correct_values2

        for ii in range(0, len(Dz3_filtered)):
            correct_values3 = np.interp(
                buggy_indices, good_indices, Dz3_filtered[ii][good_indices]
            )
            Dz3_filtered[ii][buggy_indices] = correct_values3

    plt.figure(dpi=300, figsize=(25, 30))

    plt.suptitle(
        st[0].stats.network
        + "."
        + st[0].stats.station
        + "  "
        + str(st[0].stats.starttime)[0:10]
        + "--"
        + str(st[0].stats.endtime)[0:10]
        + " [Hourly]"
    )
    # plt.suptitle(st[0].stats.network+"."+st[0].stats.station+"  "
    #           +str(st[0].stats.starttime)[0:10]+"--"+str(st[0].stats.endtime)[0:10] +" ["+str(tw)+"-Hour]")
    plt.subplot(321)
    for i in range(0, len(Z)):
        plt.plot(f, 10 * np.log10(Dz[i]), linewidth=0.5, color="gray")

    # Modulo keeps the index valid with fewer than 51 windows.
    plt.plot(
        f,
        10 * np.log10(Dz[(i - 100) % len(Dz)]),
        linewidth=2,
        color="gray",
        label="BHZ [Raw]",
    )
    plt.plot(
        f,
        10 * np.log10(np.median(Dz, axis=0)),
        linewidth=5.5,
        color="red",
        label="Median",
    )

    plt.xscale("log")
    plt.ylabel("Acc [dB] ")
    plt.grid(True)
    plt.xlim([((st[0].stats.sampling_rate * 2) / nseg), 1])
    plt.plot(1 / nhnm[0], nhnm[1], "--k", label="New Low/High Noise Model")
    plt.plot(1 / nlnm[0], nlnm[1], "--k")
    plt.legend(loc="upper right")

    plt.ylim([-200, -80])
    plt.xlim([0.005, 0.1])
    plt.text(
        0.05,
        0.95,
        "a)",
        transform=plt.gca().transAxes,
        fontsize=40,
        fontweight="bold",
        va="top",
    )

    plt.subplot(322)

    for i in range(0, len(Dz1_filtered)):
        plt.plot(f, 10 * np.log10(Dz1_filtered[i]), linewidth=0.5, color="gray")

    plt.plot(
        f,
        10 * np.log10(Dz1_filtered[i]),
        linewidth=2,
        color="gray",
        label="BHZ'[Deglitch]",
    )
    plt.plot(
        f,
        10 * np.log10(np.median(Dz1_filtered, axis=0)),
        linewidth=5.5,
        color="Orange",
        label="Median",
    )

    plt.xscale("log")
    plt.grid(True)
    plt.xlim([((st[0].stats.sampling_rate * 2) / nseg), 1])
    plt.plot(1 / nhnm[0], nhnm[1], "--k")
    plt.plot(1 / nlnm[0], nlnm[1], "--k")
    plt.legend(loc="upper right")
    plt.ylim([-200, -80])
    plt.xlim([0.005, 0.1])
    plt.text(
        0.05,
        0.95,
        "b)",
        transform=plt.gca().transAxes,
        fontsize=40,
        fontweight="bold",
        va="top",
    )

    plt.subplot(323)
    for i in range(0, len(Dz2_filtered)):
        plt.plot(f, 10 * np.log10(Dz2_filtered[i]), linewidth=0.5, color="gray")

    plt.plot(
        f,
        10 * np.log10(Dz2_filtered[i]),
        linewidth=2,
        color="gray",
        label="BHZ''[Rotation - Events]",
    )

    plt.plot(
        f,
        10 * np.log10(np.median(Dz2_filtered, axis=0)),
        linewidth=5.5,
        color="blue",
        label="Median",
    )

    plt.xscale("log")
    plt.xlabel("Frequency [Hz]")
    plt.ylabel("Acc [dB] ")
    plt.grid(True)
    plt.xlim([((st[0].stats.sampling_rate * 2) / nseg), 1])
    plt.plot(1 / nhnm[0], nhnm[1], "--k")
    plt.plot(1 / nlnm[0], nlnm[1], "--k")
    plt.legend(loc="upper right")
    plt.ylim([-200, -80])
    plt.xlim([0.005, 0.1])
    plt.text(
        0.05,
        0.95,
        "c)",
        transform=plt.gca().transAxes,
        fontsize=40,
        fontweight="bold",
        va="top",
    )

    plt.subplot(324)
    for i in range(0, len(Dz3_filtered)):
        plt.plot(f, 10 * np.log10(Dz3_filtered[i]), linewidth=0.5, color="gray")

    plt.plot(
        f,
        10 * np.log10(Dz3_filtered[i]),
        linewidth=2,
        color="gray",
        label="BHZ'''[Coherent Noise Removal]",
    )
    plt.plot(
        f,
        10 * np.log10(np.median(Dz3_filtered, axis=0)),
        linewidth=5.5,
        color="green",
        label="Median",
    )

    plt.xscale("log")
    plt.xlabel("Frequency [Hz]")
    plt.grid(True)
    plt.xlim([((st[0].stats.sampling_rate * 2) / nseg), 1])
    plt.plot(1 / nhnm[0], nhnm[1], "--k")
    plt.plot(1 / nlnm[0], nlnm[1], "--k")
    plt.legend(loc="upper right")
    plt.ylim([-200, -80])
    plt.xlim([0.005, 0.1])
    plt.text(
        0.05,
        0.95,
        "d)",
        transform=plt.gca().transAxes,
        fontsize=40,
        fontweight="bold",
        va="top",
    )

    plt.subplot(3, 2, (5, 6))

    plt.plot(
        f,
        10 * np.log10(np.median(Dz, axis=0)),
        linewidth=5,
        label="BHZ [Raw]",
        color="red",
    )
    plt.plot(
        f,
        10 * np.log10(np.median(Dz1_filtered, axis=0)),
        linewidth=5,
        label="BHZ'[Deglitch]",
        color="orange",
    )
    plt.plot(
        f,
        10 * np.log10(np.median(Dz2_filtered, axis=0)),
        linewidth=5,
        label="BHZ''[Rotation - Events]",
        color="blue",
    )
    plt.plot(
        f,
        10 * np.log10(np.median(Dz3_filtered, axis=0)),
        linewidth=5,
        label="BHZ'''[Coherent Noise Removal]",
        color="green",
    )

    plt.xscale("log")
    plt.xlabel("Frequency [Hz]")
    plt.ylabel("Acc [dB] ")
    plt.grid(True)
    plt.xlim([((st[0].stats.sampling_rate * 2) / nseg), 1])
    plt.plot(1 / nhnm[0], nhnm[1], "--k")
    plt.plot(1 / nlnm[0], nlnm[1], "--k")
    plt.legend(loc="upper right")
    plt.ylim([-170, -130])
    plt.xlim([0.005, 0.1])
    plt.text(
        0.025,
        0.95,
        "e)",
        transform=plt.gca().transAxes,
        fontsize=40,
        fontweight="bold",
        va="top",
    )

    plt.legend(loc="upper right")
    plt.tight_layout()

    plt.show()


def plot_psd_stage_overlay(st, st1, st2, st3, nseg=2**12):
    # Initialize lists for filtered data

    # Window size calculation

    # Compute for st
    """Whole-record vertical PSDs of four processing stages overlaid in one panel."""
    Z = st.select(component="Z")[0].data
    f, Dz = scipy.signal.welch(
        Z, fs=st[0].stats.sampling_rate, nperseg=nseg, noverlap=(nseg / 2)
    )
    Dz = Dz * (2 * np.pi * f) ** 4
    Dz1 = Dz.copy()

    # Compute for st1
    Z1 = st1.select(component="Z")[0].data
    _, Dz1 = scipy.signal.welch(
        Z1, fs=st1[0].stats.sampling_rate, nperseg=nseg, noverlap=(nseg / 2)
    )
    Dz1 = Dz1 * (2 * np.pi * f) ** 4

    # Compute for st2
    Z2 = st2.select(component="Z")[0].data
    _, Dz2 = scipy.signal.welch(
        Z2, fs=st2[0].stats.sampling_rate, nperseg=nseg, noverlap=(nseg / 2)
    )
    Dz2 = Dz2 * (2 * np.pi * f) ** 4

    # Compute for st3
    Z3 = st3.select(component="Z")[0].data
    _, Dz3 = scipy.signal.welch(
        Z3, fs=st3[0].stats.sampling_rate, nperseg=nseg, noverlap=(nseg / 2)
    )
    Dz3 = Dz3 * (2 * np.pi * f) ** 4

    plt.figure(dpi=300, figsize=(20, 20))

    plt.plot(f, 10 * np.log10(Dz), linewidth=5, label="BHZ [Raw]", color="red")
    plt.plot(f, 10 * np.log10(Dz1), linewidth=5, label="BHZ'", color="Orange")
    plt.plot(f, 10 * np.log10(Dz2), linewidth=5, label="BHZ''", color="blue")
    plt.plot(f, 10 * np.log10(Dz3), linewidth=5, label="BHZ'''", color="green")

    plt.xscale("log")
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Acc [dB] ")
    plt.grid(True)
    plt.xlim([((st[0].stats.sampling_rate * 2) / nseg), 1])
    plt.legend(loc="upper right", facecolor="lightgreen")
    plt.tick_params(axis="both", which="minor", length=10, width=1)
    plt.tick_params(axis="both", which="major", length=10, width=2)
    plt.ylim([-200, -80])
    plt.xlim([0.001, 1])

    plt.legend(loc="upper right", facecolor="lightgreen")
    plt.tight_layout()
    plt.show()


def plot_transfer_function(st, nseg=2**12, TP=5):
    """
    Plot the transfer function P/Z between the pressure and vertical channels.

    H = csd(Z, P) / S_zz is the pressure per unit of the vertical channel,
    with the phase of P relative to Z. It is the reciprocal of compliance
    (Z/P), with the opposite phase sign. Units are those of the input data.

    Parameters
    ----------
    st : Stream
        Seismic data stream.
    nseg : int, optional
        Number of segments for FFT. The default is 2**12.
    TP : int, optional
        Time for taper of 2 sides of each segment, uses Tukey window.
        The default is 5 minutes.
    """
    fs = st[0].stats.sampling_rate
    window = scipy.signal.windows.tukey(nseg, (TP * 60 * fs) / nseg)

    # Compute CSD and PSD
    f, Pxx = scipy.signal.welch(
        st.select(component="Z")[0].data,
        fs=fs,
        nperseg=nseg,
        noverlap=(nseg * 0.9),
        window=window,
    )
    f, Pxy = scipy.signal.csd(
        st.select(component="Z")[0].data,
        st.select(component="H")[0].data,
        fs=fs,
        nperseg=nseg,
        noverlap=(nseg * 0.9),
        window=window,
    )

    # Compute the transfer function H(f) = Pxy(f) / Pxx(f)
    H = Pxy / Pxx

    # Plot the magnitude and phase of the transfer function
    plt.figure(figsize=(25, 15), dpi=300)

    # Magnitude plot
    plt.subplot(1, 2, 1)
    plt.semilogx(f, 20 * np.log10(np.abs(H)), linewidth=3)
    plt.title("Transfer Function P/Z Magnitude")
    plt.xlabel("Frequency [Hz]")
    plt.ylabel("Magnitude [dB]")
    plt.grid(True)

    # Phase plot
    plt.subplot(1, 2, 2)
    plt.semilogx(f, np.angle(H, deg=True), linewidth=3)
    plt.title("Transfer Function P/Z Phase")
    plt.xlabel("Frequency [Hz]")
    plt.ylabel("Phase [degrees]")
    plt.grid(True)

    plt.tight_layout()
    plt.show()


@_keep_rcparams
def plot_coherence(st, nseg=2**12, TP=5):
    """
     Coherence between channels
     overlap = 0.5

    Parameters
    ----------
    st : Stream
    nseg : number of segment to calculate fft The default is 2**12.
    TP : time for taper of 2 side of eatch segments, uses tukey window.
    The default is 5 minutes.

    Returns
    -------
    None.

    """
    f, Czp = scipy.signal.coherence(
        st.select(component="Z")[0].data,
        st.select(component="H")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, C12 = scipy.signal.coherence(
        st.select(component="1")[0].data,
        st.select(component="2")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, Cz1 = scipy.signal.coherence(
        st.select(component="Z")[0].data,
        st.select(component="1")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, Cz2 = scipy.signal.coherence(
        st.select(component="Z")[0].data,
        st.select(component="2")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    plt.rcParams.update({"font.size": 25})
    plt.figure(dpi=300, figsize=((15, 15)))

    plt.subplot(221)
    plt.semilogx(f, Czp, color="b", linewidth=3, label="P & Z")
    plt.title(
        ""
        + st[0].stats.network
        + "."
        + st[0].stats.station
        + "  "
        + str(st[0].stats.starttime)[0:10]
        + "--"
        + str(st[0].stats.endtime)[0:10]
    )
    plt.ylabel("Squared coherence")
    plt.grid(True)
    plt.ylim([0, 1])
    plt.xlim([(2 / nseg), 1])
    plt.legend(loc="upper right")

    plt.subplot(222)
    plt.semilogx(f, C12, color="b", linewidth=3, label="H1 & H2")
    plt.grid(True)
    plt.ylim([0, 1])
    plt.xlim([(2 / nseg), 1])
    plt.legend(loc="upper right")

    plt.subplot(223)
    plt.semilogx(f, Cz1, color="b", linewidth=3, label="H1 & Z")
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Squared coherence")
    plt.grid(True)
    plt.ylim([0, 1])
    plt.xlim([(2 / nseg), 1])
    plt.legend(loc="upper right")

    plt.subplot(224)
    plt.semilogx(f, Cz2, color="b", linewidth=3, label="H2 & Z")
    plt.ylabel("Squared coherence")
    plt.grid(True)
    plt.ylim([0, 1])
    plt.xlim([(2 / nseg), 1])
    plt.legend(loc="upper right")

    plt.tight_layout()


def plot_compliance_coherence(st, nseg=2**12, TP=5):
    """
     Coherence between channels
     overlap = 0.9

    Parameters
    ----------
    st : Stream
    nseg : number of segment to calculate fft The default is 2**12.
    TP : time for taper of 2 side of eatch segments, uses tukey window.
    The default is 5 minutes.

    Returns
    -------
    None.

    """
    f, Czp = scipy.signal.coherence(
        st.select(component="Z")[0].data,
        st.select(component="H")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.9),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, C1p = scipy.signal.coherence(
        st.select(component="1")[0].data,
        st.select(component="H")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.9),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, C2p = scipy.signal.coherence(
        st.select(component="2")[0].data,
        st.select(component="H")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.9),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, C12 = scipy.signal.coherence(
        st.select(component="1")[0].data,
        st.select(component="2")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.9),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    plt.figure(dpi=300, figsize=((20, 20)))
    plt.suptitle(
        ""
        + st[0].stats.network
        + "."
        + st[0].stats.station
        + "  "
        + str(st[0].stats.starttime)[0:10]
        + "--"
        + str(st[0].stats.endtime)[0:10],
        y=0.95,
    )
    plt.subplot(221)
    plt.semilogx(f, Czp, color="b", linewidth=3, label="Z & P")

    plt.ylabel("Squared coherence")
    plt.grid(True)
    plt.ylim([0, 1])
    plt.xlim([(2 / nseg), 1])
    plt.legend(loc="upper right")

    plt.subplot(222)
    plt.semilogx(f, C12, color="b", linewidth=3, label="H1 & H2")
    plt.grid(True)
    plt.ylim([0, 1])
    plt.xlim([(2 / nseg), 1])
    plt.legend(loc="upper right")

    plt.subplot(223)
    plt.semilogx(f, C1p, color="b", linewidth=3, label="H1 & P")
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Squared coherence")
    plt.grid(True)
    plt.ylim([0, 1])
    plt.xlim([(2 / nseg), 1])
    plt.legend(loc="upper right")

    plt.subplot(224)
    plt.semilogx(f, C2p, color="b", linewidth=3, label="H2 & P")
    plt.ylabel("Squared coherence")
    plt.grid(True)
    plt.ylim([0, 1])
    plt.xlim([(2 / nseg), 1])
    plt.legend(loc="upper right")

    plt.tight_layout()


@_keep_rcparams
def plot_coherence_windows(st, tw=1, nseg=2**12, lim=(0.005, 0.1), TP=5):
    """
     Coherence Over time
     Coherogram
     overlap = 0.5

    Parameters
    ----------
    st : Stream
    tw : Time in hour for sliding window. The default is 1 hour.
    nseg : number of segment to calculate fft The default is 2**12.
        A window must hold at least ``nseg`` samples (tw*3600*fs >= nseg).
    TP : time for taper of 2 side of eatch segments, uses tukey window.
    The default is 5 minutes.

    Returns
    -------
    None.

    """
    jj = 1
    ws = int(tw * 60 * 60 * st[0].stats.sampling_rate)
    if ws < nseg:
        raise ValueError(
            f"tw*3600*fs = {ws} samples is shorter than nseg = {nseg}; "
            "increase tw or reduce nseg"
        )
    Z, nd = sliding_window(st.select(component="Z")[0].data, ws=ws, hann=True)
    P, nd = sliding_window(st.select(component="H")[0].data, ws=ws, hann=True)

    f, Czp = scipy.signal.coherence(
        Z,
        P,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        nfft=nseg * jj,
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )
    number_month = max(
        1, (st[0].stats.endtime - st[0].stats.starttime) // (30 * 24 * 3600 / 7)
    )

    dates = []
    for i in range(0, int(number_month) + 1):
        dates.append(
            str(
                st[0].stats.starttime
                + (st[0].stats.endtime - st[0].stats.starttime) * i / number_month
            )[0:10]
        )

    f1 = np.argmin(np.abs(f - 0.007))
    f2 = np.argmin(np.abs(f - 0.015))
    treshhold_coh = 0.9
    Czp_High = []
    plt.rcParams.update({"font.size": 40})
    plt.figure(dpi=300, figsize=(25, 20))
    for i in range(0, len(Czp)):
        if np.mean(Czp[i][f1:f2]) < treshhold_coh:
            plt.semilogx(f, Czp[i], linewidth=0.5, color="r")

    for i in range(0, len(Czp)):
        if np.mean(Czp[i][f1:f2]) > treshhold_coh:
            plt.semilogx(f, Czp[i], linewidth=1, color="g")
            Czp_High.append(Czp[i])
    plt.semilogx(f, np.mean(Czp, axis=0), linewidth=5, color="b", label="Mean")
    plt.semilogx(
        f, np.mean(Czp_High, axis=0), linewidth=5, color="black", label="Mean-High"
    )

    plt.title(
        "Coherence (P&Z)"
        + "  for every "
        + str(tw)
        + " hours  "
        + st[0].stats.network
        + "."
        + st[0].stats.station
        + "  "
        + str(st[0].stats.starttime)[0:10]
        + "--"
        + str(st[0].stats.endtime)[0:10]
    )
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Squared coherence")
    plt.grid(True)
    plt.ylim([0, 1])
    plt.xlim(lim[0], lim[1])
    plt.tick_params(axis="both", which="minor", length=10, width=1)
    plt.tick_params(axis="both", which="major", length=10, width=2)

    plt.legend(loc="lower right", facecolor="lightgreen")

    plt.tight_layout()

    plt.rcParams.update({"font.size": 40})
    plt.figure(dpi=300, figsize=(20, 20))
    # Row 0 is the first window: draw it at 0 h, not at the top.
    plt.imshow(
        Czp, aspect="auto", extent=[f[0], f[len(f) - 1], 0, nd * tw], origin="lower"
    )

    plt.tick_params(axis="both", which="minor", length=10, width=1)
    plt.tick_params(axis="both", which="major", length=10, width=2)

    plt.xscale("log")
    plt.xlim(lim[0], lim[1])
    plt.ylabel("Time (Hour)")
    plt.xlabel("Frequency (Hz)")
    plt.title("Coherence Between P and Z  As Function of Time")
    color_bar = plt.colorbar(format="%.1f ")  # You can adjust the format as needed
    color_bar.set_label("Squared coherence")
    color_bar.ax.tick_params(labelsize=25)
    plt.tight_layout()


def plot_spectrogram(st, nseg=2**12):
    """Spectrograms of the BHZ, BH1, BH2 and BDH channels of ``st``.

    Seismic channels are shown as displacement PSD (no omega^4 factor).
    """

    f, t, Sh1 = scipy.signal.spectrogram(
        st.select(component="1")[0].data,
        fs=st.select(component="1")[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
    )
    f, t, Sh2 = scipy.signal.spectrogram(
        st.select(component="2")[0].data,
        fs=st.select(component="2")[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
    )
    f, t, Sz = scipy.signal.spectrogram(
        st.select(component="Z")[0].data,
        fs=st.select(component="Z")[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
    )
    f, t, Sp = scipy.signal.spectrogram(
        st.select(component="H")[0].data,
        fs=st.select(component="H")[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
    )

    disp_label = "Displacement $(m^2/Hz)$ [dB]"
    pres_label = "Pressure $(Pa^2/Hz)$[dB]"
    plt.figure(dpi=300, figsize=(8, 8))

    plt.subplot(4, 1, 1)
    plt.pcolormesh(t, f, 10 * np.log10(Sh1), cmap="jet")
    plt.ylabel("Frequency [Hz]")
    plt.yscale("log")
    plt.ylim([(st[0].stats.sampling_rate * 2 / nseg), 1])
    plt.title("BH1")
    plt.colorbar(label=disp_label)

    plt.subplot(4, 1, 2)
    plt.pcolormesh(t, f, 10 * np.log10(Sh2), cmap="jet")
    plt.ylabel("Frequency [Hz]")
    plt.yscale("log")
    plt.ylim([(st[0].stats.sampling_rate * 2 / nseg), 1])
    plt.title("BH2")
    plt.colorbar(label=disp_label)

    plt.subplot(4, 1, 3)
    plt.pcolormesh(t, f, 10 * np.log10(Sz), cmap="jet")
    plt.ylabel("Frequency [Hz]")
    plt.yscale("log")
    plt.ylim([(st[0].stats.sampling_rate * 2 / nseg), 1])
    plt.title("BHZ")
    plt.colorbar(label=disp_label)

    plt.subplot(4, 1, 4)
    plt.pcolormesh(t, f, 10 * np.log10(Sp), cmap="jet")
    plt.ylabel("Frequency [Hz]")
    plt.yscale("log")
    plt.ylim([(st[0].stats.sampling_rate * 2 / nseg), 1])
    plt.title("BDH")
    plt.colorbar(label=pres_label)
    plt.tight_layout()

    ###############################################################################

    # for the second and forth plot i put manually, i wanted to chose 10e-2. it can be automatically.

    plt.figure(dpi=300, figsize=(12, 16))
    plt.subplot(2, 2, 1)
    plt.pcolormesh(f, t, 10 * np.log10(Sz.T), cmap="jet")

    plt.ylabel("Time [sec]")
    plt.xscale("log")
    plt.xlim([0.005, 1])
    plt.title("BHZ")

    plt.subplot(2, 2, 2)
    plt.pcolormesh(f, t, 10 * np.log10(Sp.T), cmap="jet")
    plt.ylabel("Time [sec]")
    plt.xscale("log")
    plt.xlim([0.005, 1])
    plt.title("BDH")
    plt.tight_layout()

    plt.subplot(2, 2, 3)
    plt.plot(t, Sz[20])

    plt.xlim([0, t[len(t) - 1]])
    plt.ylabel(f"BHZ PSD at {f[20]:.4f} Hz $(m^2/Hz)$")
    plt.xlabel("Time [sec]")
    plt.yscale("log")
    plt.grid(True)

    plt.subplot(2, 2, 4)
    plt.plot(t, Sp[10])
    plt.xlim([0, t[len(t) - 1]])
    plt.ylabel(f"BDH PSD at {f[10]:.4f} Hz $(Pa^2/Hz)$")
    plt.xlabel("Time [sec]")
    plt.yscale("log")
    plt.grid(True)
    plt.tight_layout()


def plot_coherogram(st, nseg=2**12, tw=1):
    """Pressure and acceleration spectrograms and the Z-P coherogram in ``tw``-hour windows.

    The 0.8 threshold applies to the squared coherence (amplitude 0.89).
    """
    f_min = 0.007
    f_max = 0.018
    Tresh_coh = 0.8
    Tresh_Dz = -170
    Tresh_Dp = 25

    TP = 5
    f, t, Sz = scipy.signal.spectrogram(
        st.select(component="Z")[0].data,
        fs=st[3].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        window="hann",
    )
    f, t, Sp = scipy.signal.spectrogram(
        st.select(component="H")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        window="hann",
    )

    ws = int(tw * 60 * 60 * st[0].stats.sampling_rate)
    # No outer taper: it would lower the Welch PSD by about 4 dB (mean Hann^2 = 3/8).
    Z, nd = sliding_window(st.select(component="Z")[0].data, ws=ws, hann=False)
    P, nd = sliding_window(st.select(component="H")[0].data, ws=ws, hann=False)

    f, Czp = scipy.signal.coherence(
        Z,
        P,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, Dzz = scipy.signal.welch(
        Z,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, Dpp = scipy.signal.welch(
        P,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    number_month = max(
        1, (st[0].stats.endtime - st[0].stats.starttime) // (30 * 24 * 3600)
    )

    f1 = np.argmin(np.abs(f - f_min))
    f2 = np.argmin(np.abs(f - f_max))

    dates = []
    for i in range(0, int(number_month) + 1):
        dates.append(
            str(
                st[0].stats.starttime
                + (st[0].stats.endtime - st[0].stats.starttime) * i / number_month
            )[0:10]
        )

    tick_positions = [
        int(i * max(0, len(Sz[0]) - 1) / max(1, len(dates) - 1))
        for i in range(len(dates))
    ]

    t2 = np.arange(0, len(t))

    # Explicit colormap: plt.set_cmap would change the session default.
    cmap = "viridis"
    norm_z = mpl.colors.Normalize(vmin=-190, vmax=-150)
    norm_p = mpl.colors.Normalize(vmin=-60, vmax=50)
    norm_coh = mpl.colors.Normalize(vmin=0, vmax=1)

    plt.figure(dpi=300, figsize=(30, 30))
    plt.suptitle(str(st[0].stats.network) + "." + str(st[0].stats.station))
    plt.subplot(131)
    plt.pcolormesh(f, t2, 10 * np.log10(Sp.T), norm=norm_p, cmap=cmap)
    plt.xlabel("Frequency [Hz]")
    plt.ylabel("Time [Date]")
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.title("Spectrogram BDH", y=1.025)
    plt.vlines(f[f1], 0, t2[-1], linewidth=5, linestyle="dashed", color="black")
    plt.vlines(f[f2], 0, t2[-1], linewidth=5, linestyle="dashed", color="black")

    plt.yticks(tick_positions, dates, rotation=0)

    plt.tick_params(axis="both", which="minor", length=10, width=1)
    plt.tick_params(axis="both", which="major", length=10, width=2)

    plt.colorbar(label="Pressure $(Pa^2/Hz)$[dB]", orientation="vertical")
    plt.tight_layout()

    plt.subplot(132)
    plt.pcolormesh(
        f, t2, 10 * np.log10(Sz.T * (2 * np.pi * f) ** 4), norm=norm_z, cmap=cmap
    )
    plt.xlabel("Frequency [Hz]")
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.title("Spectrogram BHZ", y=1.025)
    plt.yticks([])
    plt.colorbar(label="Acceleration$((m/s^2)^2/Hz)$ [dB] ", orientation="vertical")
    plt.vlines(f[f1], 0, t2[-1], linewidth=5, linestyle="dashed", color="black")
    plt.vlines(f[f2], 0, t2[-1], linewidth=5, linestyle="dashed", color="black")

    plt.tick_params(axis="both", which="minor", length=10, width=1)
    plt.tick_params(axis="both", which="major", length=10, width=2)
    plt.subplot(133)
    plt.pcolormesh(f, np.arange(0, len(Czp)), Czp, norm=norm_coh, cmap=cmap)
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.xlabel("Frequency [Hz]")
    plt.xscale("log")
    plt.title("Coherogram", y=1.025)
    cbar = plt.colorbar(label="Squared coherence", orientation="vertical")
    plt.yticks([])
    plt.tight_layout()
    cbar.set_ticks([round(tick, 1) for tick in cbar.get_ticks()])
    plt.vlines(f[f1], 0, nd, linewidth=5, linestyle="dashed", color="black")
    plt.vlines(f[f2], 0, nd, linewidth=5, linestyle="dashed", color="black")
    plt.ylim([0, nd])
    plt.tick_params(axis="both", which="minor", length=10, width=1)
    plt.tick_params(axis="both", which="major", length=10, width=2)

    good_windows = []
    bad_windows = []

    for i in range(0, len(Dzz)):
        if (
            10 * np.log10(np.median(Dzz[i, f1:f2] * (2 * np.pi * f[f1:f2]) ** 4))
            > Tresh_Dz
            and 10 * np.log10(np.median(Dpp[i, f1:f2])) > Tresh_Dp
            and np.median(Czp[i, f1:f2]) > Tresh_coh
        ):
            good_windows.append(i)
        else:
            bad_windows.append(i)

    tick_positions_2 = [
        int(i * max(0, len(Dpp) - 1) / max(1, len(dates) - 1))
        for i in range(len(dates))
    ]

    plt.figure(dpi=300, figsize=(30, 25))
    plt.subplot(131)

    f1 = np.argmin(np.abs(f - f_min))
    f2 = np.argmin(np.abs(f - f_max))
    plt.plot(
        10 * np.log10(np.median(Dpp[:, f1:f2], axis=1)), np.arange(0, len(Czp)), "b"
    )
    plt.plot(
        10 * np.log10(plot_smooth(np.median(Dpp[:, f1:f2], axis=1), 10, 1)),
        np.arange(0, len(Czp)),
        "black",
        linewidth=5,
    )
    plt.xlabel("$Pa^2/Hz$ [dB]")
    plt.ylabel("Time [Date]")
    plt.title("Spectrogram Pressure Data")
    plt.grid(True)
    plt.ylim([0, len(Czp)])
    plt.yticks(tick_positions_2, dates, rotation=60)
    plt.tight_layout()
    plt.xlim([20, 40])

    plt.subplot(132)

    plt.plot(
        10 * np.log10((np.median(Dzz[:, f1:f2] * (2 * np.pi * f[f1:f2]) ** 4, axis=1))),
        np.arange(0, len(Czp)),
        "b",
    )
    plt.plot(
        10
        * np.log10(
            (
                plot_smooth(
                    np.median(Dzz[:, f1:f2] * (2 * np.pi * f[f1:f2]) ** 4, axis=1),
                    10,
                    1,
                )
            )
        ),
        np.arange(0, len(Czp)),
        "black",
        linewidth=5,
    )
    plt.xlabel("$(m/s^2)^2/Hz$ [dB]")

    plt.title("Spectrogram Seismic Data")
    plt.grid(True)
    plt.ylim([0, len(Czp)])

    plt.yticks([])

    plt.tight_layout()
    plt.xlim([-180, -120])

    plt.subplot(133)

    f1 = np.argmin(np.abs(f - f_min))
    f2 = np.argmin(np.abs(f - f_max))
    plt.plot(np.median(Czp[:, f1:f2], axis=1), np.arange(0, len(Czp)), "b")
    plt.plot(
        plot_smooth(np.median(Czp[:, f1:f2], axis=1), 10, 1),
        np.arange(0, len(Czp)),
        "black",
        linewidth=5,
    )
    plt.vlines(
        x=Tresh_coh,
        ymin=0,
        ymax=len(Czp),
        linestyles="dashed",
        color="r",
        label="0.80 threshold (squared)",
        linewidth=5,
    )
    for ii in range(0, len(good_windows)):
        plt.axhspan(good_windows[ii], good_windows[ii] + 1, color="green", alpha=0.5)
    for ii in range(0, len(bad_windows)):
        plt.axhspan(bad_windows[ii], bad_windows[ii] + 1, color="lightcoral", alpha=0.5)
    plt.xlabel("Squared coherence")
    plt.title("Coherogram")
    plt.grid(True)
    plt.ylim([0, len(Czp)])
    plt.xlim([0, 1])
    plt.yticks([])

    plt.tight_layout()

    # Set the number of decimal places in the colorbar ticks

    plt.tight_layout()


def plot_coherogram_daily(st, nseg=2**12, data_indetvarl=7):
    """Spectrograms of the four channels over time, labelled every ``data_indetvarl`` days."""

    f, t, Sz = scipy.signal.spectrogram(
        st.select(component="Z")[0].data,
        fs=st.select(component="Z")[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        window="hann",
    )
    f, t, Sh1 = scipy.signal.spectrogram(
        st.select(component="1")[0].data,
        fs=st.select(component="1")[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        window="hann",
    )
    f, t, Sh2 = scipy.signal.spectrogram(
        st.select(component="2")[0].data,
        fs=st.select(component="2")[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        window="hann",
    )
    f, t, Sp = scipy.signal.spectrogram(
        st.select(component="H")[0].data,
        fs=st.select(component="H")[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        window="hann",
    )

    number_month = max(
        1, (st[0].stats.endtime - st[0].stats.starttime) // (data_indetvarl * 24 * 3600)
    )

    dates = []
    for i in range(0, int(number_month) + 1):
        dates.append(
            str(
                st[0].stats.starttime
                + (st[0].stats.endtime - st[0].stats.starttime) * i / number_month
            )[0:10]
        )

    tick_positions = [
        int(i * max(0, len(Sz[0]) - 1) / max(1, len(dates) - 1))
        for i in range(len(dates))
    ]

    t2 = np.arange(0, len(t))

    # Explicit colormap: plt.set_cmap would change the session default.
    cmap = "viridis_r"
    norm_z = mpl.colors.Normalize(vmin=-190, vmax=-150)
    norm_p = mpl.colors.Normalize(vmin=-60, vmax=50)
    norm_h = mpl.colors.Normalize(vmin=-180, vmax=-80)

    plt.figure(dpi=300, figsize=(40, 30))
    plt.suptitle(str(st[0].stats.network) + "." + str(st[0].stats.station))
    plt.subplot(141)
    plt.pcolormesh(f, t2, 10 * np.log10(Sp.T), norm=norm_p, cmap=cmap)
    plt.xlabel("Frequency [Hz]")
    plt.ylabel("Time [Date]")
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.title("Spectrogram BDH", y=1.025)

    plt.yticks(tick_positions, dates, rotation=0)

    plt.tick_params(axis="both", which="minor", length=10, width=1)
    plt.tick_params(axis="both", which="major", length=10, width=2)

    plt.colorbar(label="Pressure $(Pa^2/Hz)$[dB]", orientation="vertical")
    plt.tight_layout()

    plt.subplot(142)
    plt.pcolormesh(
        f, t2, 10 * np.log10(Sz.T * (2 * np.pi * f) ** 4), norm=norm_z, cmap=cmap
    )
    plt.xlabel("Frequency [Hz]")
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.title("Spectrogram BHZ", y=1.025)
    plt.yticks([])
    plt.colorbar(label="Acceleration$((m/s^2)^2/Hz)$ [dB] ", orientation="vertical")

    plt.subplot(143)
    plt.pcolormesh(
        f, t2, 10 * np.log10(Sh1.T * (2 * np.pi * f) ** 4), norm=norm_h, cmap=cmap
    )
    plt.xlabel("Frequency [Hz]")
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.title("Spectrogram BH1", y=1.025)
    plt.yticks([])
    plt.colorbar(label="Acceleration$((m/s^2)^2/Hz)$ [dB] ", orientation="vertical")

    plt.subplot(144)
    plt.pcolormesh(
        f, t2, 10 * np.log10(Sh2.T * (2 * np.pi * f) ** 4), norm=norm_h, cmap=cmap
    )
    plt.xlabel("Frequency [Hz]")
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.title("Spectrogram BH2", y=1.025)
    plt.yticks([])
    plt.colorbar(label="Acceleration$((m/s^2)^2/Hz)$ [dB] ", orientation="vertical")


def plot_coherogram_processing_stages(st, st1, st2, st3, nseg=2**11, tw=1):
    """Z-P coherograms of four processing stages.

    Stages in the order of the pipeline: ``st`` raw with earthquake spans
    removed, ``st1`` deglitched, ``st2`` tilt-rotated with local events
    removed, ``st3`` with horizontal-coherent noise removed.
    """
    f_min = 0.008
    f_max = 0.020

    TP = 5

    f, t, Sz = scipy.signal.spectrogram(
        st.select(component="Z")[0].data,
        fs=st[3].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        window="hann",
    )

    ws = int(tw * 60 * 60 * st[0].stats.sampling_rate)
    Z, nd = sliding_window(st.select(component="Z")[0].data, ws=ws, hann=True)
    Z1, nd = sliding_window(st1.select(component="Z")[0].data, ws=ws, hann=True)
    Z2, nd = sliding_window(st2.select(component="Z")[0].data, ws=ws, hann=True)
    Z3, nd = sliding_window(st3.select(component="Z")[0].data, ws=ws, hann=True)

    P, nd = sliding_window(st.select(component="H")[0].data, ws=ws, hann=True)

    f, Czp = scipy.signal.coherence(
        Z,
        P,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, Czp1 = scipy.signal.coherence(
        Z1,
        P,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, Czp2 = scipy.signal.coherence(
        Z2,
        P,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, Czp3 = scipy.signal.coherence(
        Z3,
        P,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    number_month = max(
        1, (st[0].stats.endtime - st[0].stats.starttime) // (1 * 24 * 3600)
    )

    f1 = np.argmin(np.abs(f - f_min))
    f2 = np.argmin(np.abs(f - f_max))

    dates = []
    for i in range(0, int(number_month) + 1):
        dates.append(
            str(
                st[0].stats.starttime
                + (st[0].stats.endtime - st[0].stats.starttime) * i / number_month
            )[0:10]
        )

    tick_positions = [
        int(i * max(0, len(Czp) - 1) / max(1, len(dates) - 1))
        for i in range(len(dates))
    ]

    # Explicit colormap: plt.set_cmap would change the session default.
    cmap = "viridis"

    norm_coh = mpl.colors.Normalize(vmin=0, vmax=1)

    plt.figure(
        dpi=300, figsize=(40, 30)
    )  # Adjusted figsize to better suit the new layout
    plt.suptitle("Squared Coherence Between Vertical Acceleration and Pressure")
    plt.subplot(141)
    plt.pcolormesh(f, np.arange(0, len(Czp)), Czp, norm=norm_coh, cmap=cmap)
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.xlabel("Frequency [Hz]")
    plt.ylabel("Time [Date]")

    plt.xscale("log")
    plt.title("Raw", y=1.025)
    cbar = plt.colorbar()

    plt.yticks([])
    plt.tight_layout()
    plt.yticks(tick_positions, dates, rotation=60)

    cbar.set_ticks([round(tick, 1) for tick in cbar.get_ticks()])
    plt.vlines(f[f1], 0, nd, linewidth=7, linestyle="dashed", color="red")
    plt.vlines(f[f2], 0, nd, linewidth=7, linestyle="dashed", color="red")
    plt.ylim([0, nd])

    plt.subplot(142)
    plt.pcolormesh(f, np.arange(0, len(Czp1)), Czp1, norm=norm_coh, cmap=cmap)
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.xlabel("Frequency [Hz]")
    plt.xscale("log")
    plt.title("Glitch Removal", y=1.025)
    cbar = plt.colorbar()

    plt.yticks([])
    plt.tight_layout()
    cbar.set_ticks([round(tick, 1) for tick in cbar.get_ticks()])
    plt.vlines(f[f1], 0, nd, linewidth=7, linestyle="dashed", color="red")
    plt.vlines(f[f2], 0, nd, linewidth=7, linestyle="dashed", color="red")
    plt.ylim([0, nd])

    plt.subplot(143)
    plt.pcolormesh(f, np.arange(0, len(Czp2)), Czp2, norm=norm_coh, cmap=cmap)
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.xlabel("Frequency [Hz]")
    plt.xscale("log")
    plt.title("Tilt Reduction - Event Removal", y=1.025)
    cbar = plt.colorbar()
    plt.yticks([])
    plt.tight_layout()
    cbar.set_ticks([round(tick, 1) for tick in cbar.get_ticks()])
    plt.vlines(f[f1], 0, nd, linewidth=7, linestyle="dashed", color="red")
    plt.vlines(f[f2], 0, nd, linewidth=7, linestyle="dashed", color="red")
    plt.ylim([0, nd])

    plt.subplot(144)
    plt.pcolormesh(f, np.arange(0, len(Czp3)), Czp3, norm=norm_coh, cmap=cmap)
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.xlabel("Frequency [Hz]")
    plt.xscale("log")
    plt.title("Coherent Noise Removal", y=1.025)
    cbar = plt.colorbar()
    plt.yticks([])
    plt.tight_layout()
    cbar.set_ticks([round(tick, 1) for tick in cbar.get_ticks()])
    plt.vlines(f[f1], 0, nd, linewidth=7, linestyle="dashed", color="red")
    plt.vlines(f[f2], 0, nd, linewidth=7, linestyle="dashed", color="red")
    plt.ylim([0, nd])

    plt.subplots_adjust(
        left=0.05, right=0.95, top=0.93, bottom=0.07, wspace=0.02, hspace=0.2
    )
    plt.tight_layout(pad=1.0, w_pad=0, h_pad=2.0)


def plot_coherogram_thresholds(st, nseg=2**12, tw=1):
    """Pressure/acceleration coherogram with spectrograms, as ``plot_coherogram`` with the selection-band layout."""
    f_min = 0.007
    f_max = 0.020
    Tresh_coh = 0.8
    Tresh_Dz = -170
    Tresh_Dp = 25

    TP = 5
    f, t, Sz = scipy.signal.spectrogram(
        st.select(component="Z")[0].data,
        fs=st[3].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        window="hann",
    )
    f, t, Sp = scipy.signal.spectrogram(
        st.select(component="H")[0].data,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg / 2),
        window="hann",
    )

    ws = int(tw * 60 * 60 * st[0].stats.sampling_rate)
    # No outer taper: it would lower the Welch PSD by about 4 dB (mean Hann^2 = 3/8).
    Z, nd = sliding_window(st.select(component="Z")[0].data, ws=ws, hann=False)
    P, nd = sliding_window(st.select(component="H")[0].data, ws=ws, hann=False)

    f, Czp = scipy.signal.coherence(
        Z,
        P,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, Dzz = scipy.signal.welch(
        Z,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    f, Dpp = scipy.signal.welch(
        P,
        fs=st[0].stats.sampling_rate,
        nperseg=nseg,
        noverlap=(nseg * 0.5),
        window=scipy.signal.windows.tukey(
            nseg, (TP * 60 * st[0].stats.sampling_rate) / nseg
        ),
    )

    number_month = max(
        1, (st[0].stats.endtime - st[0].stats.starttime) // (1 * 24 * 3600)
    )

    f1 = np.argmin(np.abs(f - f_min))
    f2 = np.argmin(np.abs(f - f_max))

    dates = []
    for i in range(0, int(number_month) + 1):
        dates.append(
            str(
                st[0].stats.starttime
                + (st[0].stats.endtime - st[0].stats.starttime) * i / number_month
            )[0:10]
        )

    tick_positions = [
        int(i * max(0, len(Sz[0]) - 1) / max(1, len(dates) - 1))
        for i in range(len(dates))
    ]

    t2 = np.arange(0, len(t))

    # Explicit colormap: plt.set_cmap would change the session default.
    cmap = "viridis"

    norm_z = mpl.colors.Normalize(vmin=-190, vmax=-150)
    norm_p = mpl.colors.Normalize(vmin=-60, vmax=50)
    norm_coh = mpl.colors.Normalize(vmin=0, vmax=1)

    good_windows = []
    bad_windows = []

    for i in range(0, len(Dzz)):
        if (
            10 * np.log10(np.median(Dzz[i, f1:f2] * (2 * np.pi * f[f1:f2]) ** 4))
            > Tresh_Dz
            and 10 * np.log10(np.median(Dpp[i, f1:f2])) > Tresh_Dp
            and np.median(Czp[i, f1:f2]) > Tresh_coh
        ):
            good_windows.append(i)
        else:
            bad_windows.append(i)

    import matplotlib.gridspec as gridspec

    plt.figure(
        dpi=300, figsize=(40, 20)
    )  # Adjusted figsize to better suit the new layout
    gs = gridspec.GridSpec(
        1, 6, width_ratios=[3, 1, 3, 1, 3, 1]
    )  # Adjust ratios as needed

    # Subplot 1 (twice the width)
    plt.subplot(gs[0])
    # Your plotting commands for subplot 1...
    plt.pcolormesh(f, t2, 10 * np.log10(Sp.T), norm=norm_p, cmap=cmap)
    plt.xlabel("Frequency [Hz]")
    plt.ylabel("Time [Date]")
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.title("Pressure Spectrogram", y=1.025)
    plt.vlines(f[f1], 0, t2[-1], linewidth=7, linestyle="dashed", color="red")
    plt.vlines(f[f2], 0, t2[-1], linewidth=7, linestyle="dashed", color="red")

    plt.yticks(tick_positions, dates, rotation=60)

    plt.colorbar(label="Pressure $(Pa^2/Hz)$[dB]", orientation="vertical")
    plt.tight_layout()
    # Subplot 2 (half the width of subplot 1)
    plt.subplot(gs[1])
    # Your plotting commands for subplot 2...
    f1 = np.argmin(np.abs(f - f_min))
    f2 = np.argmin(np.abs(f - f_max))
    plt.plot(
        10 * np.log10(np.median(Dpp[:, f1:f2], axis=1)), np.arange(0, len(Czp)), "b"
    )
    plt.plot(
        10 * np.log10(plot_smooth(np.median(Dpp[:, f1:f2], axis=1), 10, 1)),
        np.arange(0, len(Czp)),
        "black",
        linewidth=5,
    )

    plt.xlabel("$Pa^2/Hz$ [dB]")
    plt.grid(True)
    plt.ylim([0, len(Czp)])
    plt.tight_layout()
    plt.yticks([])
    # Subplot 3 (twice the width, next to subplot 2)
    plt.subplot(gs[2])
    # Your plotting commands for subplot 3...
    plt.pcolormesh(
        f, t2, 10 * np.log10(Sz.T * (2 * np.pi * f) ** 4), norm=norm_z, cmap=cmap
    )
    plt.xlabel("Frequency [Hz]")
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.title("Vertical Acceleration Spectrogram", y=1.025)
    plt.yticks([])
    plt.colorbar(label="Acceleration$((m/s^2)^2/Hz)$ [dB] ", orientation="vertical")
    plt.vlines(f[f1], 0, t2[-1], linewidth=7, linestyle="dashed", color="red")
    plt.vlines(f[f2], 0, t2[-1], linewidth=7, linestyle="dashed", color="red")

    # Subplot 4 (half the width of subplot 3)
    plt.subplot(gs[3])
    # Your plotting commands for subplot 4...
    plt.plot(
        10 * np.log10((np.median(Dzz[:, f1:f2] * (2 * np.pi * f[f1:f2]) ** 4, axis=1))),
        np.arange(0, len(Czp)),
        "b",
    )
    plt.plot(
        10
        * np.log10(
            (
                plot_smooth(
                    np.median(Dzz[:, f1:f2] * (2 * np.pi * f[f1:f2]) ** 4, axis=1),
                    10,
                    1,
                )
            )
        ),
        np.arange(0, len(Czp)),
        "black",
        linewidth=5,
    )
    plt.xlabel("$(m/s^2)^2/Hz$ [dB]")
    plt.grid(True)
    plt.ylim([0, len(Czp)])
    plt.yticks([])
    plt.tight_layout()
    plt.xlim([-180, -140])

    # Subplot 5 (twice the width, next to subplot 4)
    plt.subplot(gs[4])
    # Your plotting commands for subplot 5...
    plt.pcolormesh(f, np.arange(0, len(Czp)), Czp, norm=norm_coh, cmap=cmap)
    plt.xscale("log")
    plt.xlim(0.005, 0.1)
    plt.xlabel("Frequency [Hz]")
    plt.xscale("log")
    plt.title("Coherogram ( Pressure / Acceleration )", y=1.025)
    cbar = plt.colorbar(label="Squared coherence", orientation="vertical")
    plt.yticks([])
    plt.tight_layout()
    cbar.set_ticks([round(tick, 1) for tick in cbar.get_ticks()])
    plt.vlines(f[f1], 0, t2[-1], linewidth=7, linestyle="dashed", color="red")
    plt.vlines(f[f2], 0, t2[-1], linewidth=7, linestyle="dashed", color="red")

    plt.ylim([0, nd])
    # Subplot 6 (half the width of subplot 5)
    plt.subplot(gs[5])
    # Your plotting commands for subplot 6...
    f1 = np.argmin(np.abs(f - f_min))
    f2 = np.argmin(np.abs(f - f_max))
    plt.plot(np.median(Czp[:, f1:f2], axis=1), np.arange(0, len(Czp)), "b")
    plt.plot(
        plot_smooth(np.median(Czp[:, f1:f2], axis=1), 10, 1),
        np.arange(0, len(Czp)),
        "black",
        linewidth=5,
    )
    plt.vlines(
        x=Tresh_coh,
        ymin=0,
        ymax=len(Czp),
        linestyles="dashed",
        color="r",
        label="0.80 threshold (squared)",
        linewidth=5,
    )
    for ii in range(0, len(good_windows)):
        plt.axhspan(good_windows[ii], good_windows[ii] + 1, color="green", alpha=0.6)
    for ii in range(0, len(bad_windows)):
        plt.axhspan(bad_windows[ii], bad_windows[ii] + 1, color="white", alpha=0.5)
    plt.xlabel("Squared coherence")
    plt.grid(True)
    plt.ylim([0, len(Czp)])
    plt.xlim([0, 1])
    plt.yticks([])
    plt.subplots_adjust(
        left=0.05, right=0.95, top=0.93, bottom=0.07, wspace=0.02, hspace=0.2
    )
    plt.tight_layout(pad=1.0, w_pad=0, h_pad=2.0)


def plot_vertical_comparison(stream1, stream2):
    """Overlay the vertical traces of two streams (e.g. before and after cleaning)."""

    plt.figure(dpi=300)
    plt.plot(stream1.select(channel="*Z")[0], color="gray")
    plt.plot(stream2.select(channel="*Z")[0], color="black")
