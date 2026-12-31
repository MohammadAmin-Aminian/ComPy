import sys

sys.path.insert(0, "code")
sys.argv = ["x", "chk"]
import numpy as np, obspy, subprocess, warnings

warnings.filterwarnings("ignore")
import iris_ppsd as I
from obspy.signal import PPSD

D = I.D


def get(n, s, c, a, b, tag):
    q = f"net={n}&sta={s}&cha={c}&loc=--&starttime={a}&endtime={b}"
    I.curl(f"{D}/dataselect/1/query?{q}", f"chk/raw/{tag}.ms")
    I.curl(
        f"{D}/station/1/query?net={n}&sta={s}&cha={c}&loc=--&level=response",
        f"chk/raw/{tag}.xml",
    )
    return obspy.read(f"chk/raw/{tag}.ms"), obspy.read_inventory(f"chk/raw/{tag}.xml")


def mine(st, inv, h=3, seg=2700):
    R = []
    for x in st:
        fs = x.stats.sampling_rate
        N = int(seg * fs)
        w = np.hanning(N)
        f = np.fft.rfftfreq(N, 1 / fs)[1:]
        H = abs(
            inv.get_response(
                x.id, x.stats.starttime + 1
            ).get_evalresp_response_for_frequencies(f, output="DEF")
        )
        m = int(h * 3600 * fs)
        for a in range(0, x.stats.npts - m + 1, m):
            d = x.data[a : a + m].astype(float)
            P = []
            for k in range(0, m - N + 1, N // 2):
                s = d[k : k + N]
                s = s - np.polyval(np.polyfit(np.arange(N), s, 1), np.arange(N))
                P.append(2 * abs(np.fft.rfft(s * w))[1:] ** 2 / (fs * (w**2).sum()))
            ok = f < 0.4 * fs
            R.append((f[ok], np.mean(P, 0)[ok] / H[ok] ** 2))
    return np.nanmedian(I.binned(R), 0)


q = np.array([5, 8, 15, 30, 60, 100, 150])
at = lambda T, y: np.array([np.interp(np.log(v), np.log(T), y) for v in q])
# A: archive PPSD (rate of change of pressure) against this code, station J23A, same three months
st, inv = get("7D", "J23A", "LDH", "2011-12-01", "2012-03-01", "A")
print(st[0].id, inv[0][0][0].sensor.description)
m = mine(st, inv)
d = np.array(
    [
        tuple(map(float, l.split(",")))
        for l in open("s4/m1.txt")
        if l.strip() and l[0] != "#"
    ]
)
F = np.unique(d[:, 0])
y = []
for f in F:
    s = d[d[:, 0] == f]
    c = np.cumsum(s[:, 2])
    y.append(np.interp(c[-1] / 2, c, s[:, 1]))
y = np.array(y) - 20 * np.log10(2 * np.pi * F)
print("A  mine   ", at(I.BIN, m).round(1))
print("A  archive", at(1 / F[::-1], y[::-1]).round(1))
# B: ObsPy PPSD on YS.PL36, 20 days, response given as gain + poles; special_handling hydrophone (no differentiation)
st, inv = get("YS", "PL36", "LDH", "2006-09-01", "2006-09-21", "B")
m = mine(st, inv)
p = PPSD(
    st[0].stats,
    inv,
    special_handling="hydrophone",
    ppsd_length=3600,
    db_bins=(-100, 100, 1),
    period_limits=(3, 200),
)
p.add(st)
t, v = p.get_percentile(50)
print("B  mine   ", at(I.BIN, m).round(1))
print(
    "B  ObsPy  ",
    at(np.array(t), np.array(v)).round(1),
    len(p.times_processed),
    "windows",
)
# C: my curve smoothed over a full octave, as ObsPy does, should then agree on the slopes too
M = 10 ** (m / 10)
S = np.array(
    [10 * np.log10(np.nanmean(M[max(0, j - 4) : j + 5])) for j in range(len(M))]
)
print("C  mine, octave-smoothed", at(I.BIN, S).round(1))
