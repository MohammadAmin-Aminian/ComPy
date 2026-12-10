# Depth-dependent noise limits and DART data

First run on the real gauges. Mohammad-Amin Aminian, 10 December 2026. (PDF: `depth_limits_DART_2026-12-10.pdf`, same text.)

**Aim.** Wayne Crawford asked for two things. (1) Limits of seafloor pressure noise that depend on water depth: take the
infragravity (IG) waves and the swell seen by each gauge up to the sea surface, describe them there, and bring them back
down to any depth, next to the two static limits (shallow < 500 m, deep > 1000 m). (2) Add the DART bottom-pressure data of NOAA.

## Method

- 418 gauges of the pressure atlas (rule V): the median spectrum of each gauge, inside its validated frequency band only.
- Up to the surface with linear wave theory (the level rises by 20 log10 cosh kh), only where the gauge is 10 dB above the
  quietest level of its sensor type and cosh kh ≤ 100. IG band 30–300 s for every gauge; swell band 8–30 s only where a
  swell peak is seen.
- Five gauges left out of the statistics because their level is 20–40 dB away from all neighbours (2D.OBS01/02/05,
  8J.UP16, XE.CC02 = the dead gauge).
- Statistics (5, 50, 95 %) across gauges, separately for shallow (< 500 m) and deep (> 1000 m) gauges, because the shelf
  is much louder. Back down to 50–4000 m and combined with the noise floor by "max"; the end of the IG band at 300 s is
  smoothed over a quarter decade.
- The static limits were rebuilt with the method of the atlas for < 500 m and > 1000 m (and the 350 m split of the deck is shown too).
- DART: five recovered 15-s records converted to miniSEED + StationXML and compared with the nearest high-rate APG (XO.LA23, 125 Hz).

## Results

![Figure 1](../figures/real/fig1_round_trip_real.png)
**Figure 1.** Six real gauges: the bins used as waves (red circles) come back exactly onto the measured spectrum, and none
lies outside the validated band of the sensor (no instrument roll-off is taken as waves).

![Figure 2](../figures/real/fig2_surface_statistics.png)
**Figure 2.** Sea-surface elevation seen from the seafloor: at 100–200 s the shelf gauges are 9–12 dB above the deep gauges;
median significant heights are 2.2 cm (IG, shelf), 1.6 cm (IG, deep) and 1.1 m (swell, shelf).

![Figure 3](../figures/real/fig3_depth_limits.png)
**Figure 3.** Depth-dependent low and high limits at 50–4000 m (coloured) against the static limits (thick: < 500 m and
> 1000 m; dotted: the deck's 350 m split); the dashed line is the old hard edge at 300 s.

![Figure 4](../figures/real/fig4_dart_vs_apg.png)
**Figure 4.** DART 46414 against the APG XO.LA23 in a quiet and a stormy month, and the five DART records: DART agrees with
the APG within 2 dB from 80 s (shaded); below about 60 s it shows aliased microseism energy and the recorder step.

![Figure 5](../figures/real/fig5_map_gauges_dart.png)
**Figure 5.** The 418 atlas gauges and the 54 DART sites with recovered 15-s data (orange: the five converted today).

## Key numbers

- 254 gauges give a sea-surface IG estimate (APG 62, DPG 138, hydrophone 54); swell only at the 50 shelf gauges with a swell peak (all Pacific).
- Median sea-surface heights agree with the known climate: IG 1.6 cm (deep) to 2.2 cm (shelf), swell 1.1 m (5–95 %: 0.3–1.9 m).
- At 100 s and 4000 m the new limits are 29 dB (low) and 41 dB (high) re 1 Pa²/Hz; the static deep limits are 23 and 48 dB.
  The new limits are narrower because they are percentiles across gauges, while the static ones are percentiles of all 3-h windows.
- DART is usable from about 80 s: there the aliasing is below 0.6 dB and DART equals the APG within −1.9 to +1.0 dB. At 30–50 s
  a 15-s average lets through 4–21 dB of aliased microseism energy. The recorder step is 2–10 Pa (newer = finer).
- 375 recovered DART deployments (Pacific 311, Atlantic 64; at most 602 record-years) are ready to download: about 12 GB, 2–4 h.

## Limits and open questions

- **"max" or "sum"** to combine waves and floor (they differ by at most 3 dB)? And should the limits use percentiles of all
  windows, like the static limits, instead of percentiles across gauges?
- **Band-edge taper**: a quarter decade at 300 s is a presentation choice, not physics; the short edges (8 s on the shelf,
  about 30 s for deep targets) are still hard steps.
- **Swell statistics come only from gauges where swell is detected**: 50 shelf gauges at Cascadia and off Alaska; nothing in
  the Atlantic or the south. The Atlantic IG statistics rest on hydrophones only (25, network 8J).
- **DART 15-s averaging and aliasing**: averaging is confirmed (point samples would be 10–15 dB higher), but the real DART is
  still 5–11 dB above the model at 30–50 s; we propose to use DART only beyond 80 s.
- **Indian Ocean DART data are unusable**: only real-time 15-min reports exist online (14 sites); the recovered records would
  have to be asked from INCOIS, BOM and the Thai service.

Code: ComPy branch `feature/depth-limits-and-dart` (draft PR #41), `compy-pressure-depth-limits` and `compy-pressure-dart`.
Run folder and scripts: `~/Desktop/ComPy/runs/depth_limits_DART_2026-12-10`. Details and every number: TOMORROW.md §7.
