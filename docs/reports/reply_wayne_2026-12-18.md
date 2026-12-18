# Draft reply to Wayne Crawford: "Re: Noise bound curves" (not sent)

Draft of 18 Dec 2026. The figures to attach are listed at the end; they are in
`~/Desktop/ComPy/runs/s_eta_variants_2026-12-18/figures/`.

---

Hi Wayne,

Thanks. I made the plots you asked for, and I tested your "deepest 10 %" idea and a few other ways of choosing which
stations make the sea-surface limits. Everything uses the measured percentile curves, not the fitted formulas. The
short answers:

**1. The swell does not reach the deep limits.** At swell periods (8–20 s) the depth-dependent limits at 1000 m and
deeper are the noise floor alone, whichever stations are used, because the waves lose more than 40 dB on the way
down. The swell peak only appears for depths of about 250 m or less (Fig. 1).

**2. The infragravity waves do.** You are right that the sea-surface IG mixes shelf and open-ocean stations. Shelf
IG is 9–12 dB louder. But the effect on the limits is smaller than it looks:
- The **low** limit hardly changes with the choice of stations: at 150 s and 1000 m it moves by about 1 dB.
- The **high** limit is the one that changes. Keeping only the deeper stations lowers it by up to 16 dB.

**3. The "deepest 10 %" makes the high limit too low.** I compared the depth-dependent limits with the stations
actually found at each depth (stations within a factor √2 of the target depth, 5 % and 95 % of their 3-hour windows,
Fig. 2). The pooled sea surface matches them within 2 dB at 1000–2000 m and 150 s. The deepest 10 % is 9–16 dB too
low at 1000–4000 m (18–27 dB at 100–500 m), and it leaves the limits undefined below 66 s. Fig. 3 shows the full sweep (keep the deepest 10, 20 … 100 %).

**4. Removing the IG altogether does not work.** At 60–150 s the limits at 1000–4000 m then fall 18–42 dB (high) and
32–64 dB (low) below what the stations at those depths measure, because IG is part of the noise down to about 5 km.

**5. The real problem is the statistic.** The sea-surface limits are the 5 % and 95 % *across stations* of each
station's median spectrum. They hold the spread between sites, but not the spread between calm and stormy days. The
static sets are the 5 % and 95 % of *3-hour windows*, which hold both. At 60 s, deep stations vary 7 dB between their
median and their 95 % window, while the deep-station sea-surface curves spread only 4 dB. With all stations pooled,
the louder shelf stations happen to fill that gap. That is why the pooled version fits best, partly by chance.

**6. The comparison with the static sets needs care.** The ">1000 m" set mixes stations from 1000 to 5900 m. At
30–60 s the waves reach 1000 m but not 4000 m, so its 5 % curve comes from the deepest stations' floor. That is why
the depth-dependent limit at 1000 m looks 30 dB above it at 60 s, while it is within 4 dB of stations near 1000 m.
The static sets are a fair check only at floor periods and above ~150 s.

**What I suggest:**
- Use depth-matched sea-surface limits: shelf stations for depths below 750 m, deep stations for the rest. This is
  the most consistent choice now, and the shelf limits improve with it.
- Then fix the statistic: send each station's 3-hour windows up to the sea surface, not only its median, and take
  the percentiles over windows as for the static sets. That should raise the high limits by the missing 3–11 dB. It
  needs a new run on the window files; I can do it next.

Figures:
1. Depth-dependent limits (pooled, as in the tables of 17 Dec) at 50–5000 m against the shallow (<500 m) and deep
   (>1000 m) sets, low and high.
2. Five choices of stations against the stations measured at 100, 500, 1000, 2000 and 4000 m.
3. Keep the deepest X % of stations (X = 10–100 %): misfit to the shallow and deep sets at 15, 30, 60 and 150 s.
4. Your "deepest 10 %" version, in the same layout as Fig. 1.

Best,
Mohammad-Amin

---

Attachments, in this order:
1. `figures/variants/fig_a_pooled.png`
2. `figures/variants_vs_depth_band.png`
3. `figures/summary_keep_deepest_vs_static.png`
4. `figures/variants/fig_c_deepest10.png`

Numbers behind each sentence: `SUMMARY.md` and `tables/` in the same run folder (low at 150 s, 1000 m: −1 to −2 dB
against own depth for every X; high at 150 s, 1000 m: −0.4 dB pooled, −16 dB at X = 10 %; spread check in
`tables/spread_check.csv`).
