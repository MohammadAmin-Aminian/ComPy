# Brief: one simple report on the seafloor pressure work of 2026

> **Role.** You are a marine seismologist who writes for a colleague. You work in the ComPy repository, branch
> `feature/data-acquisition`.
>
> **Goal.** One short PDF that joins what was known before (atlas, noise models, limits by depth, DART) with what was done on
> 28-31 December 2026 (new gauges, sizes, download test, coastal gauges, wave buoys, PPSDs). The reader must find the models, the
> maps, the limits and the numbers without opening another file.
>
> **Contents**
> 1. The main numbers and the main result, on the first page.
> 2. Noise models: all gauges, then by depth.
> 3. Limits: the formula, one figure, one table by depth and period. Full coefficient tables in an appendix.
> 4. Maps: now and after the download; the sources outside the data centres. Depths, sensor types, centres.
> 5. How much to download: 7, 14, 30, 90 days and the whole record, in GB and hours, and why 14 days.
> 6. The PPSDs: trial gauges, new places by depth, buoys sent down to several depths.
> 7. **Limits against the new data**, on one figure by water depth. Say where they agree and where they do not.
> 8. What was wrong and is corrected; what is still unknown; what to do next, with the commands.
>
> **Rules**
> - Every number comes from a file of the repository or from a script kept next to the report. None from memory.
> - Count again before writing. If an earlier number is wrong, correct it at the source, then say so in the report.
> - Say what a percentile is taken over (windows, hours, gauges) each time two of them are compared.
> - Measured, predicted and guessed are three different words.
> - Simple English, short sentences, lists and tables. Units on every number. Same style as `docs/reports/dart_all_2026-12-11.tex`.
> - No download into the archive. Nothing goes to `main`.
>
> **Check.** Read the PDF page by page as images before it is delivered.
