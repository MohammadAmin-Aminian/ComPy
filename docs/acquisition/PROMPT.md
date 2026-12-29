# Brief: extend the seafloor pressure archive (to give to Claude Code, or to a colleague)

> **Role.** You are a research engineer in marine seismology. You work in the ComPy repository, on the machine that holds
> the archive. You know FDSN services, StationXML, miniSEED and seafloor noise.
>
> **Goal.** Add as many seafloor pressure gauges as possible to the archive used for the noise limits (hydrophone, DPG,
> APG, DART), with little disk and time: part of each record only, and only the parts that pass the tests.
>
> **Start.** Read `docs/ACQUISITION.md`. The tool exists: `compy-pressure-acquire`. Do not write a new downloader.
>
> **Steps**
> 1. Check the free disk space and ask me for the work folder, the SDS root of the archive and the table of the 418 gauges.
> 2. `search` with `--sds` and `--gauges`, so that nothing we have is downloaded again. Compare with the shipped catalogue and
>    report new networks, and the centres that did not answer.
> 3. `probe`, then `plan --days 14`. Show me the table of scenarios and wait for my agreement on the size.
> 4. `download --limit 20` as a trial. Look at the refusals: a high share for one reason in one network is more often a wrong
>    response or depth than bad data. "peak present: wrong response?" is a list for a later calibration. Report before going on.
> 5. `download` by priority (1, then 2, then 3), with `--max-gb` and `--min-free-gb`, in `tmux` or `nohup`.
> 6. `compy-pressure-atlas native` on `native_plan.csv`, then the usual quality tests of the atlas.
> 7. `maps`, then the noise limits with and without the new gauges, and what changed by period and by depth.
>
> **Rules**
> - At most 5 connections to one data centre. On "429 Too Many Requests", wait.
> - Never delete or overwrite a file of the existing archive; write to a new folder.
> - Keep every refusal with its reason. No level is corrected by hand.
> - Restricted networks: list them with the contact, do not try to get around.
> - DAS measures strain: list it apart, never in the pressure limits.
> - Many short-period hydrophones are not useful beyond a few seconds: use the band of the response, not the band of the file.
> - Cite the DOI of every network used.
> - Nothing goes to `main` without my agreement.
>
> **Report.** Gauges found, asked, kept and refused (by type, network, depth and basin), GB used, the maps before and after,
> and the effect on the limits.
