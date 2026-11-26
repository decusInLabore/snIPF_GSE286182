# Decision log - HAS1 / PLIN2 fibroblast deep research (project 632, GSE286182, geosketch pilot)

| date | decision | by | evidence / basis |
|---|---|---|---|
| 2026-11-24 | Reference = GSE135893 (Habermann 2020); fibroblast states Fibroblasts, Myofibroblasts, HAS1 High, PLIN2+; smooth muscle / mesothelial excluded | agent, plan confirmed by analyst | published state definitions |
| 2026-11-24 | HAS1-high DE without donor replication: edgeR QL single pseudobulk vs 21 donor pseudobulks + within-donor Wilcoxon (TILD001) | agent | HAS1 High = 179 cells, 1 donor |
| 2026-11-24 | Nucleus-aware signatures: detection >= 5 %, retained >= 0.6, ambient ratio <= 1.5, 15-30 genes; HAS1hi_sn +15/-15, PLIN2fib_sn +25/-30 | agent | HAS1 0.05 %, PLIN2 3.4 % (ambient ratio 3.6) in fibroblast nuclei |
| 2026-11-24 | Subclustering resolution r = 1.0 (13 subclusters) | rule | finest <= 1.0 with >= 30 nuclei and >= 3 subjects x >= 5 nuclei per cluster |
| 2026-11-25 | Consensus evidence: 0 HAS1-high, 0 PLIN2+ nuclei (0 with >= 2 lines); positive control 43 % q < 0.05; LODO HAS1 High recall 0 | analysis | chapter 04 |
| 2026-11-25 | Option B as labels: top-decile reference-programme states HAS1prog_high_Fibroblast (#D2B4E1) / PLIN2prog_high_Fibroblast (#0069E1) in `cta_celltypes_including_HAS1_and_PLIN2_Fibs`; overlap (42 nuclei) by higher percentile rank -> 630 / 618 nuclei | analyst | phase-2 decision brief; options A (discrete) not supported, C (not resolvable) for the published cell types |
| 2026-11-25 | Colours by CIEDE2000 family shades: dE00 >= 15 to the palette (min 16.70), >= 25 between new colours (35.65) | rule | chapter 05 |
| 2026-11-25 | edgeR QL replaces glmGamPoi for the programme-state pseudobulk DE | agent | glmGamPoi not installed in the house R library at run time |
| 2026-11-25 | Full-object run deferred; report text says "geosketch pilot" | analyst | |
| 2026-11-25 | Book 06 executed on Slurm (job 65135112, notebooks 00b-07, SNIPF632_USE_GEOSKETCH=1); notebook 05 re-run idempotent (630 / 618, same colours; new md5 d46f7dc35b09be75ac58ac15a37a25e4 + manifest row); notebook 04 read the scANVI cache | agent | executed notebooks |
| 2026-11-26 | Chapters 08 (LIANA) and 09 (multi-hop chains) first left out (ccc_summary.md not ready within the 8-hour window), then added after the CCC track finished (ccc_summary.md 15:04); executed on Slurm from the cached LIANA by-sample scores and tensor | agent / delegator | task gating rule |
| 2026-11-26 | Website tab `HAS1_PLIN2_Fibroblasts` (main page published as `HAS1_PLIN2_Fibroblasts.html`) + key `website_tabs` in settings 406 | analyst approval 2026-11-25 | BioLOGIC builds tabs from top-level .html files |
| 2026-11-26 | Literature table: excerpts of 19 claims from 9 sources not verified against full text (only bibliographic record retrieved) - flagged in column excerpt_verified_fulltext (chapter 00b) | agent | reviewer note |
