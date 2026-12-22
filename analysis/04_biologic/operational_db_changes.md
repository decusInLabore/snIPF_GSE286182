# BioLOGIC operational database changes for project `GSE286182`

Date: 2026-11-23T16:06:17. Database `operational` on `clvd1-db-u-p-31.thecrick.org:6008`
(notebook `04_biologic/04_biologic_operational_db.ipynb`; label for all outputs: geosketch, 50,000 nuclei, pilot pending analyst confirmation).
All rows are NEW (nothing existed under `GSE286182`; preconditions asserted, one transaction, read back).
Backup record (before the write): `workdir/biologic/backup_20261123/operational_before_new_project.json` (IPF experiment 349 row and its
permissions, highest ids per table before the insert).

## New rows (database `operational`)

| table | id | content |
|---|---|---|
| `experiments` | 412 | code `GSE286182`, name "IPF snRNA-seq of microCT-graded lung cores (GSE286182)", project_id 94, lab `Literature`, lead scientist Brintha Selvarajah |
| `settings` | 406 | `experiment_code` = `GSE286182`, `experiment_settings` = `workdir/biologic/geosketch/GSE286182_settings.json` |
| `reports` | 521 | report description for experiment 412 |
| `permissions` | 7574 | user_id 338 (Brintha Selvarajah), type WRITE, authable_type `experiments`, authable_id 412; mirrors IPF experiment 349 (analyst request); no other permission row |

## Undo

1. Operational rows (one transaction; run as the admin account, check the ids first):
   ```sql
   START TRANSACTION;
   DELETE FROM permissions WHERE id = 7574 AND authable_type = 'experiments' AND authable_id = 412 AND user_id = 338;
   DELETE FROM report_revisions WHERE report_id = 521;
   DELETE FROM reports WHERE id = 521 AND experiment_id = 412;
   DELETE FROM settings WHERE id = 406 AND experiment_code = 'GSE286182';
   DELETE FROM experiments WHERE id = 412 AND experiment_code = 'GSE286182';
   COMMIT;
   ```
   (`report_revisions` has no rows unless the report was edited on the website.)
2. Website tables in `sc_data` (written by notebook 02): `DROP TABLE sc_data.GSE286182_sc_rna_seq_table; DROP TABLE sc_data.GSE286182_cat_reference_db_table;`
   The cell table `sc_data.GSE286182_PCA` was re-written (it pre-existed from the viewer builder, notebook 01): restore the original with
   `DROP TABLE sc_data.GSE286182_PCA; RENAME TABLE sc_data.GSE286182_PCA_bak20261123 TO sc_data.GSE286182_PCA;`
   (the shiny app user keeps its table-level SELECT grants across DROP / RENAME of the name).
3. Files: remove `bioLOGIC_external/data/GSE286182/` (web folder, new), `data/biologic_active_object/GSE286182.bioLOGIC.Robj` (new).

## Tables in `sc_data` (verified by read-back, 2026-11-23; geosketch, 50,000 nuclei)

| table | rows | columns | origin |
|---|---|---|---|
| `GSE286182_PCA` | 50,000 | 181 | cell table; **pre-existed** (viewer builder, notebook 01), re-written as a superset of the backup (all 180 old columns + `sample_group_colors`) |
| `GSE286182_PCA_bak20261123` | 50,000 | 180 | **backup** of the viewer-built cell table made by notebook 02 before the re-write (row count checked) |
| `GSE286182_sc_rna_seq_table` | 36,506 | 274 | gene table: 27 `contrast_<i>_logFC/padj/lg10p_*` blocks + 27 `add_MA_cts_MA_Avg_*` (read-back: 27 numbered logFC, 27 padj, 27 lg10p, 27 MA columns; a wildcard match on `contrast_*_logFC_*` gives 28 because it also catches the template column `contrast_X_logFC_Expressed_in_N_Percent_Cells`) |
| `GSE286182_cat_reference_db_table` | 14,406 | 9 | CategoryView |
| `GSE286182_geneID_tb`, `GSE286182_gene_expr_tb` | 37,239 / ~36.8 M | - | viewer builder (notebook 01), not touched by the website notebooks |

Deviation from the 578 template: `sample_group` in the cell table is NOT overwritten with the cell type, because the shiny app (`GSE286182_PCA`, menus/colours Control/IPF) reads it. The app user's table-level SELECT grants on the PCA table were verified unchanged after the re-write.
Settings JSON default 2D scatterplot: x `contrast_2_logFC_DGE_ATII_IPF_vs_ATII_Control`, y `contrast_2_lg10p_DGE_ATII_IPF_vs_ATII_Control`; `public_access` false, lab `Literature`, data_db `sc_data`.
Files: `data/biologic_active_object/GSE286182.bioLOGIC.Robj` (new); web folder `bioLOGIC_external/data/GSE286182/html` (new, 2775): tabs Main_Analysis, Fibrosis_Progression, DGE_Analysis, FeatureView; 30 top-level html/htm, 0 html in sub-folders, 0 broken links, no slides.

## Live check (curl, from the sandbox, not logged in)

All `biologic.crick.ac.uk` URLs answer 301 -> `/login` (authentication required; the pages cannot be fetched without a session): `/GSE286182/report`, `/mdata/GSE286182/html/{Main_Analysis,Fibrosis_Progression,DGE_Analysis,FeatureView}.html`, the ATII volcano and MA scatterplot links. The FeatureView shiny app `https://bioinformatics.crick.ac.uk/shiny/users/boeings/GSE286182_app/` answers 200.

## Note
The plaintext password of the app's own DB user (`GSE286182YD_aUs`, file `GSE286182_app/data/connect/db.txt`) was printed once into the session transcript by an unfiltered `grep` of the app folder. It should be rotated (the app's `db.txt` must be updated with the new password).


## 2026-11-26T10:33:01 - website tab `HAS1_PLIN2_Fibroblasts` (book `06_has1_plin2_fibroblasts`, geosketch pilot)

Notebook `04_biologic/05_biologic_deploy_HAS1_PLIN2.ipynb` (analyst approval 2026-11-25: new website tab with a top-level html file).

| item | value |
|---|---|
| web folder | `/nemo/stp/babs/www/boeings/bioLOGIC_external/data/GSE286182/html`: main page published as `HAS1_PLIN2_Fibroblasts.html` (source `Main_HAS1_PLIN2.html`), 10 pages, 113 linked files in `html/06_has1_plin2_fibroblasts/`; 0 html in sub-folders, 0 broken links; folders 2775 |
| web backup | `/nemo/stp/babs/www/boeings/bioLOGIC_external/data/GSE286182/html_bak_20261126_1032` (copy of `html/` before this deploy) |
| `settings` | id 406 (experiment 412, code `GSE286182`): key `website_tabs` added; `updated_at` 2026-11-26 10:33:00; all other keys byte-identical (string-level insertion, read back) |
| settings backup | `workdir/analysis/biologic/backup_20261126_1032/settings_406_before_HAS1_PLIN2_tab.json` (full row before the write) |
| not changed | experiments 412, reports 521, permissions 7574, all other tables |

Undo:
1. Settings (restore the backed-up JSON; run in R / MySQL as the admin account):
   ```sql
   UPDATE settings SET experiment_settings = '<experiment_settings from settings_406_before_HAS1_PLIN2_tab.json>' WHERE id = 406 AND experiment_code = 'GSE286182';
   ```
   (equivalently: remove the trailing `,"website_tabs":{...}` from `experiment_settings`).
2. Web: delete `html/HAS1_PLIN2_Fibroblasts.html`, the pages listed in `html/06_has1_plin2_fibroblasts/deploy_manifest.csv` and the folder `html/06_has1_plin2_fibroblasts/`, or restore `html_bak_20261126_1032`.

## 2026-11-26 17:44 GMT: public access for GSE286182 (analyst request, this experiment only)

- Table/row: `operational.settings` id **406** (experiment_code `GSE286182`, experiment 412). In the `experiment_settings` JSON, `"public_access":false` was changed to `"public_access":true`, and `updated_at` was set to NOW().
- Mechanism: the same key that the 45 already-public experiments use. The `operational` schema has no public-access column.
- Safeguards:
  - Precondition: exactly one occurrence of `"public_access":false` and none of `true`.
  - Single transaction; rows affected = 1.
  - Read-back: the JSON is identical to the backup except for this key.
  - Public experiments after the change: 46 (was 45).
- No other rows or tables were changed. Experiments 412, reports 521 and permissions 7574 are untouched.
- Backup: `workdir/analysis/biologic/backup_20261126_1744_public_access/settings_406_before_public_access.json`.
- Undo SQL:
  `UPDATE settings SET experiment_settings = REPLACE(experiment_settings, '"public_access":true', '"public_access":false'), updated_at = NOW() WHERE id = 406 AND experiment_code = 'GSE286182';`
- Follow-up: the settings JSON template that `04_biologic_operational_db` writes from (`workdir/analysis/biologic/<mode>/GSE286182_settings.json` and the design's `biologic.experiment`) still holds `public_access: false`. Set it to true there before any refresh run (step 4 of the full-data refresh), or that run will make the experiment private again.

## 2026-11-26 20:45 GMT - report text: `Bahler_Gene_Scan` item in "Where to start" (book `07_bahler_gene_scan`, analyst request)

| item | value |
|---|---|
| `reports` | id **521** (experiment 412, `GSE286182`): one list item for the tab `Bahler_Gene_Scan` inserted in "Where to start" (after `DGE_Analysis`); content 3,629 -> 4,264 characters; `updated_at` 2026-11-26 20:45:45 |
| `report_revisions` | id **1730** (report_id 521): the previous content, verbatim |
| safeguards | preconditions (DB content identical to the inspected copy; no Bähler item present; new = old + exactly the inserted item), one transaction, read-back of both rows |
| backup | `workdir/07_bahler_gene_scan/biologic_report/backup_20261126_2045/reports_521_before_bahler_item.json` (full row); scripts `01_inspect_report.R`, `02_update_report.R` and the old / new / inserted html in `workdir/07_bahler_gene_scan/biologic_report/` |
| not changed | experiments 412, settings 406 (tabs come from the top-level html files; `website_tabs` not touched), permissions 7574, all other tables |

Undo (MySQL, admin account):
```sql
UPDATE reports r JOIN report_revisions v ON v.id = 1730 AND v.report_id = r.id
   SET r.content = v.content, r.updated_at = NOW() WHERE r.id = 521 AND r.experiment_id = 412;
DELETE FROM report_revisions WHERE id = 1730 AND report_id = 521;
```


## 2026-12-21T18:53:56 - website tab `Discovery_Report` (book `08_discovery`, geosketch pilot)

Notebook `04_biologic/06_biologic_deploy_discovery.ipynb` (analyst approval 2026-12-21: publish the discovery report).

| item | value |
|---|---|
| web folder | `/nemo/stp/babs/www/boeings/bioLOGIC_external/data/GSE286182/html`: main page `Discovery_Report.html` (source `Discovery_Report.html`), 12 pages, 48 linked files in `html/08_discovery/`; 0 html in sub-folders, 0 broken links; folders 2775 |
| web backup | `/nemo/stp/babs/www/boeings/bioLOGIC_external/data/GSE286182/html_bak_20261221_1851` (copy of `html/` before this deploy) |
| `settings` | id 406 (experiment 412, code `GSE286182`): entry `Discovery_Report` merged into `website_tabs`; `updated_at` 2026-12-21 18:53:55; all other keys and the existing tab entry byte-identical (string-level insertion, read back) |
| settings backup | `workdir/analysis/biologic/backup_20261221_1853/settings_406_before_Discovery_Report_tab.json` (full row before the write) |
| not changed | the other website tabs (`DGE_Analysis` keeps the raw-count book 03), experiments 412, reports 521, permissions 7574, all other tables |

Undo:
1. Settings (restore the backed-up JSON; run in R / MySQL as the admin account):
   ```sql
   UPDATE settings SET experiment_settings = '<experiment_settings from settings_406_before_Discovery_Report_tab.json>' WHERE id = 406 AND experiment_code = 'GSE286182';
   ```
   (equivalently: remove the `"Discovery_Report":{...},` entry from the `website_tabs` object).
2. Web: delete `html/Discovery_Report.html`, the pages listed in `html/08_discovery/deploy_manifest.csv` and the folder `html/08_discovery/`, or restore `html_bak_20261221_1851`.


## 2026-12-22T10:33:36 - website tab `Bahler_Hypothesis_Scan` (book `10_bahler_hypothesis_scan`, geosketch pilot)

Notebook `04_biologic/07_biologic_deploy_bahler_hypothesis.ipynb` (analyst approval 2026-12-22: publish the Bähler hypothesis scan).

| item | value |
|---|---|
| web folder | `/nemo/stp/babs/www/boeings/bioLOGIC_external/data/GSE286182/html`: main page `Bahler_Hypothesis_Scan.html` (source `Bahler_Hypothesis_Scan.html`), 15 pages, 229 linked files in `html/10_bahler_hypothesis_scan/`; 0 html in sub-folders, 0 broken links; folders 2775 |
| web backup | `/nemo/stp/babs/www/boeings/bioLOGIC_external/data/GSE286182/html_bak_20261222_1032` (copy of `html/` before this deploy) |
| `settings` | id 406 (experiment 412, code `GSE286182`): entry `Bahler_Hypothesis_Scan` merged into `website_tabs`; `updated_at` 2026-12-22 10:33:35; all other keys and the existing tab entry byte-identical (string-level insertion, read back) |
| settings backup | `workdir/analysis/biologic/backup_20261222_1032/settings_406_before_Bahler_Hypothesis_Scan_tab.json` (full row before the write) |
| not changed | the other website tabs (`DGE_Analysis` keeps the raw-count book 03, `Bahler_Gene_Scan` keeps book 07), experiments 412, reports 521, permissions 7574, all other tables |

Undo:
1. Settings (restore the backed-up JSON; run in R / MySQL as the admin account):
   ```sql
   UPDATE settings SET experiment_settings = '<experiment_settings from settings_406_before_Bahler_Hypothesis_Scan_tab.json>' WHERE id = 406 AND experiment_code = 'GSE286182';
   ```
   (equivalently: remove the `"Bahler_Hypothesis_Scan":{...},` entry from the `website_tabs` object).
2. Web: delete `html/Bahler_Hypothesis_Scan.html`, the pages listed in `html/10_bahler_hypothesis_scan/deploy_manifest.csv` and the folder `html/10_bahler_hypothesis_scan/`, or restore `html_bak_20261222_1032`.
