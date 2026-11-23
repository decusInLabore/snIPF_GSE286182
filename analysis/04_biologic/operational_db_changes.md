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
