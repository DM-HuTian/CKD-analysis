# legacy/ — scripts as they existed before this repository

Read-only snapshot, copied unchanged on 10 December 2026, so that every current result can
be traced to the code that produced it. Only code and notes were copied (`.R`, `.Rmd`, `.py`,
`.sh`, `.js`, `.md`); no data, objects, figures or archives.

| Folder | Copied from | Files | Content |
|---|---|---|---|
| `singcell_pipeline/` | `singcell/pipeline/` (analyst workstation) | 105 | Donor-level scRNA/scATAC analyses (01–16), figure scripts F1–F13 with several versions of Figure 3, validation scripts V1–V2. Run on the R server; paths point to `~/brain`. |
| `singcell_HIAC_pipeline/` | `singcell/HIAC_pipeline/` | 43 | Immune-ageing clock application, metadata and SingleR annotation helpers, downstream analyses (pathways, TF activity, senescence, CellChat), figure assembly, server instructions. |
| `singcell_HIAC_v2/` | `singcell/HIAC_v2/` | 24 | Second version of the overview, composition, scATAC (chromVAR, motifs, DAR, footprints, links) and RNA (TF activity, pseudobulk DEG) analyses. |
| `CKD-SINGLECELL/` | `Desktop/CKD-SINGLECELL/` | 3 | Charlson comorbidity index and hUSI senescence scoring. |
| `clinical/` | Clinical analysis workspace (cloud), November–December 2026 | 85 | Extraction and checking of the MV-FIT export, data-dictionary checks, baseline and outcome tables, immune × clinical models, supplementary clinical figures, verification scripts. Paths point to the workspace where they were run. `ms/scripts/29_table1_smd_cells_2026-12-17.py` (the code cells that computed Table 1 and Supplementary Table 15 of 17 Dec 2026, in order) and `30_make_table_docx.js` (their Word layout) were added on 18 Dec 2026. |

Not copied because they contain participant or library identifiers (their logic will be
rewritten to read identifiers from `hiac-data/metadata/samples.tsv` at run time):
`clinical/ms/scripts/11_notes.py`, `clinical/scripts/snippet_v4.R`,
`clinical/scripts/snippet_desktop.R`.

Not on the workstation and therefore not yet here: the final versions of some figure
scripts kept on the R server (`~/brain`), and the scripts that built the annotated scRNA-seq
object and the scATAC-seq object. They will be added when the server copy is retrieved.

Status of these scripts: they contain hard-coded paths, exploratory analyses and superseded
versions. Which script produces which manuscript item is being recorded in
`docs/manuscript_items.md`; each item will then get a curated script in `scripts/`, and
`legacy/` will be kept unchanged as the historical record.
