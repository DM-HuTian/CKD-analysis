# Data organization

## Two folders, two rules

| Folder | Holds | Version control | Who may read it |
|---|---|---|---|
| `hiac-analysis/` | Code, configuration, documentation | Git | Anyone the PI shares the repository with |
| `hiac-data/` | All data: raw, processed, results, reference, metadata | Never in Git | Authorized persons only (data-access agreement) |

The code locates the data through `data_root` in `config/local.yaml`, so `hiac-data/` can
live anywhere (local disk, encrypted external drive, institutional protected share)
without changing any script.

## hiac-data layout

```
HIAC_project/
├── hiac-analysis/            # this repository
├── container/                # hiac.sif, SHA256SUMS, build-info.txt (image shared through Google Drive)
└── hiac-data/
    ├── README.md
    ├── metadata/             # restricted
    │   ├── samples.tsv                    # donor label, group, scRNA/scATAC library identifiers
    │   ├── donor_clinical.tsv             # group and mGFR per donor label (read by the workflow)
    │   ├── scrna_v9_cells.tsv.gz, scatac_v9_cells.tsv.gz   # frozen v9 cell sets and labels
    │   ├── sensitive_ids.txt              # identifiers the Git safety check must refuse
    │   └── clinical_with_identifiers/     # derived clinical check files and notes that contain identifiers
    ├── raw/                  # data exactly as received; read-only; one MANIFEST.sha256 per modality
    │   ├── clinical/
    │   │   ├── filtered_patients.csv          # MV-FIT export (12 participants, all modules)
    │   │   ├── clinical_date.xlsx             # short participant table (identifiers, group, mGFR)
    │   │   ├── data_dictionary/               # MV-FIT data dictionaries (CC BY-NC-ND 4.0)
    │   │   └── MANIFEST.sha256
    │   ├── scrna/
    │   │   ├── <library>/                     # filtered count matrix per library, as delivered
    │   │   ├── _platform_reports/             # CeleScope run reports (Singleron libraries)
    │   │   ├── _source_manifests/             # checksums written on the server before transfer
    │   │   └── MANIFEST.sha256
    │   └── scatac/
    │       ├── <library>/                     # Cell Ranger ATAC output per library
    │       └── MANIFEST.sha256
    ├── reference/            # genome annotation, motif databases, SingleR references, regulatory networks,
    │                         # gene sets, v9 outputs for comparison; VERSIONS.tsv records source and date
    ├── processed/
    │   ├── clinical/         # per-donor analysis tables (donor labels only): controlled-access table and
    │   │                     # dictionary, baseline workbook, frailty items, function and GFR per donor
    │   ├── scrna/            # QC-filtered and annotated objects, pseudobulk matrices (workflow)
    │   ├── scatac/           # Signac objects, peak matrices, label transfer (workflow)
    │   └── integration/
    ├── results/
    │   ├── scrna/  scatac/  integration/  # step outputs: model results, test results, sessionInfo (workflow)
    │   ├── panels/                        # every panel as PDF and .rds
    │   ├── figures/main/  figures/supplementary/
    │   ├── tables/supplementary/
    │   ├── source_data/                   # per-panel source data for the journal
    │   ├── clinical/                      # Table 1, Supp. Table 15, Table 2, Supp. Figs 12–14, Supp. Table 16,
    │   │                                  # exploratory clinical analyses; one dated folder each (README maps scripts)
    │   ├── verification/                  # complete run in the container (17 Dec 2026) and its comparison
    │   ├── logs/                          # run logs
    │   └── provenance/
    ├── archive/              # not read by the code: transfer archives, backups, superseded clinical
    │                         # versions, October 2026 work; moves_2026-12-18.tsv lists old and new paths
    └── tmp/                  # scratch
```

The workflow writes `processed/{scrna,scatac,integration}` and `results/` (except `clinical/` and `verification/`)
and can regenerate them. The clinical tables and results were made by the scripts in `legacy/clinical/` (inputs:
`raw/clinical/`; identifiers are replaced by donor labels before anything is written outside `metadata/`).

## Raw data currently in place (checked 18 December 2026)

| Modality | Content | Files | Status |
|---|---|---|---|
| Clinical | MV-FIT export, short participant table, two data dictionaries | 4 | Complete; read-only; manifest written |
| scATAC-seq | Cell Ranger ATAC output for 4 libraries (fragments + index, filtered peak matrix, per-barcode metrics, peaks, peak annotation, web summary) | 28 | Complete; copied from the original folder and verified against it by SHA-256; read-only |
| scRNA-seq, Singleron | Filtered count matrices of 8 libraries (barcodes, features, matrix) | 24 | Complete; transferred from the cluster and verified against checksums written there; read-only |
| scRNA-seq, 10x Flex | Cell Ranger `multi` output of 4 libraries: filtered and raw matrices (h5 and mtx), metrics summary, web summary, run configuration | 32 | Complete; as above |
| scRNA-seq, reports | CeleScope run reports of 2 Singleron libraries | 4 | Complete |

Library-to-donor mapping is in `metadata/samples.tsv`. Three of the four scATAC-seq
libraries belong to scRNA-seq donors (HIGH5, HIGH6, LOW6); the fourth belongs to a 13th
participant of the low-mGFR group who is not among the 12 scRNA-seq donors (labelled LOW7
in the sample sheet). This must be confirmed against the sample column of the scATAC-seq
object before the scATAC-seq analysis is finalized.

## scRNA-seq: two platforms

The 12 scRNA-seq libraries were produced on two platforms, and the split coincides exactly
with the "deep" and "shallow" sequencing-depth batch used in manuscript v9:

| Libraries | Donors | Platform | Processing | Genes in matrix |
|---|---|---|---|---|
| 8 ("shallow") | HIGH1–HIGH3, LOW1–LOW5 | Singleron GEXSCOPE (whole-transcriptome 3') | CeleScope 2.0.7, cell calling EmptyDrops_CR, reference Ensembl 99 | 37,493 |
| 4 ("deep") | HIGH4–HIGH6, LOW6 | 10x Genomics Chromium Flex (probe-based) | Cell Ranger 9.0.1 `multi`, GRCh38-2024-A, Human Transcriptome Probe Set v1.1.0 | 18,129 |

Evidence: Singleron barcodes are three 9-nt segments joined by underscores and carry no
Cell Ranger version stamp; two CeleScope reports name the pipeline, version and reference
(the other six Singleron libraries are identified by the same barcode structure and gene
set). The Flex libraries carry `Flex Gene Expression` and `cellranger-9.0.1` in their h5
metadata and web summaries. 18,092 of the 18,129 Flex genes are present in the Singleron
reference, so joint analyses are restricted to these shared genes.

Consequences for the manuscript: the Methods sentence that all libraries were prepared on
the 10x Chromium platform and counted with Cell Ranger must be corrected, and the
"sequencing-depth batch" is a platform batch (chemistry, gene panel and depth together).
The batch covariate and the analyses within the eight shallow libraries already address it;
they are within-platform analyses.

Inputs of manuscript v9, checked cell by cell against the v9 object (gene count, UMI count
and mitochondrial fraction identical for every cell): for Singleron, the CeleScope filtered
matrices; for 10x Flex, the library-level Cell Ranger `raw_feature_bc_matrix`, with cells
called by `CreateSeuratObject(min.features = 200)` (the per-sample filtered matrices differ
and are not used). The library for each donor and the exact input path are recorded in
`metadata/samples.tsv` (columns `scrna_platform`, `scrna_pipeline`, `scrna_filtered_input`).
The Sample-ID column of the clinical table links LOW2 and LOW3 to each other's library
relative to the v9 object. `samples.tsv` follows the v9 object (decided 2026-12-16): the
blood counts of the two participants (monocytes / (lymphocytes + monocytes); lymphocyte
count) agree with the scRNA monocyte share and naive CD8 share of the libraries only under
the v9 assignment. Processed files written before this change keep the earlier library
names (results are unaffected, because all analyses use the v9 donor labels); a run from
step 2 renames them.

## Rules

1. **Raw is immutable.** Files in `raw/` are never edited, renamed or re-saved. Corrections
   (for example the data-entry issues listed for the study centre) are applied by code in
   the clinical cleaning step and documented there.
2. **Every raw file has a checksum.** `tools/make_manifest.sh` writes `MANIFEST.sha256`;
   `tools/verify_raw.sh` checks all manifests.
3. **Processed and results are disposable.** They are written only by the workflow and can
   be regenerated from `raw/`, `reference/` and the code.
4. **Donor labels only beyond `metadata/`.** Processed tables, results, figures and code use
   HIGH1–HIGH6 and LOW1–LOW6 (and LOW7 for the scATAC-only participant); identifiers and
   birth dates never leave `raw/` and `metadata/`.
5. **Reference data are versioned.** Anything downloaded from outside (genome annotation,
   JASPAR, MSigDB, CollecTRI, SingleR references, published clock coefficients) is stored in
   `reference/` with source, version and download date in `reference/VERSIONS.tsv`, so the
   workflow never depends on a live download.
