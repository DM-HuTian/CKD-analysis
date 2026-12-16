# Data protection

## What is sensitive

| Item | Contains | Where it lives | May enter Git? |
|---|---|---|---|
| MV-FIT export (`filtered_patients.csv`) | Participant pseudonyms, birth dates, examination dates, full clinical record | `hiac-data/raw/clinical/` | No |
| Short participant table (`clinical_date.xlsx`) | Participant pseudonyms, sample barcodes, birth dates | `hiac-data/raw/clinical/` | No |
| Sample sheet (`samples.tsv`) | Library identifiers linked to donor labels | `hiac-data/metadata/` | No (only `config/samples.template.tsv`, without identifiers) |
| Cell Ranger and Cell Ranger ATAC output | Sequencing data of identifiable donors | `hiac-data/raw/scrna/`, `raw/scatac/` | No |
| Processed objects and donor-level tables | Donor-level clinical and molecular data | `hiac-data/processed/`, `results/` | No |
| Figures, tables, source data | Aggregated or donor-label-level results | `hiac-data/results/` | No (shared through the manuscript and its source-data files) |
| Code, configuration, documentation | No data | `hiac-analysis/` | Yes, after the safety check |

## Safeguards in the repository

1. **`.gitignore`** excludes data, object, image, document and archive file types,
   `config/local.yaml`, and any `data/`, `results/` or `hiac-data/` folder.
2. **Pre-commit check** (`.githooks/pre-commit` → `tools/check_sensitive.py --staged`),
   activated with `sh tools/install_hooks.sh`. It refuses a commit that contains
   - a data, object, image, document or archive file (unless listed in `tools/sensitive_allowlist.txt`),
   - any file larger than 2 MB,
   - any identifier listed in `hiac-data/metadata/sensitive_ids.txt`,
   - any string that looks like a participant number (12 digits), a sample barcode
     (one letter and 9 digits), a library name (Nh and 3 digits) or a birth date (a date
     before 1980).
3. **History check**: `python3 tools/check_sensitive.py --history` scans every version of
   every file ever committed; run it before the repository is shared or pushed.
4. Scripts that contained identifiers were **not imported** into `legacy/` (listed in
   `legacy/README.md`); the curated scripts in `scripts/` read identifiers only from the
   protected sample sheet at run time, and the table scripts check their output against
   `metadata/sensitive_ids.txt` before writing.

## Storage of hiac-data

At present `hiac-data/` is on the analyst's workstation. Before the workflow is shared,
it should be moved to storage approved for identifiable research data (for example an
institutional protected network share, or at least an encrypted volume), with access
limited to authorized persons. Because all paths come from `config/local.yaml`, moving it
requires changing one line.

## If something sensitive was committed

Do not push. Remove it from the history (for example with `git filter-repo`), re-run
`python3 tools/check_sensitive.py --history`, and inform the PI. If the repository had
already been pushed, treat the remote copy as exposed.
