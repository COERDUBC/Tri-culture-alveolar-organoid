# Tri-culture alveolar-fibrosis organoid — RNA-seq analysis

Analysis code for the manuscript of Characterization of tri-culture alveolar-like organoids to study fibrotic lung diseases. Read-level processing and quantification
(nf-core/rnaseq 3.26.0, STAR 2.7.11b, Salmon 1.10.3, GRCh38 / GENCODE 49) run
upstream. Stage 01 accepts either the filtered count matrix and sample metadata
or the completed STAR-Salmon output.

A tri-culture alveolar organoid (one fibroblast and two epithelial cell lines)
treated with **TGF-β1** or **Bleomycin** against untreated **Control**.

## Design

18 libraries: 3 conditions × 3 replicates × 2 batches. The sample metadata carries
`sample, condition, batch` with conditions `Control`, `TGF`, `Bleo`.

The design is `~ batch + condition`, so batch is a covariate in every test;
`removeBatchEffect` is applied only to the log-CPM used for the PCA and heatmaps. 
`Control` is the reference level. Inference is limma-voom with eBayes moderation, 
and GSEA ranks genes by the same moderated t-statistic. 
Contrasts: TGF-β1 vs Control, Bleomycin vs Control, TGF-β1 vs Bleomycin.

Figures display the internal IDs as TGF-β1 / Bleomycin / Control through
`display_labels` in `config.yml`; do not rename the metadata IDs.

## Layout

```
config.yml           # committed template: paths, design, thresholds, external references
config_local.yml     # same schema with this machine's real paths — used if present, git-ignored
setup_packages.R     # one-time package installation
r_scripts/
  common.R           # config, run folder, save_plot, palettes, GSE136831 state profiles
  01_import.R        # filtered counts or Salmon, limma-voom fit, PCA, sample distances
  02_de.R            # per-contrast DE, volcano + heatmap, targeted marker panel
  03_gsea.R          # MSigDB GSEA + the Ryu 2024 aberrant-basaloid module
  04_cibersortx_prep.R      # bulk mixture file for the CIBERSORTx website
  05_GSE136831_reference.R  # donor-balanced five-state reference (>= 64 GB RAM)
  06_deconvolution.R # five-state abundance + treatment tests
  07_lr.R            # connectomeDB2025 ligand-receptor candidates
  08_nichenet.R      # NicheNet ligand activity + active-LR chord
bash_run/            # step1 / step2 / step3 — plain bash, no scheduler
data/                # signature matrix and optional processed inputs described below
session_info/        # R and package versions from the run that produced the results
runs/                # per-run pipeline output (git-ignored)
```

## Setup

For the three-CSV workflow, choose [Docker](#run-with-docker) or your local R
installation. Docker includes the required R packages. For a local installation
of the full workflow, run the following command.

``` bash
Rscript setup_packages.R
```

### Quick start with three CSV files

Place the following files in `data/`. Keep the supplied `config.yml` unchanged.
You can run QC, differential expression and the primary CIBERSORTx analysis
without creating `config_local.yml` or running the web jobs again.

| File | Contents |
|---|---|
| `data/gene_counts_filtered.csv` | `gene_id`, `gene`, then one column per sample. Use integer counts exported after `filterByExpr` and before TMM. |
| `data/sample_metadata.csv` | One row per sample with `sample`, `condition` and `batch`. Sample IDs must match the count column names. |
| `data/CIBERSORTx_cap4_Results.csv` | Primary absolute-mode CIBERSORTx CSV. Use one row per sample with `Mixture`, `ATI`, `ATII`, `Aberrant_Basaloid`, `Fibroblast` and `Myofibroblast`. Standard diagnostic columns are accepted. |

For local R, run from the repository root in a UTF-8 terminal. Add
`Rscript r_scripts/03_gsea.R` after Stage 02 to include enrichment analysis.

```bash
Rscript r_scripts/01_import.R
Rscript r_scripts/02_de.R
Rscript r_scripts/06_deconvolution.R
```

Stage 06 reads the model from Stage 01 and checks the CIBERSORTx sample IDs.
When `data/CIBERSORTx_cap4_Results.csv` exists, it takes priority over configured
paths and Stage 06 skips the second-reference sensitivity analysis. To run
with configured inputs, move or rename that CSV and set the Stage 06 paths below.
For Stages 07–08, see [reference files and downloads](#reference-files-and-downloads).

With both count and metadata files present, Stage 01 aligns the counts to the metadata and starts
normalization at TMM. With neither file present, it imports Salmon and filters
genes. With only one file present, it stops and names the missing file.
To select Salmon even when the CSVs are present, run
`FIBRES_INPUT=salmon Rscript r_scripts/01_import.R`. Use `FIBRES_INPUT=csv` to
require the exported pair.

### Run with Docker

The default command runs Stages **01, 02, 03 and 06** from the three CSV files
above. The Linux AMD64 image also includes the Stage 07 and 08 dependencies,
including circlize 0.4.18 and nichenetr 2.2.1.1. The ARM64 image covers the
default workflow only.

#### Build and check the server environment without running the analysis

On an x86-64 Linux server with Docker Engine, run these commands from the
directory containing `Dockerfile`. Building requires internet access to download
the locked Conda packages and the [pinned NicheNet source](https://github.com/saeyslab/nichenetr/tree/66f90d5eeafef280b2b2f339b3fd70ffec1781dd).
No study data, reference networks or host R installation are required.

```bash
docker build --platform linux/amd64 -t fibres-rna:1.1 .
docker run --rm --network none fibres-rna:1.1 Rscript --vanilla -e \
  'for (p in c("edgeR","limma","fgsea","circlize","nichenetr")) { loadNamespace(p); cat(p, as.character(packageVersion(p)), "\n") }'
```

The build checks package loading and parses the R files. The second command
prints package versions and exits. Neither command runs an analysis. Stages
07 and 08 require [separate reference files](#reference-files-and-downloads)
if you choose to run them later.

#### Run the default analysis with the three CSVs

Start Docker Desktop or Docker Engine. On an Apple Silicon Mac, use the
[Apple silicon installer](https://docs.docker.com/desktop/setup/install/mac-install/).
Run these commands from the directory containing `Dockerfile`.

```bash
docker build -t fibres-rna:1.1 .
mkdir -p runs/docker
docker run --rm --user "$(id -u):$(id -g)" \
  --mount "type=bind,source=$PWD/data,target=/analysis/data,readonly" \
  --mount "type=bind,source=$PWD/runs/docker,target=/analysis/runs" \
  fibres-rna:1.1
```

The build excludes local data, outputs and `config_local.yml`. The container reads
the three CSV files from the host and writes a new folder under `runs/docker/`.
Open `runs/docker/CURRENT_RUN` to find its name. The first GSEA run needs internet
access to download MSigDB. Subsequent runs reuse `runs/docker/.cache/`.
Rebuild after changing the bundled scripts, configuration or package locks.

The image uses R 4.5.3 and the package versions from the working Conda environment.
Docker selects the [ARM64](docker/linux-arm64.lock) or [AMD64](docker/linux-amd64.lock)
Linux package lock at build time. The original manuscript run used R 4.5.0.
For the study inputs, check for 20,439 genes × 18 samples, 1,391 significant genes
for TGF vs Control, 1,505 for Bleo vs Control and 2,297 for TGF vs Bleo.

### Paths for other workflows

For machine-specific paths, copy `config.yml` to `config_local.yml` once and
edit the existing keys below in the copy. Paths are relative to the repository
root or absolute. `CONFIG=<file>` takes priority over `config_local.yml`, which
takes priority over `config.yml`. Each stage prints the selected file.

| Stage | Existing key | Value to supply |
|---|---|---|
| 01, Salmon only | `input.salmon_dir` | Directory containing `<sample>/quant.sf` for each sample |
| 01, Salmon only | `input.tx2gene` | Path to `salmon.merged.tx2gene.tsv` |
| 01, Salmon only | `input.metadata` | Path to the sample metadata CSV |
| 05 | `deconvolution.GSE136831_atlas.source.data_dir` | Directory containing the four GSE136831 files listed in the template |
| 06 | `deconvolution.cibersortx.GSE136831_lineage_result` | Primary CIBERSORTx absolute-mode result when `data/CIBERSORTx_cap4_Results.csv` is absent |
| 06 | `deconvolution.cibersortx.GSE136831_lineage_result_sensitivity` | Set to `""` if only the primary result is available, otherwise supply the second result path |
| 07 | `crosstalk.GSE136831_reference_file` | Five-state reference TSV if the current run lacks the Stage 05 profiles |
| 07 | `crosstalk.lr_csv` | Human ConnectomeDB2025 CSV |
| 08, optional | `nichenet.ligand_target_matrix` and `nichenet.lr_network` | Matched NicheNet RDS files |

## Full workflow

From the repository root (RStudio Terminal or any shell). Export the UTF-8
locale first — without it svglite renders `TGF-β1` as mojibake:

``` bash
cd /path/to/Tri_organoid
export LANG=C.UTF-8 LC_ALL=C.UTF-8

# step 1 — stages 01-03: DE and pathways
Rscript r_scripts/01_import.R            # creates runs/run_<timestamp>/, writes runs/CURRENT_RUN
Rscript r_scripts/02_de.R                # per-contrast DE, volcanoes, heatmaps, marker panel
Rscript r_scripts/03_gsea.R              # MSigDB GSEA + Ryu 2024 aberrant-basaloid module

# step 2 — stages 04-05: CIBERSORTx inputs, >= 64 GB RAM for 05
Rscript r_scripts/04_cibersortx_prep.R   # bulk_mixture_cpm.tsv
Rscript r_scripts/05_GSE136831_reference.R  # GSE136831_reference_donor_cap<k>.tsv

# Run the two web jobs. Save the primary result as data/CIBERSORTx_cap4_Results.csv
# or use the configured paths described above.

# step 3 — stages 06-08: deconvolution and cross-talk
Rscript r_scripts/06_deconvolution.R     # five-state abundance + treatment tests
Rscript r_scripts/07_lr.R                # connectomeDB2025 ligand-receptor candidates
Rscript r_scripts/08_nichenet.R          # NicheNet ligand activity + active-LR chord
```

The three wrapper scripts are equivalent — each sets the locale itself and calls
its stages in order:

``` bash
bash bash_run/step1_de.sh                 # stages 01-03: DE and pathways
bash bash_run/step2_cibersortx_prep.sh    # stages 04-05: CIBERSORTx inputs, >= 64 GB RAM
# Save the CIBERSORTx result as data/CIBERSORTx_cap4_Results.csv or use configured paths.
bash bash_run/step3_downstream.sh         # stages 06-08: deconvolution and cross-talk
```

`r_scripts/common.R` is sourced by every stage, never run on its own. Stage 01
creates the run folder and writes `runs/CURRENT_RUN`; every later stage reads
that pointer, so run 01 first, and keep the stages in numerical order within a step. 
Confirm stage 01 prints `Model: NNNNN genes x 18 samples`. 
Stages 02-08 can be re-run individually against the current run folder 
(for example after changing a threshold in `config.yml`) 
without repeating stage 01; to target an older run instead of the
one in `runs/CURRENT_RUN`, pass its folder name in `OUT`, e.g.
`OUT=run_2026-08-20_10-00-00 Rscript r_scripts/03_gsea.R`. Stage 08 prints a
skip message instead of failing when its NicheNet files are blank or still
`TO_FILL`.

Each run folder holds `objects/` (RDS cache), `tables/`, `figures/`
(+ `figures/biorender_png/`), the `config.yml` used, `package_versions.csv` and
`sessionInfo.txt`. To keep a console log: `bash bash_run/step1_de.sh 2>&1 | tee step1.log`.
The copies in `session_info/` are from the run that produced the reported
results.

### CIBERSORTx

CIBERSORTx is a hosted tool, so it runs between steps 2 and 3. Step 2 writes
`runs/<run>/cibersortx_upload/` containing the mixture `bulk_mixture_cpm.tsv`
(stage 04) and the single-cell reference `GSE136831_reference_donor_cap<k>.tsv`
(stage 05, where `<k>` is the configured cells-per-donor cap). At
https://cibersortx.stanford.edu run two jobs: **Create Signature Matrix**
(Custom / scRNA-seq, that reference, quantile normalization off), then **Impute
Cell Fractions** (that signature, the mixture, S-mode batch correction with the
same reference, 1000 permutations, quantile normalization off, absolute mode on).
Absolute mode is deliberate — relative fractions are compositional, so one state
can only rise if others fall. Save the primary result as `data/CIBERSORTx_cap4_Results.csv`
or use the Stage 06 paths above. For Stage 07, also set
`crosstalk.GSE136831_reference_file` and `crosstalk.lr_csv` in `config_local.yml`.

The signature matrix behind the reported results is committed at
`data/Triple_coculture_3D_Alveolar_Organoid_Deconvolution_SigMatrix.txt`
(2,210 genes × the five states), so the imputation can be repeated without
rebuilding the single-cell reference or re-running Create Signature Matrix.

## Figures

All cell-state analyses use five states: ATI, ATII, Aberrant_Basaloid,
Fibroblast, Myofibroblast.

| Figure | Script | Table |
|---|---|---|
| `pca.svg`, `sample_distances.svg` | `01_import.R` | — |
| `volcano_{TGF,Bleo}_vs_Control.svg`, `heatmap_{TGF,Bleo}_vs_Control.svg` | `02_de.R` | `de_<contrast>.csv`, `de_significant_all_contrasts.csv` |
| `targeted_aberrant_basal_marker_expression.svg` | `02_de.R` | `targeted_marker_expression{,_summary}.csv`, `targeted_marker_treatment_effects.csv` |
| `gsea_hallmark_dotplot_{TGF,Bleo}_vs_Control.svg` | `03_gsea.R` | `gsea_msigdb.csv` |
| `gsea_ryu2024_programme_and_leading_edge.svg` | `03_gsea.R` | `gsea_ryu2024.csv`, `ryu2024_leading_edge{,_heatmap}.csv` |
| `deconvolution_GSE136831_states{,_boxplot}.svg` | `06_deconvolution.R` | `deconvolution_GSE136831_states.csv`, `deconvolution_treatment_tests.csv` |
| `lr_treatment_associated.svg` | `07_lr.R` | `lr_candidates.csv` |
| `nichenet_lr_chord_{TGF,Bleo}_vs_Control.svg` | `08_nichenet.R` | `nichenet_ligand_activity_<contrast>.csv`, `nichenet_active_lr_<contrast>.csv` |

## Reference files and downloads

### Stage 05 generates the five-state reference

Stages 07 and 08 first look for `runs/<run>/objects/GSE136831_state_profiles.rds`.
If that file exists, you can reuse it without downloading the atlas. If you have
the Stage 05 reference TSV from an earlier run, set
`crosstalk.GSE136831_reference_file` to its path in `config_local.yml`.
Stage 07 will rebuild the profiles from the TSV.

To generate both files from scratch, download these four [GSE136831 supplementary
files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831) into one
directory and keep them compressed.

- [GSE136831_RawCounts_Sparse.mtx.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/GSE136831_RawCounts_Sparse.mtx.gz)
- [GSE136831_AllCells.GeneIDs.txt.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/GSE136831_AllCells.GeneIDs.txt.gz)
- [GSE136831_AllCells.cellBarcodes.txt.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/GSE136831_AllCells.cellBarcodes.txt.gz)
- [GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz)

Set `deconvolution.GSE136831_atlas.source.data_dir` to that directory and run
`Rscript r_scripts/05_GSE136831_reference.R` in the active run. With the default
donor cap of four, Stage 05 writes `cibersortx_upload/GSE136831_reference_donor_cap4.tsv`
and `objects/GSE136831_state_profiles.rds` under `runs/<run>/`.

### Stages 07 and 08 use external databases

Download the human files below and set the corresponding paths in
`config_local.yml`. Stage 07 uses [ConnectomeDB2025, release CDB2025v1](https://connectomedb.org/downloads/CDB2025v1/CSV/index.html).
Optional Stage 08 uses both files from [NicheNet v2 on Zenodo](https://zenodo.org/records/7074291)
and the `objects/lr_candidates.rds` produced by Stage 07.

| Stage | Direct download | Path in `config_local.yml` |
|---|---|---|
| 07 | [ConnectomeDB2025_human.csv](https://connectomedb.org/downloads/CDB2025v1/CSV/ConnectomeDB2025_human.csv) | `crosstalk.lr_csv` |
| 08 | [ligand_target_matrix_nsga2r_final.rds](https://zenodo.org/records/7074291/files/ligand_target_matrix_nsga2r_final.rds) | `nichenet.ligand_target_matrix` |
| 08 | [lr_network_human_21122021.rds](https://zenodo.org/records/7074291/files/lr_network_human_21122021.rds) | `nichenet.lr_network` |

### Stage 03 gene programme

The 18-gene subset from [Ryu et al. (2024)](https://doi.org/10.1186/s12864-024-11031-5)
is listed in `config.yml`.

## Data availability

The sequencing data supporting this analysis are available from the
corresponding author on reasonable request.
