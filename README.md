# abcSplotch
Approximate Bayesian inference of spatial cellular gene expression conditioned on sample covariates. 

## Features:
- Uses generalized linear model to denoise gene expression, disentangling effects of cell type, sample covariate, and local spatial autcorrelation
- Quantifies cohort-level differential expression across sample covariates and/or cell types 
- Efficient inference via integrated nested Laplace approximation (INLA) scales to tens of millions of spots/cells
- Compatible with Visium HD, Visium v1/v2, and original STv1
- Enables deconvolution of multi-cellular data (Visium v1/v2, STv1) via per-spot cellular composition estimates

![abcSplotch model](abcSplotch.png)

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/nygctech/abcSplotch.git
cd abcSplotch
```

---

### 2. Python Environment Installation

The preprocessing and downstream analysis tools are distributed as a Python package and are intended to run inside a Conda/Mamba environment.

We strongly recommend using `mamba` (or `micromamba`) with the `conda-forge` channel.

Create the environment:

```bash
mamba env create -f environment.yml
```

Activate the environment:

```bash
conda activate abcsplotch
```

---

### 3. Install the Python Package

Install the repository in editable mode:

```bash
pip install -e . --no-deps
```

This will:

- install the `abcSplotch` Python package
- create command-line executables from the package entry points
- keep the installation linked to the local repository for development

The `--no-deps` flag prevents `pip` from attempting to reinstall scientific dependencies already managed by Conda/Mamba.

### 4. Verify installation

```bash
splotch_prepare_count_files --help
splotch_generate_input_files --help
```

or

```bash
python -c "import splotch"
```

---

## R-INLA / Apptainer Backend

The Bayesian inference backend relies on a containerized R-INLA environment distributed via Docker/Apptainer.

We recommend using the provided Apptainer image directly on HPC systems.

Many HPC environments prohibit Docker execution directly on compute nodes. The recommended workflow is therefore:

1. Build Docker image locally or on a build node (must have x86 architecture)
2. Convert to Apptainer `.sif`
3. Transfer `.sif` to the cluster
4. Execute with `apptainer exec`

---

### 1. Build the Docker image

From the `containers/` directory:

```bash
cd containers

docker build -t abcsplotch-rinla:latest .
```

---

### 2. Build the Apptainer image

```bash
apptainer build \
    abcsplotch-rinla_latest.sif \
    docker-daemon://abcsplotch-rinla:latest
```

This produces a portable, immutable Apptainer image suitable for HPC execution. The `.sif` image is self-contained and reproducible across systems supporting Apptainer/Singularity.

---

### Optional: Create a Writable Sandbox

For debugging or interactive development:

```bash
apptainer build \
    --sandbox abcsplotch-rinla.sandbox \
    abcsplotch-rinla_latest.sif
```

Note that sandbox containers are mutable and therefore less reproducible than `.sif` images.

---

## Data preprocessing

abcSplotch currently supports processing of two classes of data:

### Cell-level ST (e.g., cell-segmented Visium HD)

```splotch_generate_input_files_hd``` processes raw data in the form of (cells x genes) AnnData objects, paired with a sample-level metadata table:

```bash
splotch_generate_input_files_hd \
    -c COUNT_FILES.h5ad \   # List of .h5ad-serialized AnnData files containing raw counts for each sample
    -m METADATA_FILE.tsv \  # Table mapping samples to counts ("Anndata File") and annotations ("Level [1/2/3]")
    -l NUM_LEVELS \         # Number of levels in the hierarchical model of sample annotations (1, 2 or 3)
    -s SCALING_FACTOR \     # Depth to which raw counts will be scaled (e.g., median sequencing depth)
    -d MIN_DEPTH \          # Drop cells with fewer than this many counts
    -o OUTPUT_DIRECTORY \   # Directory in which to save generated input files
    [-n/--no-car] \         # Disable spatial (CAR) model
    [-r REGION_SIZE] \      # Width of regions in which to model spatial effect (in units of CELL_X, CELL_Y)
    [-x CELL_X] \           # Column in input AnnData.obs containing cell x-coordinate
    [-y CELL_Y] \           # Column in input AnnData.obs containing cell y-coordinate
    [-a CELL_ANNOTATION]    # Column in input AnnData.obs containing cell type annotation
```

### Bin/spot-level ST (Visium, binned Visium HD, ST v1)

```splotch_generate_input_files``` operates identically to the [original cSplotch model](https://github.com/adaly/cSplotch#preparation-of-input-data-for-csplotch), processing the outputs of [Spaceranger](https://www.10xgenomics.com/support/software/space-ranger/latest) directly.

---

## Model execution

abcSplotch will automatically select the model mode depending on the structure of the input data file:
- Compositional mode: if `N_celltypes` and per-spot compositional data (`E`) are provided
- Spatial mode: if `car` flag is set and adjacency information (`W_sparse`)
- Regional mode: if `region_list` (mapping cells to spatial regions) is provided

Additionally, the number of hierarchical levels of the model will be read from `N_levels`. 

Informed priors for top-level beta terms can be set for each cell type using `beta_prior_mean` and `beta_prior_std` (default: Normal(0,2)).

#### Usage:

```bash
apptainer exec \
    <apptainer_image> \              
    Rscript abcSplotch/inla/abcsplotch.R \
    <input_path> \
    <output_dir> \
    [--draw-samples] \ 
    [--regional-precision prec]
```

#### Arguments

| Argument | Description |
|----------|-------------|
| `apptainer_image` | Path to the .sif or .sandbox Apptainer image |
| `input_path` | Path to the Rdump-formatted input for a gene of interest, e.g., `data_[GID].R`. |
| `output_dir` | Path to top-level directory in which to store output. To keep individual directories from overcrowding, `results_[GID].R` will be stored in `output_dir/[GID//100]` subdirectory |
| `--draw-samples` | Specify that the model should draw and store samples from the joint posterior, in addition to default mode of only computing and storing marginals for each parameter. This is expensive, and should only be done when analysis requires covariance between beta terms |
| `--regional-precision=prec` | Precision of the BYM2 component used in regional model. Should be between log(100) and log(400), with lower values yielding higher impact (default: log(200)) |

#### Examples

Run storing marginals only:

```bash
apptainer exec \
    abcsplotch-rinla.sif \              # or abcsplotch-rinla.sandbox
    Rscript abcSplotch/inla/abcsplotch.R \
    data_1.R \
    output_dir \
```

Run drawing and storing joint samples from posterior:

```bash
apptainer exec \
    abcsplotch-rinla.sif \              # or abcsplotch-rinla.sandbox
    Rscript abcSplotch/inla/abcsplotch.R \
    data_1.R \
    output_dir \
    --draw-samples
```

Run with reduced importance of regional spatial component:

```bash
apptainer exec \
    abcsplotch-rinla.sif \              # or abcsplotch-rinla.sandbox
    Rscript abcSplotch/inla/abcsplotch.R \
    data_1.R \
    output_dir \
    --regional-precision=6
```

---

### Regional BYM2 hyperparameter estimation: `estimate_regional_phi_cached.R`

For large cell-level datasets, abcSplotch supports a two-stage approach to estimating the regional BYM2 mixing parameter (`phi`). This parameter controls the relative contribution of structured and unstructured regional spatial effects.

`estimate_regional_phi_cached.R` aggregates exposure-adjusted residuals across cells in each region and fits a reduced Gaussian BYM2 model to estimate gene-specific values of `phi`, using a fixed regional precision. A graph-specific penalized complexity (PC) prior is constructed once and cached for reuse across genes.

The estimated value of `phi` can subsequently be fixed in the full abcSplotch model using `--regional-phi`, while the remaining free hyperparameters are estimated as usual. This reduces the dimension of the hyperparameter optimization problem without subsetting the cells used for full model inference.

**Note:** This is an approximate, two-stage empirical Bayes procedure. Uncertainty in the estimated `phi` is not propagated through the subsequent full model fit. Currently supported for non-compositional inputs with regional spatial modeling enabled.

#### Usage

```bash
apptainer exec \
    <apptainer_image> \
    Rscript abcSplotch/inla/estimate_regional_phi_cached.R \
    --input-dir <input_dir> \
    --output-dir <output_dir> \
    --gene-panel <gene_panel.csv> \
    --action <setup|fit|aggregate> \
    [--prior-cache <prior_cache.rds>] \
    [--reference-dir <reference_dir>] \
    [--precision 200] \
    [--threads 1:1] \
    [--mode fixed|all|stats] \
    [--min-expected 0] \
    [--shard-index 1] \
    [--shard-count 1] \
    [--safe] \
    [--verbose] \
    [--fallback-phi 0.99]
```

#### Arguments

| Argument | Description |
|----------|-------------|
| `--input-dir` | Directory containing abcSplotch-generated R-dump inputs, organized as `[GID//100]/data_[GID].R`. |
| `--output-dir` | Directory in which to store the estimator configuration, per-gene results and aggregated outputs. |
| `--gene-panel` | CSV containing a column named `gid` with unique, positive, 1-indexed gene IDs corresponding to the input R-dump files. |
| `--action` | `setup`: construct/validate the cached prior and initialize the run; `fit` (default): estimate phi for the assigned genes; `aggregate`: combine and validate results for the complete panel. |
| `--prior-cache` | Path to the cached graph-specific PC prior (default: `output_dir/bym2_phi_prior.rds`). The same cache can be reused across runs if graph, INLA version and prior settings match. |
| `--reference-dir` | Optional directory containing unrestricted abcSplotch results, from which reference phi estimates are extracted for validation. Not required for production inference. |
| `--precision` | Fixed regional BYM2 precision on the **natural scale** (default: 200). Unlike `abcsplotch.r --regional-precision`, this argument does not take log precision. |
| `--threads` | INLA threading configuration (default: `1:1`). |
| `--mode` | `fixed` (default): estimate phi with regional precision fixed; `all`: additionally fit a model with free regional precision; `stats`: compute regional residual diagnostics only. |
| `--min-expected` | Minimum expected count per informative region in the reduced model (default: 0). Regions with invalid residuals or observation variances are excluded from its likelihood. |
| `--shard-index` | 1-indexed worker index for parallel fitting (default: 1; fit action only). |
| `--shard-count` | Total number of disjoint gene shards (default: 1; fit action only). |
| `--safe` | Enable INLA automatic recovery attempts (disabled by default). |
| `--verbose` | Print detailed INLA output. |
| `--fallback-phi` | Optional natural-scale phi value strictly between 0 and 1 to use for failed fixed-precision fits during aggregation. Missing results and input-preparation failures do not receive a fallback. |

#### Examples

Prepare a CSV containing the gene indices to be processed (e.g., `gene_panel.csv`):

```csv
gid
1
10
105
```

Run setup once, fit all selected genes, and aggregate the results. The following examples assume execution from the parent directory of the cloned `abcSplotch` repository:

```bash
CONTAINER=abcsplotch-rinla.sif
SCRIPT=abcSplotch/inla/estimate_regional_phi_cached.R

COMMON_ARGS=(
    --input-dir input_dir
    --output-dir phi_output_dir
    --gene-panel gene_panel.csv
    --precision 200
    --threads 1:1
    --mode fixed
)

# Construct and cache the PC prior
apptainer exec "$CONTAINER" Rscript "$SCRIPT" \
    "${COMMON_ARGS[@]}" --action setup

# Estimate phi for each gene
apptainer exec "$CONTAINER" Rscript "$SCRIPT" \
    "${COMMON_ARGS[@]}" --action fit

# Combine results and generate a production manifest
apptainer exec "$CONTAINER" Rscript "$SCRIPT" \
    "${COMMON_ARGS[@]}" --action aggregate
```

The three actions must use consistent dataset, estimator and model settings. Use a new output directory if these settings change. Input files must remain unchanged during the run. Re-running the fit action skips compatible successful results and retries failed or missing fits.

#### Parallel execution

For large gene panels, the fit action can be executed in parallel following a single serial setup action. For example, the following command can be included in a Slurm array script submitted with `--array=1-100`:

```bash
apptainer exec "$CONTAINER" Rscript "$SCRIPT" \
    "${COMMON_ARGS[@]}" \
    --action fit \
    --shard-index "$SLURM_ARRAY_TASK_ID" \
    --shard-count 100
```

Each worker processes a distinct subset of the same gene panel and writes its own per-gene results. Run aggregation once after all workers have finished. Workers with incomplete fits exit with a non-zero status; rerunning a worker skips its successful fits. A worker killed abruptly may leave a lock directory; inspect and remove a stale lock only after verifying that the corresponding process is no longer running.

#### Outputs

| File | Description |
|------|-------------|
| `run_config.rds` | Dataset identity, input fingerprints, graph and estimator settings. |
| `bym2_phi_prior.rds` | Cached graph-specific PC prior, unless a different path was supplied. |
| `stats_[GID].csv` | Per-gene regional residual and spatial autocorrelation diagnostics. |
| `phi_[GID]_fixed_precision.csv` | Per-gene phi estimates, approximate uncertainty summaries, timing and failure status (`all` mode also creates free-precision results). |
| `regional_statistics.csv` | Aggregated regional diagnostics. |
| `phi_estimates.csv` | Aggregated phi estimation results (fixed/all modes). |
| `completion_status.csv` | Status of each requested gene and estimation mode. |
| `phi_manifest_audit.csv` | Complete record of estimated, fallback and unavailable production phi values. |
| `production_phi.csv` | Final GID-to-phi mapping for full abcSplotch inference, created only when every gene has a usable value in fixed/all modes. |

To explicitly use a fallback value of 0.99 for failed fixed-precision fits, run aggregation with `--fallback-phi 0.99`. The source of each production value is retained in the `phi_source` column.

#### Model execution with estimated phi

Use the natural-scale value from the `phi` column of `production_phi.csv` for the corresponding GID. For example, if the estimated phi for gene 1 were 0.95:

```bash
apptainer exec \
    abcsplotch-rinla.sif \
    Rscript abcSplotch/inla/abcsplotch.r \
    input_dir/0/data_1.R \
    output_dir \
    --regional-phi 0.95 \
    --regional-precision 5.298317366548036
```

The example uses the default regional precision of 200 (`log(200)` in `abcsplotch.r`). Use the same regional precision in both stages of inference. If `--regional-phi` is omitted, phi remains a free hyperparameter in the full abcSplotch model.

## Downstream analysis & visualization

### Differential expression testing: `compute_contrasts.r`

Computes posterior contrasts between pairs of regression coefficients using either:

- the Gaussian approximation derived from posterior marginal summaries, or
- stored joint posterior samples.

The script supports both the effective hierarchical coefficients (`beta_l1`, `beta_l2`, `beta_l3`) and the raw hierarchy components (`beta_l1`, `delta_l2`, `delta_l3`).

#### Usage

```bash
Rscript compute_contrasts.r \
    <results_rds> \
    <output_prefix> \
    <delta_or_NA> \
    <use_samples_TRUE_FALSE> \
    <beta1:beta2> [beta3:beta4 ...] \
    [--beta-set=effective|components]
```

#### Arguments

| Argument | Description |
|----------|-------------|
| `results_rds` | Path to the saved abcSplotch results object (`.rds`). |
| `output_prefix` | Prefix for the output `.csv` and `.rds` files. |
| `delta_or_NA` | Minimum effect size threshold. Use `NA` to disable effect-size thresholding. |
| `use_samples_TRUE_FALSE` | `TRUE` to compute contrasts from stored joint posterior samples; `FALSE` to use the Gaussian approximation from marginal summaries. |
| `beta1:beta2` | Contrast specification (`beta1 - beta2`). Multiple contrasts may be supplied. |
| `--beta-set` | *(Optional)* Which coefficients to use. Defaults to `effective`. |

#### Beta sets

| Option | Uses |
|--------|------|
| `effective` *(default)* | `res$beta_effective` (`beta_l1`, `beta_l2`, `beta_l3`) |
| `components` | `res$beta_components` (`beta_l1`, `delta_l2`, `delta_l3`) |

#### Examples

Level-2 effective contrast from Gaussian marginals:

```bash
Rscript compute_contrasts.r \
    results.rds \
    crc_contrasts \
    2 \
    FALSE \
    beta_l2_c1_m6:beta_l2_c1_m2
```

Level-3 effective contrast using joint posterior samples:

```bash
Rscript compute_contrasts.r \
    results.rds \
    crc_contrasts \
    2 \
    TRUE \
    beta_l3_c8_m6:beta_l3_c8_m2
```

Contrast between raw level-2 hierarchy components:

```bash
Rscript compute_contrasts.r \
    results.rds \
    delta_contrasts \
    NA \
    TRUE \
    delta_l2_c8_m6:delta_l2_c8_m2 \
    --beta-set=components
```

#### Outputs

The script writes

- `<output_prefix>.csv`
- `<output_prefix>.rds`

containing posterior means, standard deviations, credible intervals, posterior probabilities, and (optionally) effect-size threshold statistics for each requested contrast.

---

### Posterior plotting: `plot_beta_kde.R`

Plots posterior distributions for one or more regression coefficients.

Two plotting modes are available:

- **marginal** — plots the INLA posterior marginal densities.
- **joint** — plots kernel density estimates (KDEs) of stored joint posterior samples.

The script can visualize either the effective hierarchical coefficients or the raw hierarchy components.

#### Usage

```bash
Rscript plot_beta_kde.R \
    <results_rds> \
    <mode> \
    <beta_names_comma_sep> \
    [labels_comma_sep] \
    [output_png] \
    [--beta-set=effective|components]
```

#### Arguments

| Argument | Description |
|----------|-------------|
| `results_rds` | Path to the saved abcSplotch results object. |
| `mode` | Either `marginal` or `joint`. |
| `beta_names_comma_sep` | Comma-separated coefficient names. |
| `labels_comma_sep` | *(Optional)* Legend labels. Defaults to coefficient names. |
| `output_png` | *(Optional)* Output PNG filename. If omitted, the plot is shown interactively. |
| `--beta-set` | *(Optional)* Which coefficient collection to use. Defaults to `effective`. |

#### Beta sets

| Option | Uses |
|--------|------|
| `effective` *(default)* | `res$beta_effective` (`beta_l1`, `beta_l2`, `beta_l3`) |
| `components` | `res$beta_components` (`beta_l1`, `delta_l2`, `delta_l3`) |

#### Examples

Plot posterior marginals for two effective level-2 coefficients:

```bash
Rscript plot_beta_kde.R \
    results.rds \
    marginal \
    beta_l2_c1_m1,beta_l2_c2_m1 \
    Condition1,Condition2
```

Plot KDEs from joint posterior samples:

```bash
Rscript plot_beta_kde.R \
    results.rds \
    joint \
    beta_l3_c5_m1,beta_l3_c8_m1 \
    Young,Old \
    beta_l3.png
```

Plot raw hierarchy components:

```bash
Rscript plot_beta_kde.R \
    results.rds \
    joint \
    delta_l2_c1_m1,delta_l2_c2_m1 \
    Delta1,Delta2 \
    delta_l2.png \
    --beta-set=components
```

#### Notes

- `marginal` mode visualizes the one-dimensional INLA posterior marginals.
- `joint` mode visualizes kernel density estimates computed from the stored joint posterior samples.
- Multiple coefficients are overlaid on a common set of axes for comparison.

---
