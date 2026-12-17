#!/usr/bin/env Rscript

# Regional BYM2 phi estimator for non-compositional abcSplotch inputs.
# Two-stage plug-in inference: estimate phi here, then pass the natural-scale
# posterior mean to abcsplotch.r --regional-phi. Regional precision is specified
# on the NATURAL scale here (unlike abcsplotch.r --regional-precision).
#
# Workflow:
#   --action setup      (serial; prepare graph-specific prior + run manifest)
#   --action fit        (serial or disjoint shards; atomic per-gene outputs)
#   --action aggregate  (serial, after workers finish; verify and consolidate)
# All actions use the same input/output directories and scientific settings.
# Run with --help for usage. No hard-coded datasets or gene IDs.

ESTIMATOR_VERSION <- "1.0.0"
SCHEMA_VERSION <- 1L

parser <- argparse::ArgumentParser(
    description = "Estimate gene-specific regional BYM2 phi for abcSplotch"
)
parser$add_argument("--action", choices = c("setup", "fit", "aggregate"),
                    default = "fit")
parser$add_argument("--input-dir", required = TRUE,
                    help = "Directory containing <gid/100>/data_<gid>.R")
parser$add_argument("--output-dir", required = TRUE)
parser$add_argument("--gene-panel", required = TRUE,
                    help = "CSV with a gid column of positive 1-indexed integers")
parser$add_argument("--prior-cache", default = NULL,
                    help = "Prior RDS; default: OUTPUT_DIR/bym2_phi_prior.rds")
parser$add_argument("--reference-dir", default = NULL,
                    help = "Optional unrestricted results directory (validation only)")
parser$add_argument("--threads", default = "1:1")
parser$add_argument("--precision", type = "double", default = 200,
                    help = "Regional BYM2 precision, NATURAL scale")
parser$add_argument("--mode", choices = c("fixed", "all", "stats"),
                    default = "fixed",
                    help = "fixed: estimate phi at fixed precision; all: also fit free precision; stats: diagnostics only")
parser$add_argument("--min-expected", type = "double", default = 0,
                    help = "Minimum expected count per informative region (default preserves validated estimator)")
parser$add_argument("--shard-index", type = "integer", default = 1,
                    help = "1-indexed worker shard, fit action only")
parser$add_argument("--shard-count", type = "integer", default = 1,
                    help = "Number of disjoint round-robin shards, fit action only")
parser$add_argument("--safe", action = "store_true", default = FALSE,
                    help = "Opt in to INLA automatic retries (default off)")
parser$add_argument("--verbose", action = "store_true", default = FALSE,
                    help = "Print verbose INLA output")
parser$add_argument("--fallback-phi", type = "double", default = NULL,
                    help = "Aggregate only: explicit fallback for failed fixed-precision INLA fits, not missing/preparation failures")
args <- parser$parse_args()

fail <- function(...) stop(..., call. = FALSE)
is_phi <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0 && x < 1
}
is_positive_integer <- function(x) {
    is.numeric(x) && length(x) > 0L &&
        all(is.finite(x) & x >= 1 & x <= .Machine$integer.max & x == floor(x))
}
if (!is.finite(args$precision) || args$precision <= 0)
    fail("--precision must be positive and finite")
if (!is.finite(args$min_expected) || args$min_expected < 0)
    fail("--min-expected must be nonnegative and finite")
if (!grepl("^[1-9][0-9]*(:[1-9][0-9]*)?$", args$threads))
    fail("--threads must be a positive integer or outer:inner")
if (!is_positive_integer(c(args$shard_index, args$shard_count)) ||
    args$shard_index > args$shard_count)
    fail("Invalid shard index/count")
if (args$action != "fit" &&
    (args$shard_index != 1L || args$shard_count != 1L))
    fail("Sharding is only supported by --action fit")
if (!is.null(args$fallback_phi) &&
    (args$action != "aggregate" || args$mode == "stats" ||
     !is_phi(args$fallback_phi)))
    fail("--fallback-phi requires aggregate, fixed/all mode and 0 < phi < 1")

# Canonical paths are only used for identity/validation inside the same
# container. Use paths as supplied by the caller for actual input I/O.
canonical <- function(path) normalizePath(path, mustWork = TRUE)
if (!dir.exists(args$input_dir)) fail("Missing input directory: ", args$input_dir)
if (!is.null(args$reference_dir) && !dir.exists(args$reference_dir))
    fail("Missing reference directory: ", args$reference_dir)
if (!dir.exists(args$output_dir)) {
    if (args$action != "setup") fail("Run --action setup first")
    dir.create(args$output_dir, recursive = TRUE, showWarnings = FALSE)
}
out <- args$output_dir
prior_cache <- if (is.null(args$prior_cache))
    file.path(out, "bym2_phi_prior.rds") else args$prior_cache
if (args$mode != "stats" && args$action == "setup")
    dir.create(dirname(prior_cache), recursive = TRUE, showWarnings = FALSE)
if (args$mode != "stats" && !dir.exists(dirname(prior_cache)))
    fail("Missing prior cache directory: ", dirname(prior_cache))
prior_identity <- if (args$mode != "stats")
    file.path(canonical(dirname(prior_cache)), basename(prior_cache)) else NULL

read_panel <- function(path) {
    a <- read.csv(path, stringsAsFactors = FALSE)
    if (!"gid" %in% names(a)) fail("Gene panel must contain a gid column")
    g <- suppressWarnings(as.numeric(a$gid))
    if (!is_positive_integer(g)) fail("Gene panel contains invalid GIDs")
    if (anyDuplicated(g)) fail("Gene panel contains duplicate GIDs")
    sort(as.integer(g))
}
gids <- read_panel(args$gene_panel)

input_path <- function(gid) file.path(
    args$input_dir, gid %/% 100L, sprintf("data_%d.R", gid)
)
reference_path <- function(gid) file.path(
    args$reference_dir, gid %/% 100L, sprintf("results_%d.R", gid)
)
stats_path <- function(gid) file.path(out, sprintf("stats_%d.csv", gid))
fit_path <- function(gid, method) file.path(
    out, sprintf("phi_%d_%s.csv", gid, method)
)
config_path <- file.path(out, "run_config.rds")
methods <- switch(args$mode, fixed = "fixed_precision",
                  all = c("fixed_precision", "free_precision"),
                  stats = character(0))

# Temporary files are on the same filesystem as their final destinations.
atomic_write <- function(path, writer) {
    tmp <- tempfile(pattern = ".partial_", tmpdir = dirname(path))
    on.exit(unlink(tmp), add = TRUE)
    writer(tmp)
    if (!file.rename(tmp, path)) fail("Could not publish: ", path)
}
write_csv_atomic <- function(x, path) {
    atomic_write(path, function(tmp) write.csv(x, tmp, row.names = FALSE))
}
save_rds_atomic <- function(x, path) {
    atomic_write(path, function(tmp) saveRDS(x, tmp))
}

# mkdir is used as a cooperative, exclusive lock. Shards should be disjoint.
# After a worker is killed, manually remove its lock ONLY once it is confirmed
# that no corresponding process is still running.
with_lock <- function(path, expr) {
    if (!dir.create(path, showWarnings = FALSE))
        fail("Lock exists or cannot be created: ", path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    writeLines(c(paste("host:", Sys.info()[["nodename"]]),
                 paste("pid:", Sys.getpid()), paste("time:", Sys.time())),
               file.path(path, "owner.txt"))
    force(expr)
}

snapshot <- function(g) {
    f <- file.info(vapply(g, input_path, character(1)))
    if (any(is.na(f$size) | f$size <= 0 | is.na(f$isdir) | f$isdir))
        fail("Missing or empty input for GID(s): ",
             paste(g[is.na(f$size) | f$size <= 0 | is.na(f$isdir) | f$isdir],
                   collapse = ", "))
    data.frame(gid = g, size = unname(f$size),
               mtime = as.numeric(f$mtime))
}
# File size + mtime fingerprints avoid rereading the large R-dumps just to hash
# them. Inputs must be immutable during the run; this is not a content checksum.
check_inputs <- function(config, g) {
    old <- config$inputs[match(g, config$inputs$gid), , drop = FALSE]
    now <- snapshot(g)
    if (anyNA(old$gid) || !identical(old$size, now$size) ||
        !identical(old$mtime, now$mtime))
        fail("Input files changed since setup; use a fresh output directory")
}

# Fingerprint the executable script as well as the declared schema/version.
# A source edit requires a fresh output directory, avoiding mixed estimators.
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_arg) != 1L) fail("Invoke this script using Rscript")
script_checksum <- unname(tools::md5sum(sub("^--file=", "", script_arg)))
if (length(script_checksum) != 1L || is.na(script_checksum))
    fail("Cannot identify estimator source file")
settings <- list(
    schema = SCHEMA_VERSION,
    script_md5 = script_checksum,
    estimator_version = ESTIMATOR_VERSION,
    input_dir = canonical(args$input_dir),
    reference_dir = if (is.null(args$reference_dir)) NULL else canonical(args$reference_dir),
    prior_cache = prior_identity,
    mode = args$mode,
    precision = args$precision,
    min_expected = args$min_expected,
    safe = args$safe,
    pc_u = 0.5, pc_alpha = 0.8,
    scale_model = TRUE, adjust_for_con_comp = TRUE,
    integration = "eb"
)

# Aggregation deliberately needs only argparse/base R; INLA is not loaded there.
if (args$action != "aggregate") {
    suppressPackageStartupMessages({
        library(INLA)
        library(Matrix)
        library(rstan)
    })
    INLA::inla.setOption(num.threads = args$threads)
    cat("INLA threads:", INLA::inla.getOption("num.threads"), "\n")
}

validate_input <- function(d) {
    required <- c("car", "counts", "size_factors", "region_list",
                  "N_spots", "tissue_mapping", "D", "W_sparse")
    missing <- setdiff(required, names(d))
    if (length(missing)) fail("Missing input field(s): ", paste(missing, collapse = ", "))
    if ("N_celltypes" %in% names(d))
        fail("Compositional inputs are not supported")
    if (length(d$car) != 1L || !is.finite(d$car) || d$car <= 0)
        fail("A regional spatial model is required")
    if (!is_positive_integer(d$region_list))
        fail("region_list must contain positive integer region IDs")
    if (!is_positive_integer(d$D) || !is_positive_integer(d$tissue_mapping))
        fail("D and tissue_mapping must contain positive integers")
    n <- d$N_spots
    if (!is.numeric(n) || !length(n) || any(!is.finite(n) | n < 0 | n != floor(n)) ||
        length(n) != length(d$tissue_mapping) || sum(n) <= 0)
        fail("Invalid N_spots/tissue_mapping")
    if (length(d$counts) != sum(n) ||
        length(d$counts) != length(d$size_factors) ||
        length(d$counts) != length(d$region_list) ||
        length(d$counts) != length(d$D))
        fail("Inconsistent cell-level input lengths")
}

make_graph <- function(d) {
    R <- as.integer(max(d$region_list))
    e <- d$W_sparse
    if (!is.matrix(e) || ncol(e) != 2L)
        fail("W_sparse must be a two-column matrix of region IDs")
    if (length(e) && (!is_positive_integer(e) || any(e > R)))
        fail("W_sparse contains out-of-range region IDs")
    W <- Matrix::sparseMatrix(i = c(e[, 1], e[, 2]),
                              j = c(e[, 2], e[, 1]),
                              x = rep(1, 2L * nrow(e)), dims = c(R, R))
    W@x[] <- 1
    diag(W) <- 0
    Matrix::drop0(W)
}

prior_metadata <- function(W) list(
    graph = W, u = settings$pc_u, alpha = settings$pc_alpha,
    scale.model = TRUE, adjust.for.con.comp = TRUE,
    inla_version = as.character(packageVersion("INLA"))
)
valid_prior <- function(x) {
    is.character(x) && length(x) == 1L && !is.na(x) &&
        startsWith(x, "table:")
}
load_prior <- function(W) {
    if (!file.exists(prior_cache))
        fail("Prior cache is absent; run --action setup first")
    cache <- readRDS(prior_cache)
    if (!identical(cache$metadata, prior_metadata(W)) || !valid_prior(cache$prior))
        fail("Prior cache does not match graph, settings or INLA version: ", prior_cache)
    cache$prior
}
build_prior <- function(W) {
    if (file.exists(prior_cache)) return(invisible(load_prior(W)))
    with_lock(paste0(prior_cache, ".lock"), {
        if (file.exists(prior_cache)) {
            load_prior(W)
        } else {
            cat("Constructing graph-specific BYM2 phi prior...\n")
            t <- proc.time()[["elapsed"]]
            prior_fn <- getFromNamespace("inla.pc.bym.phi", "INLA")
            prior <- prior_fn(
                graph = W, u = settings$pc_u, alpha = settings$pc_alpha,
                scale.model = TRUE, adjust.for.con.comp = TRUE,
                return.as.table = TRUE
            )
            if (!valid_prior(prior)) fail("INLA returned an invalid PC prior table")
            seconds <- proc.time()[["elapsed"]] - t
            save_rds_atomic(list(metadata = prior_metadata(W), prior = prior,
                                 construction_seconds = seconds), prior_cache)
            cat("Prior constructed in", seconds, "seconds\n")
            prior
        }
    })
}

setup_run <- function() {
    with_lock(file.path(out, ".setup.lock"), {
        if (file.exists(config_path)) {
            config <- readRDS(config_path)
            if (!identical(config$settings, settings) ||
                !identical(config$inputs$gid, gids) ||
                !identical(config$inla_version, as.character(packageVersion("INLA"))))
                fail("Existing run is incompatible; use a fresh output directory")
            check_inputs(config, gids)
            if (args$mode != "stats") load_prior(config$graph)
            cat("Existing setup is compatible; nothing to do.\n")
        } else {
            # Do not bless legacy result files with a new configuration.
            if (length(list.files(out, pattern = "^(stats_|phi_)[0-9]+.*[.]csv$")))
                fail("Unconfigured per-gene results exist; use a fresh output directory")
            inputs <- snapshot(gids)
            d <- rstan::read_rdump(input_path(gids[1L]))
            validate_input(d)
            W <- make_graph(d)
            rm(d); gc(verbose = FALSE)
            if (args$mode != "stats") {
                if (Matrix::nnzero(W) == 0L) fail("Graph has no edges; phi is not identifiable")
                build_prior(W)
            }
            config <- list(settings = settings, inputs = inputs, graph = W,
                           inla_version = as.character(packageVersion("INLA")),
                           created = format(Sys.time(), tz = "UTC", usetz = TRUE))
            save_rds_atomic(config, config_path)
            cat("Setup complete for", length(gids), "genes.\n")
        }
    })
}

load_config <- function() {
    if (!file.exists(config_path)) fail("Run --action setup first")
    config <- readRDS(config_path)
    if (!identical(config$settings, settings))
        fail("Run settings do not match setup; use identical options or a fresh output directory")
    if (!all(gids %in% config$inputs$gid))
        fail("Requested GIDs are not in the setup panel")
    if (args$action == "aggregate" && !identical(gids, config$inputs$gid))
        fail("Aggregation requires the entire original setup panel")
    if (args$action == "fit" &&
        !identical(config$inla_version, as.character(packageVersion("INLA"))))
        fail("INLA version differs from setup")
    config
}

aggregate_sum <- function(x, g, n) {
    a <- rowsum(x, g, reorder = TRUE)
    z <- numeric(n)
    z[as.integer(rownames(a))] <- a[, 1]
    z
}
spatial_stats <- function(z, W) {
    ok <- is.finite(z)
    z <- z[ok]
    W <- W[ok, ok, drop = FALSE]
    e <- summary(W)
    n <- length(z)
    if (n < 2L || nrow(e) == 0L || var(z) == 0)
        return(c(moran = NA_real_, neighbor_cor = NA_real_, geary = NA_real_))
    x <- z - mean(z)
    den <- sum(x^2)
    sw <- sum(e$x)
    c(moran = n / sw * sum(e$x * x[e$i] * x[e$j]) / den,
      neighbor_cor = if (sd(z[e$i]) > 0 && sd(z[e$j]) > 0)
          cor(z[e$i], z[e$j]) else NA_real_,
      geary = (n - 1) / (2 * sw) * sum(e$x * (z[e$i] - z[e$j])^2) / den)
}

# The statistical formulation below mirrors the validated benchmark estimator.
# In the reduced likelihood, alpha denotes NB SIZE (inverse overdispersion).
prepare <- function(d, expected_graph) {
    validate_input(d)
    W <- make_graph(d)
    if (!identical(W, expected_graph)) fail("Gene graph differs from setup graph")
    y <- as.numeric(d$counts)
    s <- as.numeric(d$size_factors)
    r <- as.integer(d$region_list)
    R <- nrow(W)
    if (any(!is.finite(y) | y < 0) || any(!is.finite(s) | s <= 0))
        fail("Invalid count or size factor")
    cond <- rep(d$tissue_mapping, times = d$N_spots)
    D <- as.integer(d$D)
    key <- (as.double(cond) - 1) * max(D) + D
    g <- match(key, unique(key))
    ng <- max(g)
    rate <- aggregate_sum(y, g, ng) / aggregate_sum(s, g, ng)
    mu <- s * rate[g]
    den <- sum((y - mu)^2 - y)
    alpha <- if (den > 0) sum(mu^2) / den else 1e4
    alpha <- max(1e-4, min(1e4, alpha))
    Y <- aggregate_sum(y, r, R)
    M <- aggregate_sum(mu, r, R)
    V <- aggregate_sum(mu + mu^2 / alpha, r, R)
    valid <- M > 0 & V > 0 & is.finite(V)
    z <- v <- pearson <- rep(NA_real_, R)
    z[valid] <- (Y[valid] - M[valid]) / M[valid]
    v[valid] <- V[valid] / M[valid]^2
    pearson[valid] <- (Y[valid] - M[valid]) / sqrt(V[valid])
    list(z = z, v = v, pearson = pearson, W = W, M = M,
         alpha = alpha, N = length(y), R = R)
}

fit_phi <- function(p, fixed, prior) {
    valid <- is.finite(p$z) & is.finite(p$v) & p$v > 0 &
        p$M >= settings$min_expected
    if (sum(valid) < 10L) fail("Too few informative regions")
    z <- p$z
    z[!valid] <- NA_real_
    weights <- rep(1, p$R)
    weights[valid] <- 1 / p$v[valid]
    if (any(!is.finite(weights) | weights <= 0))
        fail("Invalid Gaussian observation precision")
    tau <- settings$precision
    W <- p$W
    h <- list(
        theta1 = if (fixed) list(initial = log(tau), fixed = TRUE) else
            list(initial = log(tau), fixed = FALSE, prior = "pc.prec",
                 param = c(1 / sqrt(tau), 0.5)),
        theta2 = list(prior = prior, param = numeric(0))
    )
    fml <- z ~ 0 + f(region_id, model = "bym2", graph = W, hyper = h,
                     scale.model = TRUE, adjust.for.con.comp = TRUE, compute = FALSE)
    t <- proc.time()[["elapsed"]]
    fit <- INLA::inla(
        fml, family = "gaussian",
        data = data.frame(z = z, region_id = seq_len(p$R)),
        scale = weights,
        control.family = list(hyper = list(prec = list(initial = 0, fixed = TRUE))),
        control.predictor = list(compute = FALSE),
        control.compute = list(dic = FALSE, waic = FALSE, cpo = FALSE, config = FALSE,
                               return.marginals = FALSE, return.marginals.predictor = FALSE),
        control.inla = list(int.strategy = "eb"),
        num.threads = args$threads, safe = settings$safe, verbose = args$verbose
    )
    seconds <- proc.time()[["elapsed"]] - t
    cat("INLA CPU usage breakdown:\n")
    print(fit$cpu.used)
    hs <- fit$summary.hyperpar
    idx <- grep("phi.*region_id", rownames(hs), ignore.case = TRUE)
    pi <- grep("precision.*region_id", rownames(hs), ignore.case = TRUE)
    if (length(idx) != 1L || (!fixed && length(pi) != 1L))
        fail("Unexpected hyperparameter summary")
    if (length(fit$mode$theta) != (if (fixed) 1L else 2L))
        fail("Unexpected internal theta dimension")
    phi <- unname(hs[idx, "mean"])
    if (!is_phi(phi)) fail("Posterior mean phi is not strictly between 0 and 1")
    phi_mode <- plogis(tail(fit$mode$theta, 1L))
    precision <- if (fixed) tau else unname(hs[pi, "mean"])
    if (!is.finite(phi_mode) || !is.finite(precision) || precision <= 0)
        fail("Invalid hyperparameter summary")
    data.frame(phi = phi, phi_mode = phi_mode, phi_sd = hs[idx, "sd"],
               phi_lo = hs[idx, "0.025quant"], phi_hi = hs[idx, "0.975quant"],
               precision = precision, n_regions_used = sum(valid), seconds = seconds,
               row.names = NULL)
}

reference_phi <- function(gid) {
    if (is.null(args$reference_dir) || !file.exists(reference_path(gid)))
        return(NA_real_)
    tryCatch({
        h <- readRDS(reference_path(gid))$hyper_summary
        i <- grep("phi.*region_id", rownames(h), ignore.case = TRUE)
        if (length(i) != 1L) fail("Phi reference not uniquely identified")
        unname(h[i, "mean"])
    }, error = function(e) {
        warning("GID ", gid, " reference: ", conditionMessage(e), call. = FALSE)
        NA_real_
    })
}

# A stable schema for both success and failure; no fabricated phi on failure.
empty_fit <- function() data.frame(
    phi = NA_real_, phi_mode = NA_real_, phi_sd = NA_real_,
    phi_lo = NA_real_, phi_hi = NA_real_, precision = NA_real_,
    n_regions_used = NA_integer_, seconds = NA_real_
)
empty_stats <- function() data.frame(
    N = NA_integer_, R = NA_integer_, alpha = NA_real_,
    n_informative = NA_integer_, fraction_expected_lt5 = NA_real_,
    moran_pearson = NA_real_, neighbor_pearson = NA_real_,
    geary_pearson = NA_real_, moran_lograte = NA_real_,
    neighbor_lograte = NA_real_, geary_lograte = NA_real_, prep_seconds = NA_real_
)
row_header <- function(gid, status, error = "", ref = NA_real_,
                       error_stage = "") data.frame(
    gid = gid, reference_phi = ref, status = status, error_message = error,
    error_stage = error_stage,
    requested_precision = settings$precision, estimator_version = ESTIMATOR_VERSION,
    threads = args$threads, script_md5 = script_checksum, stringsAsFactors = FALSE
)
read_row <- function(path, gid, method = NULL) {
    if (!file.exists(path)) return(NULL)
    tryCatch({
        a <- read.csv(path, stringsAsFactors = FALSE)
        required <- c("gid", "status", "error_message", "error_stage", "requested_precision",
                      "estimator_version", "reference_phi", "threads", "script_md5")
        if (!all(required %in% names(a)) || nrow(a) != 1L ||
            !isTRUE(a$gid == gid) || !isTRUE(a$estimator_version == ESTIMATOR_VERSION) ||
            !isTRUE(a$script_md5 == script_checksum) ||
            !isTRUE(all.equal(a$requested_precision, settings$precision)) ||
            !isTRUE(a$status %in% c("ok", "error"))) return(NULL)
        if (!is.null(method)) {
            if (!all(c("method", names(empty_fit()), "prep_seconds", "total_gene_seconds") %in% names(a)) ||
                !isTRUE(a$method == method)) return(NULL)
            if (a$status == "error" && !isTRUE(a$error_stage %in% c("preparation", "fit")))
                return(NULL)
            if (a$status == "ok" &&
                (!is_phi(a$phi) || !is.finite(a$precision) || a$precision <= 0 ||
                 (method == "fixed_precision" &&
                  !isTRUE(all.equal(a$precision, settings$precision))))) return(NULL)
        } else if (!all(names(empty_stats()) %in% names(a))) {
            return(NULL)
        } else if (a$status == "ok" && (!is.finite(a$N) || !is.finite(a$R) ||
                                        a$N <= 0 || a$R <= 0)) {
            return(NULL)
        }
        a
    }, error = function(e) NULL)
}
is_done <- function(path, gid, method = NULL) {
    a <- read_row(path, gid, method)
    !is.null(a) && identical(a$status, "ok")
}
gene_done <- function(gid) {
    is_done(stats_path(gid), gid) &&
        all(vapply(methods, function(m) is_done(fit_path(gid, m), gid, m), logical(1)))
}
fit_row <- function(gid, method, status, error, ref, value, prep_seconds,
                    error_stage = "") {
    cbind(row_header(gid, status, error, ref, error_stage),
          data.frame(method = method, prep_seconds = prep_seconds,
                     total_gene_seconds = prep_seconds + value$seconds), value)
}
record_preparation_error <- function(gid, message, ref, prep_seconds) {
    if (!is_done(stats_path(gid), gid))
        write_csv_atomic(cbind(row_header(gid, "error", message, ref, "preparation"),
                               empty_stats()), stats_path(gid))
    for (m in methods) if (!is_done(fit_path(gid, m), gid, m))
        write_csv_atomic(fit_row(gid, m, "error", message, ref, empty_fit(),
                                  prep_seconds, "preparation"), fit_path(gid, m))
}
run_gene <- function(gid, config, prior) {
    if (gene_done(gid)) {
        cat("Skipping completed gene", gid, "\n")
        return(TRUE)
    }
    with_lock(file.path(out, "locks", paste0("gid_", gid)), {
        # Check again after obtaining the lock.
        if (gene_done(gid)) {
            TRUE
        } else {
            cat("\nGene", gid, "\n")
            t <- proc.time()[["elapsed"]]
            ref <- NA_real_
            prep <- tryCatch({
                check_inputs(config, gid)
                ref <- reference_phi(gid)
                p <- prepare(rstan::read_rdump(input_path(gid)), config$graph)
                gc(verbose = FALSE)
                a <- spatial_stats(p$pearson, p$W)
                b <- spatial_stats(p$z, p$W)
                seconds <- proc.time()[["elapsed"]] - t
                stat <- data.frame(
                    N = p$N, R = p$R, alpha = p$alpha,
                    n_informative = sum(is.finite(p$z)),
                    fraction_expected_lt5 = mean(p$M < 5),
                    moran_pearson = a[1], neighbor_pearson = a[2], geary_pearson = a[3],
                    moran_lograte = b[1], neighbor_lograte = b[2], geary_lograte = b[3],
                    prep_seconds = seconds, row.names = NULL
                )
                write_csv_atomic(cbind(row_header(gid, "ok", ref = ref), stat),
                                 stats_path(gid))
                list(p = p, seconds = seconds)
            }, error = function(e) e)
            if (inherits(prep, "error")) {
                msg <- conditionMessage(prep)
                record_preparation_error(gid, msg, ref, proc.time()[["elapsed"]] - t)
                message("Preparation failed, GID ", gid, ": ", msg)
                FALSE
            } else {
                for (m in methods) {
                    if (is_done(fit_path(gid, m), gid, m)) next
                    started <- proc.time()[["elapsed"]]
                    val <- tryCatch(fit_phi(prep$p, m == "fixed_precision", prior),
                                    error = function(e) e)
                    if (inherits(val, "error")) {
                        msg <- conditionMessage(val)
                        val <- empty_fit()
                        val$seconds <- proc.time()[["elapsed"]] - started
                        row <- fit_row(gid, m, "error", msg, ref, val, prep$seconds, "fit")
                        message("Fit failed, GID ", gid, ": ", msg)
                    } else {
                        row <- fit_row(gid, m, "ok", "", ref, val, prep$seconds)
                    }
                    write_csv_atomic(row, fit_path(gid, m))
                    print(row)
                    rm(val, row); gc(verbose = FALSE)
                }
                gene_done(gid)
            }
        }
    })
}

run_worker <- function(config) {
    # Sort and round-robin the caller's panel deterministically. Using the
    # same panel in each shard ensures exactly one worker owns each gene.
    selected <- gids[(seq_along(gids) - 1L) %% args$shard_count == args$shard_index - 1L]
    if (!length(selected)) {
        cat("Empty shard; nothing to do.\n")
        return(0L)
    }
    check_inputs(config, selected)
    # An earlier aggregate may include fallbacks. Invalidate it before
    # retrying unfinished genes; regenerate it after all workers finish.
    ready_path <- file.path(out, "production_phi.csv")
    if (file.exists(ready_path) && any(!vapply(selected, gene_done, logical(1))) &&
        unlink(ready_path) != 0L)
        fail("Cannot invalidate stale production manifest")
    cache_t <- proc.time()[["elapsed"]]
    prior <- if (args$mode == "stats") NULL else load_prior(config$graph)
    cat("Prior cache load seconds:", proc.time()[["elapsed"]] - cache_t, "\n")
    dir.create(file.path(out, "locks"), showWarnings = FALSE)
    completed <- vapply(selected, function(gid) {
        ok <- tryCatch(run_gene(gid, config, prior), error = function(e) {
            message("GID ", gid, ": ", conditionMessage(e))
            FALSE
        })
        gc(verbose = FALSE)
        ok
    }, logical(1))
    cat("Shard completed:", sum(completed), "/", length(selected), "\n")
    # Partial success still yields valid rows but exits nonzero to enable
    # scheduler retry/monitoring. Re-running skips successful genes.
    if (all(completed)) 0L else 1L
}

aggregate_run <- function(config) {
    with_lock(file.path(out, ".aggregate.lock"), {
        check_inputs(config, gids)
        locks <- file.path(out, "locks")
        if (dir.exists(locks) && length(list.files(locks, all.files = TRUE, no.. = TRUE)))
            fail("Worker locks exist; wait for workers or inspect stale locks before aggregating")

        # Incomplete/malformed files become explicit 'missing' rows. Never use
        # fallback on missing jobs or preparation failures: a gene must have an actual failed fit.
        stats <- lapply(gids, function(gid) {
            a <- read_row(stats_path(gid), gid)
            if (!is.null(a)) return(a)
            cbind(row_header(gid, "missing", "No valid stats row"), empty_stats())
        })
        stat_df <- do.call(rbind, stats)
        write_csv_atomic(stat_df, file.path(out, "regional_statistics.csv"))
        completion <- data.frame(gid = gids, stats_status = stat_df$status,
                                 stringsAsFactors = FALSE)
        if (length(methods)) {
            fits <- lapply(gids, function(gid) lapply(methods, function(m) {
                a <- read_row(fit_path(gid, m), gid, m)
                if (!is.null(a)) return(a)
                fit_row(gid, m, "missing", "No valid fit row", NA_real_,
                        empty_fit(), NA_real_)
            }))
            fit_df <- do.call(rbind, lapply(fits, function(rows) do.call(rbind, rows)))
            write_csv_atomic(fit_df, file.path(out, "phi_estimates.csv"))
            for (m in methods) {
                rows <- fit_df[fit_df$method == m, , drop = FALSE]
                completion[[paste0(m, "_status")]] <- rows$status[match(gids, rows$gid)]
            }
            fixed <- fit_df[fit_df$method == "fixed_precision", , drop = FALSE]
            fixed <- fixed[match(gids, fixed$gid), , drop = FALSE]
            manifest <- data.frame(
                gid = gids,
                phi = ifelse(fixed$status == "ok", fixed$phi, NA_real_),
                phi_estimated = ifelse(fixed$status == "ok", fixed$phi, NA_real_),
                phi_source = ifelse(fixed$status == "ok", "estimated", "unavailable"),
                estimator_status = fixed$status, error_message = fixed$error_message,
                error_stage = fixed$error_stage,
                precision = settings$precision, estimator_version = ESTIMATOR_VERSION,
                script_md5 = script_checksum, stringsAsFactors = FALSE
            )
            if (!is.null(args$fallback_phi)) {
                failed <- fixed$status == "error" & fixed$error_stage %in% "fit"
                manifest$phi[failed] <- args$fallback_phi
                manifest$phi_source[failed] <- "fallback"
            }
            usable <- vapply(manifest$phi, is_phi, logical(1))
            completion$production_usable <- usable
            # Always publish a complete audit manifest, including NAs.
            # Only publish the production-ready manifest if every gene is usable.
            write_csv_atomic(manifest, file.path(out, "phi_manifest_audit.csv"))
            ready_path <- file.path(out, "production_phi.csv")
            if (all(usable)) {
                write_csv_atomic(manifest, ready_path)
            } else if (file.exists(ready_path)) {
                # Invalidate a previously exported manifest if settings/fallback
                # no longer yield a complete panel.
                if (unlink(ready_path) != 0L) fail("Cannot remove stale production manifest")
            }
            completion$completed <- completion$stats_status == "ok" &
                apply(completion[, paste0(methods, "_status"), drop = FALSE] == "ok",
                      1L, all)
            cat("Usable production phi:", sum(usable), "/", length(gids), "\n")
            # For all-mode, a missing/failed free-precision validation fit is also
            # flagged even when the fixed-precision production manifest is usable.
            all_ok <- all(usable) &&
                (args$mode != "all" || all(completion$free_precision_status == "ok"))
        } else {
            completion$completed <- completion$stats_status == "ok"
            all_ok <- all(completion$completed)
        }
        write_csv_atomic(completion, file.path(out, "completion_status.csv"))
        cat("Successful requested fits:", sum(completion$completed), "/", length(gids), "\n")
        if (all_ok) 0L else 1L
    })
}

if (args$action == "setup") {
    setup_run()
    quit(save = "no", status = 0L)
}
config <- load_config()
status <- if (args$action == "fit") run_worker(config) else aggregate_run(config)
quit(save = "no", status = status)
