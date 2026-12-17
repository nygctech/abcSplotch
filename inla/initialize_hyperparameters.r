
# initialize_hyperparameters.r

# ============================================================
# Construct expression groups for NB initialization
# ============================================================

make_nb_groups <- function(
    rdat,
    grouping = c(
        "tissue_celltype",
        "condition_celltype",
        "celltype",
        "global"
    )
) {
    grouping <- match.arg(grouping)

    N <- length(rdat$counts)

    if (grouping == "global") {
        return(rep.int(1L, N))
    }

    D <- as.integer(rdat$D)

    stopifnot(
        length(D) == N,
        !anyNA(D),
        all(D > 0L),
        sum(rdat$N_spots) == N
    )

    if (grouping == "celltype") {
        return(D)
    }

    if (grouping == "tissue_celltype") {

        # Each tissue is assigned its own expression rate
        # for each observed annotation.
        sample_id <- rep(
            seq_along(rdat$N_spots),
            times = rdat$N_spots
        )

    } else {

        # tissue_mapping refers to the deepest hierarchy.
        sample_id <- rep(
            rdat$tissue_mapping,
            times = rdat$N_spots
        )
    }

    stopifnot(
        length(sample_id) == N,
        !anyNA(sample_id),
        all(sample_id > 0L)
    )

    # Encode sample/condition x annotation combinations.
    groups <- (as.double(sample_id) - 1) * max(D) + D

    return(groups)
}


# ============================================================
# Estimate negative binomial size
#
# Parameterization:
# Var(Y | mu) = mu + mu^2 / size
# ============================================================

estimate_nb_size <- function(
    counts,
    size_factors,
    groups = NULL,
    method = c("moments", "mle"),
    min_size = 1e-4,
    max_size = 1e4,
    default_size = 10,
    max_mle_cells = 200000L
) {
    method <- match.arg(method)

    N <- length(counts)

    stopifnot(
        N > 0L,
        length(size_factors) == N,
        all(is.finite(counts)),
        all(counts >= 0),
        all(is.finite(size_factors)),
        all(size_factors > 0),
        min_size > 0,
        max_size > min_size,
        default_size >= min_size,
        default_size <= max_size,
        max_mle_cells > 0
    )

    if (!any(counts > 0)) {
        return(list(
            size = default_size,
            log_size = log(default_size),
            size_moments = NA_real_,
            size_mle = NA_real_,
            n_groups = NA_integer_,
            status = "all_zero"
        ))
    }

    # Remap groups to consecutive integer indices.
    if (is.null(groups)) {
        groups <- rep.int(1L, N)
    } else {
        stopifnot(
            length(groups) == N,
            !anyNA(groups)
        )

        groups <- match(groups, unique(groups))
    }

    # Group-specific Poisson MLE of normalized expression.
    group_counts <- rowsum(
        counts,
        groups,
        reorder = TRUE
    )[, 1L]

    group_exposure <- rowsum(
        size_factors,
        groups,
        reorder = TRUE
    )[, 1L]

    group_rates <- group_counts / group_exposure

    # Expected observation-level counts.
    mu <- size_factors * group_rates[groups]

    # Method-of-moments estimator.
    numerator <- sum(mu^2)
    denominator <- sum((counts - mu)^2 - counts)

    status <- "ok"

    if (!is.finite(numerator) ||
        !is.finite(denominator) ||
        numerator <= 0) {

        size_moments <- default_size
        status <- "fallback"

    } else if (denominator <= 0) {

        # No detectable excess variance over Poisson.
        size_moments <- max_size
        status <- "poisson_boundary"

    } else {

        size_moments <- numerator / denominator
    }

    size_moments <- max(
        min_size,
        min(max_size, size_moments)
    )

    size <- size_moments
    size_mle <- NA_real_

    # Optional conditional likelihood refinement.
    if (method == "mle") {

        idx <- if (N > max_mle_cells) {
            sample.int(N, max_mle_cells)
        } else {
            seq_len(N)
        }

        y_sub <- counts[idx]
        mu_sub <- mu[idx]

        objective <- function(log_size) {

            -sum(dnbinom(
                y_sub,
                mu = mu_sub,
                size = exp(log_size),
                log = TRUE
            ))
        }

        opt <- tryCatch(
            optimize(
                objective,
                interval = log(c(min_size, max_size)),
                tol = 1e-3
            ),
            error = function(e) NULL
        )

        if (!is.null(opt) &&
            is.finite(opt$objective)) {

            size_mle <- exp(opt$minimum)
            size <- size_mle
            status <- "ok_mle"

        } else {

            status <- "mle_fallback"
        }
    }

    return(list(
        size = size,
        log_size = log(size),
        size_moments = size_moments,
        size_mle = size_mle,
        n_groups = length(group_rates),
        status = status
    ))
}

estimate_nb_size_global <- function(
    counts,
    size_factors,
    min_size = 1e-4,
    max_size = 1e4,
    default_size = 10
) {
    if (!any(counts > 0)) {
        return(default_size)
    }

    lambda <- sum(counts) / sum(size_factors)

    mu <- size_factors * lambda

    numerator <- sum(mu^2)
    denominator <- sum((counts - mu)^2 - counts)

    if (!is.finite(numerator) ||
        !is.finite(denominator) ||
        numerator <= 0) {

        return(default_size)
    }

    if (denominator <= 0) {
        return(max_size)
    }

    size <- numerator / denominator

    return(max(min_size, min(max_size, size)))
}


# ============================================================
# Main hyperparameter initialization wrapper
# ============================================================

initialize_hyperparameters <- function(
    rdat,
    nb_method = c("moments", "mle"),
    nb_grouping = c(
        "tissue_celltype",
        "condition_celltype",
        "celltype",
        "global"
    ),
    verbose = TRUE
) {
    nb_method <- match.arg(nb_method)
    nb_grouping <- match.arg(nb_grouping)

    start_time <- proc.time()[["elapsed"]]

    groups <- make_nb_groups(
        rdat = rdat,
        grouping = nb_grouping
    )

    nb <- estimate_nb_size(
        counts = rdat$counts,
        size_factors = rdat$size_factors,
        groups = groups,
        method = nb_method
    )

    elapsed <- proc.time()[["elapsed"]] - start_time

    if (verbose) {
        cat("\nHyperparameter initialization:\n")
        cat("  NB method:", nb_method, "\n")
        cat("  NB grouping:", nb_grouping, "\n")
        cat("  Number of groups:", nb$n_groups, "\n")
        cat("  NB size (moments):", nb$size_moments, "\n")
        cat("  NB size (MLE):", nb$size_mle, "\n")
        cat("  Selected NB size:", nb$size, "\n")
        cat("  Internal log(size):", nb$log_size, "\n")
        cat("  Status:", nb$status, "\n")
        cat("  Elapsed seconds:", elapsed, "\n\n")
    }

    return(list(
        nb = nb,
        nb_method = nb_method,
        nb_grouping = nb_grouping,
        elapsed_seconds = elapsed
    ))
}

initialize_from_theta <- function(
    env_var = "ABCS_INIT_THETA",
    verbose = TRUE,
    fixed_env_var = "ABCS_FIX_THETA"
) {
    theta_str <- trimws(Sys.getenv(env_var, unset = ""))

    fixed_str <- tolower(trimws(
        Sys.getenv(fixed_env_var, unset = "false")
    ))

    if (!fixed_str %in% c("true", "false")) {
        stop(fixed_env_var, " must be 'true' or 'false'")
    }

    fixed <- identical(fixed_str, "true")

    if (!nzchar(theta_str)) {
        if (fixed) {
            stop(fixed_env_var, " requires ", env_var)
        }

        return(NULL)
    }

    theta <- suppressWarnings(as.numeric(
        strsplit(theta_str, ",", fixed = TRUE)[[1]]
    ))

    if (length(theta) == 0L || any(!is.finite(theta))) {
        stop("Invalid hyperparameter vector in ", env_var)
    }

    if (verbose) {
        cat("\nExplicit hyperparameter configuration:\n")
        cat("  Source:", env_var, "\n")
        cat("  Number of hyperparameters:", length(theta), "\n")
        cat("  Internal theta:", theta, "\n")
        cat("  Fixed:", fixed, "\n")
        cat("  Restart optimization:", !fixed, "\n\n")
    }

    return(list(
        theta = theta,
        restart = !fixed,
        fixed = fixed
    ))
}
