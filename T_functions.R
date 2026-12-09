# =============================================================================
# Number of clusters in a bgms SBM fit: occupied clusters (T) instead of
# mixture components (K)
# =============================================================================
#
# WHAT THIS SCRIPT DOES
#   bgms reports "posterior_num_blocks", and Bayes factors for clustering are
#   usually computed from it. That quantity is the number of mixture
#   COMPONENTS (K) in the prior, not the number of clusters the variables
#   actually fall into (T). The data only inform T; K adds uncertainty that
#   comes from the prior alone, shifts the count toward more clusters, and
#   caps the evidence for fewer clusters.
#
#   This script recomputes the cluster-count probabilities and the Bayes
#   factors for T from the cluster allocations stored in your fitted model.
#   Nothing is refitted. The old K-based values are shown next to the new ones
#   for comparison.
#
# HOW TO USE
#   source("occupied_cluster_summary.R")
#   fit <- readRDS("my_fit.rds")            # your bgm() result, if saved
#
#   res <- occupied_cluster_summary(fit)    # prints probabilities and the BF
#                                           # for "more than one cluster"
#   bf_num_clusters(res, 2, 3)              # BF for 2 clusters vs 3 clusters
#
#   Several models at once:
#   results <- lapply(list(model_a = fit_a, model_b = fit_b),
#                     occupied_cluster_summary)
#
#   Numbers for your own tables:
#   res$table               # prior and posterior probability of each count
#   res$bf_clustering       # BF for more than one cluster vs one (new, T)
#   res$bf_clustering_old   # the same BF computed on K (old)
#
# WORKS WITH
#   Fits from bgm() (bgms 0.1.6.0 or later, including 0.2.0.0) and from
#   easybgm(). The prior settings (lambda, dirichlet_alpha) are read from the
#   fit; bgms uses a shifted Poisson prior, K - 1 ~ Poisson(lambda). Needs only
#   base R plus the bgms package (to read the fitted object).
#
# READING THE BAYES FACTORS
#   BF > 1 favours the first hypothesis, BF < 1 the second. The "old" values
#   should match easybgm 0.5.1's clusterBayesfactor(); numbers computed
#   earlier with a different formula or bgms version may differ slightly.
# =============================================================================


# ---- Main function ----------------------------------------------------------

occupied_cluster_summary <- function(fit) {
  info <- read_sbm_fit(fit)
  p <- info$p
  
  # Prior on the number of components K used by bgms: K - 1 ~ Poisson(lambda).
  k <- seq_len(2000L)
  log_pk <- stats::dpois(k - 1, info$lambda, log = TRUE)
  
  # P(K = k | T = t) and the prior P(T = t).
  k_given_t <- prob_k_given_t(p, info$eta, log_pk)
  prior_t <- prior_num_clusters(p, info$eta, log_pk)
  
  # Posterior P(T = t | data): share of draws with t distinct cluster labels.
  if (!is.null(info$alloc)) {
    t_by_chain <- lapply(info$alloc, function(a) {
      apply(a, 1, function(z) length(unique(z)))
    })
    t_draws <- unlist(t_by_chain)
    post_t <- tabulate(t_draws, nbins = p) / length(t_draws)
    n_draws <- length(t_draws)
    p1_by_chain <- vapply(t_by_chain, function(x) mean(x == 1), numeric(1))
  } else {
    post_t <- recover_t_from_k_table(info$k_table, k_given_t)
    n_draws <- NA_integer_
    p1_by_chain <- NULL
  }
  
  # Old quantities on K, for comparison.
  post_k <- as.vector(k_given_t %*% post_t)
  prior_k <- exp(log_pk)
  
  # BF for more than one cluster (T > 1) vs one cluster (T = 1).
  bf_new <- odds_ratio_bf(1 - post_t[1], post_t[1], 1 - prior_t[1], prior_t[1],
                          n_draws)
  bf_old <- odds_ratio_bf(1 - post_k[1], post_k[1], 1 - prior_k[1], prior_k[1],
                          NA_integer_)
  
  res <- list(
    table = data.frame(clusters = seq_len(p), prior = prior_t,
                       posterior = post_t,
                       posterior_old_K = post_k[seq_len(p)]),
    bf_clustering = bf_new$bf,
    bf_clustering_bound = bf_new$bound,
    bf_clustering_old = bf_old$bf,
    n_draws = n_draws,
    n_chains = if (is.null(info$alloc)) NA_integer_ else length(info$alloc),
    p_one_cluster_by_chain = p1_by_chain,
    prior_k = prior_k,
    post_k = post_k,
    lambda = info$lambda,
    eta = info$eta,
    version = info$version
  )
  class(res) <- "occupied_cluster_summary"
  print(res)
  invisible(res)
}


# ---- Point hypotheses: t1 clusters vs t2 clusters ----------------------------

bf_num_clusters <- function(res, t1, t2) {
  p <- nrow(res$table)
  if (!all(c(t1, t2) %in% seq_len(p))) {
    stop("t1 and t2 must be whole numbers between 1 and ", p, ".",
         call. = FALSE)
  }
  post <- res$table$posterior
  prior <- res$table$prior
  new <- odds_ratio_bf(post[t1], post[t2], prior[t1], prior[t2], res$n_draws)
  old <- odds_ratio_bf(res$post_k[t1], res$post_k[t2],
                       res$prior_k[t1], res$prior_k[t2], NA_integer_)
  name_1 <- cluster_label(t1)
  name_2 <- cluster_label(t2)
  cat(sprintf("Bayes factor for %s vs %s: %s\n", name_1, name_2,
              format_bf(new, name_1, name_2)))
  cat(sprintf("  (old, based on components K: %s)\n",
              format_bf(old, name_1, name_2)))
  invisible(new$bf)
}


# ---- Printing ----------------------------------------------------------------

print.occupied_cluster_summary <- function(x, ...) {
  tab <- x$table
  show <- tab$prior > 1e-4 | tab$posterior > 0
  show[seq_len(min(4L, nrow(tab)))] <- TRUE
  out <- data.frame(
    Clusters = tab$clusters,
    Prior = sprintf("%.3f", tab$prior),
    Posterior = sprintf("%.3f", tab$posterior),
    `Old (K)` = sprintf("%.3f", tab$posterior_old_K),
    check.names = FALSE
  )[show, ]
  
  cat("\nNumber of clusters (occupied clusters among the",
      nrow(tab), "variables)\n")
  cat(sprintf("Prior: K - 1 ~ Poisson(%g), Dirichlet alpha = %g%s\n",
              x$lambda, x$eta,
              if (is.na(x$version)) "" else paste0(" (bgms ", x$version, ")")))
  if (!is.na(x$n_draws)) {
    cat(sprintf("Based on %d posterior draws from %d chain(s)\n\n",
                x$n_draws, x$n_chains))
  } else {
    cat("Recovered from the reported K table (no saved allocations)\n\n")
  }
  print(out, row.names = FALSE)
  
  new <- list(bf = x$bf_clustering, bound = x$bf_clustering_bound)
  old <- list(bf = x$bf_clustering_old, bound = NA_real_)
  more <- "more than one cluster"
  cat("\nBayes factor for more than one cluster vs one cluster:\n")
  cat("  New (occupied clusters T):", format_bf(new, more, "1 cluster"), "\n")
  cat("  Old (components K):       ", format_bf(old, more, "1 cluster"), "\n")
  cat("\nFor specific numbers of clusters, e.g. 2 vs 3:",
      "bf_num_clusters(res, 2, 3)\n")
  
  p1 <- x$p_one_cluster_by_chain
  if (!is.null(p1) && length(p1) > 1 && diff(range(p1)) > 0.1) {
    cat(sprintf(paste0(
      "\nNOTE: the chains disagree about the probability of one cluster ",
      "(%.2f to %.2f).\nThe Bayes factor is not stable; refit with more ",
      "iterations before reporting it.\n"
    ), min(p1), max(p1)))
  }
  invisible(x)
}


# ---- Helpers -----------------------------------------------------------------

# Read what is needed from a bgms or easybgm fit.
read_sbm_fit <- function(fit) {
  if (inherits(fit, "S7_object") &&
      !requireNamespace("bgms", quietly = TRUE)) {
    stop("Install the bgms package to read this fit.", call. = FALSE)
  }
  if (inherits(fit, "easybgm")) {
    args <- fit$fit_arguments
    bgms_fit <- fit$packagefit
    alloc <- if (!is.null(bgms_fit)) bgms_fit$raw_samples$allocations
    k_table <- fit$sbm$posterior_num_blocks
    version <- args$version
    if (is.null(version) && !is.null(bgms_fit)) {
      version <- bgms_fit$arguments$version
    }
  } else if (inherits(fit, "bgms")) {
    args <- fit$arguments
    alloc <- fit$raw_samples$allocations
    k_table <- fit$posterior_num_blocks
    version <- args$version
  } else {
    stop("`fit` must be the result of bgm() or easybgm().", call. = FALSE)
  }
  if (!identical(args$edge_prior, "Stochastic-Block")) {
    stop("This fit does not use the stochastic block prior (sbm_prior()).",
         call. = FALSE)
  }
  if (is.null(alloc) && is.null(k_table)) {
    stop("No cluster allocations found in this fit.", call. = FALSE)
  }
  if (!is.null(version) &&
      utils::compareVersion(as.character(version), "0.1.6.0") < 0) {
    stop("This fit was made with bgms ", version, ", which used a different ",
         "prior on the number of clusters. Refit with bgms 0.1.6.0 or later.",
         call. = FALSE)
  }
  if (!is.null(alloc) && is.matrix(alloc)) alloc <- list(alloc)
  p <- if (!is.null(alloc)) ncol(alloc[[1]]) else nrow(as.matrix(k_table))
  list(
    alloc = alloc,
    k_table = if (is.null(k_table)) NULL else as.matrix(k_table)[, 1],
    p = p,
    lambda = if (is.null(args$lambda)) 1 else args$lambda,
    eta = if (is.null(args$dirichlet_alpha)) 1 else args$dirichlet_alpha,
    version = if (is.null(version)) NA_character_ else as.character(version)
  )
}

# P(K = k | T = t) for k = 1..length(log_pk) (rows) and t = 1..p (columns):
# proportional to P(K = k) * k! / (k - t)! / (k eta)^(p).
prob_k_given_t <- function(p, eta, log_pk) {
  k <- seq_along(log_pk)
  log_rising <- lgamma(k * eta + p) - lgamma(k * eta)
  sapply(seq_len(p), function(t) {
    lw <- log_pk + lgamma(k + 1) - lgamma(pmax(k - t + 1, 1)) - log_rising
    lw[k < t] <- -Inf
    exp(lw - max(lw)) / sum(exp(lw - max(lw)))
  })
}

# Prior P(T = t), t = 1..p:
# sum_k P(K = k) * k! / (k - t)! * S_eta(p, t) / (k eta)^(p), where S_eta are
# generalized Stirling numbers:
# S(n + 1, t) = (n + t eta) S(n, t) + eta S(n, t - 1).
prior_num_clusters <- function(p, eta, log_pk) {
  log_s <- c(log(eta), rep(-Inf, p - 1))
  if (p > 1) {
    for (n in 1:(p - 1)) {
      new <- rep(-Inf, p)
      for (t in 1:(n + 1)) {
        a <- if (t <= n) log_s[t] + log(n + t * eta) else -Inf
        b <- if (t > 1) log_s[t - 1] + log(eta) else -Inf
        m <- max(a, b)
        new[t] <- m + log(exp(a - m) + exp(b - m))
      }
      log_s <- new
    }
  }
  k <- seq_along(log_pk)
  log_rising <- lgamma(k * eta + p) - lgamma(k * eta)
  prior <- vapply(seq_len(p), function(t) {
    keep <- k >= t
    x <- log_pk[keep] + lgamma(k[keep] + 1) - lgamma(k[keep] - t + 1) +
      log_s[t] - log_rising[keep]
    m <- max(x)
    exp(m + log(sum(exp(x - m))))
  }, numeric(1))
  prior / sum(prior)
}

# Without saved allocations (easybgm with save = FALSE): bgms reports
# P(K = k | data) restricted to k <= p, a triangular linear map of
# P(T = t | data), which forwardsolve() inverts.
recover_t_from_k_table <- function(k_table, k_given_t) {
  p <- length(k_table)
  q <- k_given_t[seq_len(p), , drop = FALSE]
  q <- sweep(q, 2, colSums(q), "/")
  post <- forwardsolve(q, k_table)
  if (min(post) < -1e-6) {
    warning("The probabilities could not be recovered accurately; refit with ",
            "easybgm(..., save = TRUE).", call. = FALSE)
  }
  post <- pmax(post, 0)
  post / sum(post)
}

# BF = (posterior a / posterior b) / (prior a / prior b). When one posterior
# probability is 0 (never sampled), return Inf or 0 with a bound based on the
# number of draws (rule of three).
odds_ratio_bf <- function(post_a, post_b, prior_a, prior_b, n_draws) {
  prior_ratio <- prior_a / prior_b
  smallest <- if (is.na(n_draws)) NA_real_ else 3 / n_draws
  if (post_a == 0 && post_b == 0) {
    return(list(bf = NA_real_, bound = NA_real_))
  }
  if (post_b == 0) {
    return(list(bf = Inf, bound = (post_a / smallest) / prior_ratio))
  }
  if (post_a == 0) {
    return(list(bf = 0, bound = (smallest / post_b) / prior_ratio))
  }
  list(bf = (post_a / post_b) / prior_ratio, bound = NA_real_)
}

# Text for a Bayes factor of hypothesis a vs hypothesis b.
format_bf <- function(x, name_a, name_b) {
  if (is.na(x$bf)) {
    return(paste("not available: no draws with", name_a, "or", name_b))
  }
  if (is.infinite(x$bf)) {
    if (is.na(x$bound)) return("too large to estimate")
    return(sprintf("> %s (no draws with %s; run longer for an exact value)",
                   signif(x$bound, 3), name_b))
  }
  if (x$bf == 0) {
    if (is.na(x$bound)) return("too small to estimate")
    return(sprintf("< %s (no draws with %s; run longer for an exact value)",
                   signif(x$bound, 3), name_a))
  }
  sprintf("%s  (inverse: %s)", signif(x$bf, 3), signif(1 / x$bf, 3))
}

cluster_label <- function(t) if (t == 1) "1 cluster" else paste(t, "clusters")
