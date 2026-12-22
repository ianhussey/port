#' Simulate realistic published correlation matrices (clustered constructs)
#'
#' `gen_clustered()` draws one correlation matrix of the kind reported in
#' published research: variables that measure a few correlated constructs,
#' with moderate and varying loadings, some reverse-keyed variables, and
#' optionally sampling error. The defaults were calibrated against the
#' MetaBUS corpus of published correlation tables: only the tables that
#' [check_corr_psd()] finds consistent with rounding were used, and only a
#' training set of 70% of the articles; the other 30% were held out of all
#' tuning. The calibration is documented in
#' `simulations/00_dgp_justification.qmd` in the package's source
#' repository.
#'
#' @details
#' The data-generating process for one table, with \eqn{p} variables:
#'
#' 1. **Table-level draws.** The table's construct-correlation level and
#'    mean loading are drawn on the logit scale:
#'    \eqn{\mathrm{logit}(\rho_j) \sim N(\mathrm{logit}(\rho), s_\rho)} and
#'    \eqn{\mathrm{logit}(\mu_j) \sim N(\mathrm{logit}(\mu), s_\mu)};
#'    \eqn{\mu_j} is kept within \[.02, .98\]. Setting `s_rho = 0` and
#'    `s_mu = 0` gives the same levels for every table.
#' 2. **Constructs.** The number of constructs is
#'    \eqn{K = 1 + \mathrm{Binomial}(p - 1, 1/m)}, and each variable is
#'    assigned to one of them at random.
#' 3. **Loadings.** \eqn{|\lambda_i| \sim \mathrm{Beta}(\mu_j\phi,
#'    (1 - \mu_j)\phi)}, capped at .99; each variable is reverse-keyed
#'    (its loading made negative) with probability `pi_rev`.
#' 4. **Construct correlations.** \eqn{\Phi = \rho_j J +
#'    (1 - \rho_j) R_{onion}(K, \eta = 1)}, where every element of \eqn{J} is
#'    1 and \eqn{R_{onion}} is drawn by [gen_onion()]. Because the onion's
#'    correlations are centered on 0, \eqn{\rho_j} is the table's expected
#'    construct correlation; the lower it is, the more the construct
#'    correlations vary around it.
#' 5. **Population matrix.** \eqn{R = \Lambda\Phi\Lambda' +
#'    \mathrm{diag}(1 - \lambda^2)}, which is positive definite by
#'    construction.
#' 6. **Sampling error (optional).** With a sample size `n`, the returned
#'    matrix is the correlation matrix of a Wishart draw with \eqn{n - 1}
#'    degrees of freedom and scale \eqn{R}.
#'
#' **Tables with a given mean correlation.** Researchers often know the
#' typical correlation in their field (the use case of Waller's `Ravgr()`,
#' 2025). With `mean_r`, `gen_clustered()` draws from the same generator
#' *conditional on* the population matrix having that mean off-diagonal
#' correlation, which it hits exactly. Only the level is fixed: the spread of
#' the correlations, the share of negative ones, the clustering and the
#' eigenvalues follow the generator's own relationship with the mean, which is
#' what makes them realistic. Sampling error (`n`) is added afterwards, so the
#' returned matrix's mean differs from `mean_r` by sampling error.
#'
#' The conditioning works on the two table-level levels: the population mean
#' r is linear in \eqn{\rho_j} and a smooth function of \eqn{\mu_j}. The
#' other draws (constructs, membership, loading quantiles, reverse keying and
#' the onion component) are drawn as usual for a batch of candidate tables;
#' for each, the prior density of the levels on the curve where the mean
#' equals `mean_r` is integrated numerically, and one candidate is chosen with
#' probability proportional to it (sampling-importance-resampling) and its
#' levels drawn from that curve. Candidates are added until the weights'
#' effective sample size reaches 10, or `max_tries` candidates have been
#' drawn. Checked against brute-force rejection sampling, the conditional
#' distributions agree.
#'
#' A `mean_r` that the generator rarely produces for tables of `p` variables
#' (for example a mean of .30 or of 0 in a table of 40) is reached through
#' unusual tables: few constructs, high loadings or extreme construct
#' correlations. Such tables are outside the region the generator was
#' calibrated on. A warning says so when the target is outside the central 98% of
#' the population mean r of the generator's own tables
#' with `p` variables (returned as `percentile`; computed once per session
#' from 2,000 draws, without changing the random number stream). Targets that
#' would need levels more than 8 SD from their calibrated centers are an
#' error. The draws use the random number stream differently from the
#' unconditional generator, so `mean_r` does not pick out a subset of the
#' tables the same seed gives without it.
#'
#' `gen_clustered_high_loadings()` is the same generator with loadings
#' around .83 (`mu = .83`, `phi = 7.2`): tables of highly reliable, closely
#' related measures, a stress test for tests of positive semidefiniteness.
#'
#' `gen_clustered_composite()` draws \eqn{p - 1} variables with
#' `gen_clustered()` and sampling error, and appends one composite: the sum
#' of 2 to 5 of them (a total score reported next to its subscales). The
#' composite's correlations are computed exactly from the sample covariance
#' matrix, so the returned matrix is singular (its smallest eigenvalue is 0
#' up to floating-point error).
#'
#' **Reproducibility.** With `seed = NULL` the functions draw from the
#' current random number stream and leave it as they found it apart from
#' their own draws, so a simulation seeded once with [set.seed()] gets the
#' same matrices as before these arguments existed. A number for `seed`
#' calls `set.seed(seed)` first, as Waller's generators in the fungible
#' package do; note that this resets the global stream. With
#' `details = TRUE` the state of the stream at entry is returned as
#' `rng_state`: assigning it to `.Random.seed` in the global environment and
#' repeating the call with the same arguments reproduces the draw, also
#' when no seed was given.
#'
#' @param p Number of variables (at least 1; at least 3 for
#'   `gen_clustered_composite()`).
#' @param m Construct-size parameter: \eqn{K = 1 + \mathrm{Binomial}(p - 1,
#'   1/m)}, so the expected number of variables per construct grows with
#'   \eqn{p} towards `m`.
#' @param mu,phi Mean and precision of the Beta distribution of absolute
#'   loadings (`mu` is the across-table mean of the table-level mean loading
#'   \eqn{\mu_j}).
#' @param pi_rev Probability that a variable is reverse-keyed.
#' @param rho Across-table typical construct correlation (the table-level
#'   \eqn{\rho_j} is centered on it on the logit scale).
#' @param s_rho,s_mu Between-table standard deviations, on the logit scale,
#'   of \eqn{\rho_j} and \eqn{\mu_j}.
#' @param n Sample size. `NULL` (the default, except for
#'   `gen_clustered_composite()`) returns the population matrix;
#'   `gen_clustered_composite()` needs a sample, because its composite is
#'   built from a sample covariance matrix, and defaults to `"metabus"`; `"metabus"` draws \eqn{n} from a log-normal with
#'   median 200 and SD of \eqn{\log n} = .88, matching the MetaBUS
#'   quartiles; a number uses that \eqn{n}. \eqn{n} is raised to \eqn{p + 10}
#'   if smaller, with a warning if you supplied it.
#' @param mean_r `NULL` (default) or a target mean of the off-diagonal
#'   correlations of the population matrix, between -1 and 1 (see Details).
#'   Needs `p` of at least 2.
#' @param max_tries With `mean_r`, the largest number of candidate tables to
#'   draw (see Details).
#' @param seed `NULL` (default) to use the current random number stream, or
#'   a number passed to [set.seed()] before drawing.
#' @param details `FALSE` (default) returns the correlation matrix only.
#'   `TRUE` returns a list with the matrix and everything needed to describe
#'   or reproduce it (see Value).
#' @param ... For `gen_clustered_high_loadings()` and
#'   `gen_clustered_composite()`, further arguments passed to
#'   `gen_clustered()`: its parameters (such as `mu` or `mean_r`), and for
#'   `gen_clustered_high_loadings()` also `seed` and `details`.
#'
#' @return With `details = FALSE`, a \eqn{p \times p} correlation matrix.
#'   With `details = TRUE`, a list of class `corr_draw` (see
#'   [print.corr_draw()]; as Waller's generators in the fungible package
#'   return the structure) with elements, besides `generator`,
#'   \describe{
#'     \item{`R`}{The returned correlation matrix (sampled if `n` was given).}
#'     \item{`R_pop`}{The population matrix \eqn{\Lambda\Phi\Lambda'} with
#'       unit diagonal.}
#'     \item{`n`}{The sample size used, or `NULL` for a population matrix.}
#'     \item{`seed`}{The `seed` argument (`NULL` if none was given).}
#'     \item{`rng_state`}{`.Random.seed` at entry (see Details).}
#'     \item{`K`}{Number of constructs.}
#'     \item{`cluster`}{Each variable's construct, an integer vector in
#'       1, ..., `K`.}
#'     \item{`loadings`}{Signed loadings \eqn{\lambda} (negative =
#'       reverse-keyed).}
#'     \item{`L`}{The \eqn{p \times K} loading matrix \eqn{\Lambda}.}
#'     \item{`Phi`}{The \eqn{K \times K} construct correlation matrix.}
#'     \item{`rho_j`, `mu_j`}{This table's construct-correlation level and
#'       mean loading.}
#'     \item{`params`}{The generator's parameters (with `mean_r`, also the
#'       target).}
#'   }
#'   With `mean_r`, the list also has `mean_r_pop` (the population matrix's
#'   mean off-diagonal r, equal to the target up to floating-point error),
#'   `z_rho` and `z_mu` (how far \eqn{\rho_j} and \eqn{\mu_j} are from their
#'   calibrated centers, in SD on the logit scale; `z_rho` is `NA` with one
#'   construct, where \eqn{\rho_j} plays no part), `candidates` (number of
#'   candidate tables drawn), `ess` (their effective sample size) and
#'   `percentile` (where the target lies among the population mean r of the
#'   generator's unconditional tables with `p` variables).
#'   For `gen_clustered_composite()` the list has `R`, `n`, `seed`,
#'   `rng_state`, `composite_of` (the indices of the summed variables) and
#'   `items`, the `details = TRUE` list of the underlying population draw of
#'   the \eqn{p - 1} variables.
#'
#' @references
#' Waller, N. G. (2025). A simple and fast algorithm for generating
#' correlation matrices with a known average correlation coefficient. *The
#' American Statistician, 79*(1), 23--29.
#' \doi{10.1080/00031305.2024.2350449}
#'
#' @seealso [gen_onion()] for the construct-correlation component;
#'   [check_corr_psd()] for the test these generators were built to study.
#'
#' @examples
#' set.seed(1)
#' R <- gen_clustered(8, n = "metabus")
#' round(R, 2)
#'
#' # Everything behind the draw
#' d <- gen_clustered(8, n = 250, seed = 42, details = TRUE)
#' d$K
#' d$cluster
#' round(d$Phi, 2)
#' identical(d$R, gen_clustered(8, n = 250, seed = 42))
#'
#' # A table with a given mean correlation (exact in the population matrix)
#' d <- gen_clustered(12, mean_r = 0.20, n = 300, seed = 1, details = TRUE)
#' d$mean_r_pop
#' mean(d$R[upper.tri(d$R)])   # differs by sampling error
#' sd(d$R_pop[upper.tri(d$R_pop)])
#'
#' # Stress-test variants
#' R_high <- gen_clustered_high_loadings(8)
#' R_comp <- gen_clustered_composite(8)
#' min(eigen(R_comp, only.values = TRUE)$values)
#' @export
gen_clustered <- function(p, m = 3.6, mu = 0.56, phi = 2.1, pi_rev = 0.06,
                          rho = 0.15, s_rho = 0.55, s_mu = 0.33,
                          n = NULL, seed = NULL, details = FALSE,
                          mean_r = NULL, max_tries = 1000) {
  check_gen_p(p, 1L)
  if (!is.null(mean_r)) check_mean_r_args(p, mean_r, max_tries)
  if (!is.null(seed)) set.seed(seed)
  if (details) rng_state <- get_rng_state()

  pars <- list(m = m, mu = mu, phi = phi, pi_rev = pi_rev, rho = rho,
               s_rho = s_rho, s_mu = s_mu)
  d <- if (is.null(mean_r)) draw_clustered_structure(p, pars)
       else draw_clustered_mean_r(p, pars, mean_r, max_tries)

  L <- matrix(0, p, d$K); L[cbind(seq_len(p), d$cluster)] <- d$lambda
  R <- L %*% d$Phi %*% t(L); diag(R) <- 1
  R_pop <- R

  n <- resolve_gen_n(n, p)
  if (!is.null(n)) R <- stats::cov2cor(matrix(stats::rWishart(1, n - 1, R)[, , 1], p, p))

  if (!details) return(R)
  out <- list(R = R, R_pop = R_pop, n = n, seed = seed, rng_state = rng_state,
              K = d$K, cluster = d$cluster, loadings = d$lambda, L = L, Phi = d$Phi,
              rho_j = d$rho_j, mu_j = d$mu_j, params = pars)
  if (!is.null(mean_r)) {
    out$mean_r_pop <- mean(R_pop[upper.tri(R_pop)])
    out$z_rho <- d$z_rho
    out$z_mu <- d$z_mu
    out$candidates <- d$candidates
    out$ess <- d$ess
    out$percentile <- d$percentile
    out$params <- c(pars, list(mean_r = mean_r))
  }
  new_corr_draw(out, "gen_clustered")
}

#' @rdname gen_clustered
#' @export
gen_clustered_high_loadings <- function(p, n = NULL, ...) {
  gen_clustered(p, mu = 0.83, phi = 7.2, n = n, ...)
}

#' @rdname gen_clustered
#' @export
gen_clustered_composite <- function(p, n = "metabus", seed = NULL, details = FALSE, ...) {
  check_gen_p(p, 3L)
  if (is.null(n)) {
    stop("`n` must not be NULL: the composite is built from a sample covariance matrix.",
         call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  if (details) rng_state <- get_rng_state()

  q <- p - 1
  n <- resolve_gen_n(n, q)
  items <- gen_clustered(q, details = details, ...)
  S <- matrix(stats::rWishart(1, n - 1, if (details) items$R else items)[, , 1], q, q)
  k <- if (q <= 2) 2 else sample(2:min(5, q), 1)
  wt <- numeric(q); wt[sample.int(q, k)] <- 1
  S_full <- rbind(cbind(S, S %*% wt), c(t(wt) %*% S, t(wt) %*% S %*% wt))
  R <- stats::cov2cor(S_full)

  if (!details) return(R)
  new_corr_draw(list(R = R, n = n, seed = seed, rng_state = rng_state,
                     composite_of = which(wt == 1), items = items),
                "gen_clustered_composite")
}

#' Random correlation matrices by the onion method
#'
#' Draws a correlation matrix from the LKJ distribution with shape `eta` by
#' the onion method (Ghosh & Henderson, 2003; Lewandowski, Kurowicka & Joe,
#' 2009). With `eta = 1` the matrix is uniform over all correlation matrices
#' of that size; larger values concentrate the correlations near zero.
#'
#' The draws are identical to
#' `cov2cor(clusterGeneration::genPositiveDefMat(p, covMethod = "onion", eta = eta)$Sigma)`,
#' including the variances that function draws and [stats::cov2cor()]
#' removes, so simulations written with clusterGeneration reproduce
#' exactly; port does not depend on that package.
#'
#' @param p Number of variables.
#' @param eta Positive shape parameter of the LKJ distribution.
#' @param seed `NULL` (default) to use the current random number stream, or
#'   a number passed to [set.seed()] before drawing.
#'
#' @return A \eqn{p \times p} correlation matrix.
#'
#' @references
#' Ghosh, S., & Henderson, S. G. (2003). Behavior of the NORTA method for
#' correlated random vector generation as the dimension increases. *ACM
#' Transactions on Modeling and Computer Simulation, 13*(3), 276--294.
#' \doi{10.1145/937332.937336}
#'
#' Lewandowski, D., Kurowicka, D., & Joe, H. (2009). Generating random
#' correlation matrices based on vines and extended onion method. *Journal
#' of Multivariate Analysis, 100*(9), 1989--2001.
#' \doi{10.1016/j.jmva.2009.04.008}
#'
#' @seealso [gen_clustered()]
#'
#' @examples
#' set.seed(1)
#' round(gen_onion(4, eta = 1), 2)
#' @export
gen_onion <- function(p, eta = 1, seed = NULL) {
  check_gen_p(p, 1L)
  if (!is.null(seed)) set.seed(seed)
  if (!is.numeric(eta) || length(eta) != 1L || !is.finite(eta) || eta <= 0) {
    stop("`eta` must be a single positive number.", call. = FALSE)
  }
  p <- as.integer(p)
  if (p == 1L) return(matrix(1))
  if (p == 2L) {
    r12 <- 2 * stats::rbeta(1, eta, eta) - 1
    rr <- matrix(c(1, r12, r12, 1), 2, 2)
  } else {
    beta <- eta + (p - 2) / 2
    r12 <- 2 * stats::rbeta(1, beta, beta) - 1
    rr <- matrix(c(1, r12, r12, 1), 2, 2)
    for (k in 2:(p - 1)) {
      beta <- beta - 0.5
      y <- stats::rbeta(1, k / 2, beta)
      z <- stats::rnorm(k)
      z <- z / sqrt(sum(z^2))
      qq <- (sqrt(y) * z) %*% chol(rr)
      rr <- rbind(cbind(rr, t(qq)), c(qq, 1))
    }
  }
  # clusterGeneration then draws variances in [1, 10] and rescales; cov2cor
  # undoes the rescaling. The same draws keep the random number stream (and
  # floating-point results) identical to clusterGeneration's.
  dd <- diag(sqrt(stats::runif(p, 1, 10)))
  stats::cov2cor(dd %*% rr %*% dd)
}

#' Print a simulated correlation matrix and its details
#'
#' `details = TRUE` in [gen_clustered()], its variants and
#' [gen_model_error()] returns a list of class `corr_draw`: the matrix and
#' everything behind it. Its print method gives a one-screen summary; the
#' elements are accessed as in any list.
#'
#' @param x A `corr_draw` object.
#' @param digits Number of significant digits printed.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @examples
#' gen_clustered(8, n = 200, seed = 1, details = TRUE)
#' @export
print.corr_draw <- function(x, digits = 3, ...) {
  R <- x$R
  r <- R[upper.tri(R)]
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  cat(sprintf("<corr_draw: %s>\n", x$generator))
  cat(sprintf("%d variables; %s.\n", ncol(R),
              if (is.null(x$n)) "population matrix" else sprintf("sampled with n = %d", as.integer(x$n))))
  if (!is.null(x$K)) cat(sprintf("Constructs: %d.\n", as.integer(x$K)))
  if (!is.null(x$rmsea)) {
    cat(sprintf("Model error (%s): RMSEA %s, CFI %s.\n", x$method,
                format(signif(x$rmsea, digits)), format(signif(x$cfi, digits))))
  }
  if (length(r)) {
    cat(sprintf("Mean r %s (SD %s); smallest eigenvalue %s.\n",
                format(signif(mean(r), digits)),
                if (length(r) > 1) format(signif(stats::sd(r), digits)) else "NA",
                format(signif(min(ev), digits))))
  }
  cat("Elements:", paste(setdiff(names(x), "generator"), collapse = ", "), "\n")
  invisible(x)
}

# Internal helpers ---------------------------------------------------------

new_corr_draw <- function(x, generator) {
  structure(c(x, list(generator = generator)), class = "corr_draw")
}

check_gen_p <- function(p, min_p) {
  if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p != round(p) || p < min_p) {
    stop(sprintf("`p` must be a single whole number of at least %d.", min_p), call. = FALSE)
  }
  invisible(TRUE)
}

resolve_gen_n <- function(n, p) {
  if (is.null(n)) return(NULL)
  given <- !identical(n, "metabus")
  if (!given) n <- round(exp(stats::rnorm(1, log(200), 0.88)))
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1) {
    stop('`n` must be NULL, "metabus" or a single positive number.', call. = FALSE)
  }
  if (given && n < p + 10) {
    warning(
      sprintf("`n` = %g is too small for p = %d variables: using n = %d (p + 10).", n, p, p + 10),
      call. = FALSE
    )
  }
  max(n, p + 10)
}

# Construct correlation matrix: rho_j * J + (1 - rho_j) * O, with J all ones and
# O a random correlation matrix. PSD because both parts are.
construct_cor <- function(rho_j, O) {
  Phi <- rho_j + (1 - rho_j) * O
  diag(Phi) <- 1
  Phi
}

# One draw of the table-level structure of gen_clustered().
draw_clustered_structure <- function(p, pars) {
  rho_j  <- stats::plogis(stats::qlogis(pars$rho) + stats::rnorm(1, 0, pars$s_rho))
  mu_j   <- min(max(stats::plogis(stats::qlogis(pars$mu) + stats::rnorm(1, 0, pars$s_mu)), 0.02), 0.98)
  K      <- 1 + stats::rbinom(1, p - 1, 1 / pars$m)
  cl     <- sample.int(K, p, replace = TRUE)
  lambda <- pmin(stats::rbeta(p, mu_j * pars$phi, (1 - mu_j) * pars$phi), 0.99) *
    ifelse(stats::runif(p) < pars$pi_rev, -1, 1)

  Phi <- if (K > 1) construct_cor(rho_j, gen_onion(K, eta = 1)) else matrix(1)

  list(rho_j = rho_j, mu_j = mu_j, K = K, cluster = cl, lambda = lambda, Phi = Phi)
}

# Draw of gen_clustered()'s structure conditional on the population mean r.
#
# The population mean off-diagonal r of a table is
#   f = (a' Phi a - sum(lambda^2)) / (p (p - 1)),   a_k = sum of loadings on construct k,
# and with Phi = rho_j J + (1 - rho_j) O (O the onion draw) it is linear in rho_j:
#   f = c0 + rho_j c1,   c0 = (a' O a - sum(lambda^2)) / (p (p - 1)),
#                        c1 = ((sum a)^2 - a' O a) / (p (p - 1)).
# Everything except the two table-level levels (rho_j, mu_j) is drawn from the
# generator as usual (K, membership, loading quantiles u_i, reverse keying,
# O). Given those draws, the density of f at the target is an integral over
# the levels' prior on the curve f = target; it is computed on a grid of
# logit(mu_j) (with rho_j solved exactly when f depends on it, otherwise by
# root finding in mu_j). Each candidate is weighted by that density and one is
# picked with probability proportional to it (sampling-importance-resampling),
# and its (rho_j, mu_j) is drawn from its own curve. Candidates are drawn in
# batches until the weights' effective sample size reaches min_ess (or
# max_tries candidates have been drawn). As the number of
# candidates grows this is an exact draw from the generator conditional on
# the population mean r; the mean is hit exactly.
draw_clustered_mean_r <- function(p, pars, target, max_tries, batch = 20L,
                                  min_ess = 10) {
  cands <- list()
  weights <- numeric(0)
  tries <- 0L
  ess <- function(w) if (any(w > 0)) sum(w)^2 / sum(w^2) else 0
  while (tries < max_tries && (tries < batch || ess(weights) < min_ess)) {
    for (i in seq_len(min(batch, max_tries - tries))) {
      cand <- mean_r_candidate(p, pars, target)
      cands[[length(cands) + 1L]] <- cand
      weights <- c(weights, cand$weight)
    }
    tries <- length(cands)
  }
  if (!any(weights > 0)) stop_mean_r_unreachable(p, target, max_tries)

  pick <- if (sum(weights > 0) == 1L) which(weights > 0)
          else sample.int(length(cands), 1L, prob = weights)
  d <- mean_r_resolve(cands[[pick]], p, pars, target)
  d$candidates <- tries
  d$ess <- ess(weights)
  # Where the target lies among the generator's own tables of this size.
  ref <- mean_r_reference(p, pars)
  d$percentile <- 100 * mean(ref <= target)
  if (d$percentile < 1 || d$percentile > 99) {
    warning(sprintf(paste0(
      "mean_r = %s is unusual for tables of %d variables under these generator ",
      "parameters (percentile %s of their population mean r): the table is ",
      "outside the region the generator was calibrated on."),
      format(target), p, format(round(d$percentile, 1))), call. = FALSE)
  }
  d
}

# Grid of logit(mu_j): +-8 prior SD around logit(mu), within the generator's
# clamp of mu_j to [.02, .98].
mean_r_mu_grid <- function(pars, size = 101L) {
  lo <- stats::qlogis(0.02); hi <- stats::qlogis(0.98)
  if (pars$s_mu <= 0) return(stats::qlogis(min(max(pars$mu, 0.02), 0.98)))
  c0 <- stats::qlogis(pars$mu)
  x <- seq(max(lo, c0 - 8 * pars$s_mu), min(hi, c0 + 8 * pars$s_mu), length.out = size)
  x
}

mean_r_loadings <- function(u, sgn, mu_j, phi) {
  pmin(stats::qbeta(u, mu_j * phi, (1 - mu_j) * phi), 0.99) * sgn
}

# f = c0 + rho_j * c1 for given loadings (c1 = 0 when K = 1).
mean_r_coefs <- function(lambda, cl, K, O, p) {
  D <- p * (p - 1)
  a <- vapply(seq_len(K), function(k) sum(lambda[cl == k]), numeric(1))
  s2 <- sum(lambda^2)
  if (K == 1L) return(c((a^2 - s2) / D, 0))
  aOa <- sum(a * (O %*% a))
  c((aOa - s2) / D, (sum(a)^2 - aOa) / D)
}

# The same for a grid of mu_j values at once: a 2 x length(mu) matrix.
mean_r_coefs_grid <- function(u, sgn, mu, phi, cl, K, O, p) {
  G <- length(mu)
  lam <- matrix(stats::qbeta(rep(u, G), rep(mu * phi, each = length(u)),
                             rep((1 - mu) * phi, each = length(u))), length(u), G)
  lam <- pmin(lam, 0.99) * sgn
  D <- p * (p - 1)
  a <- outer(seq_len(K), cl, "==") %*% lam  # K x G construct sums
  s2 <- colSums(lam^2)
  if (K == 1L) return(rbind((colSums(a^2) - s2) / D, 0))
  aOa <- colSums(a * (O %*% a))
  rbind((aOa - s2) / D, (colSums(a)^2 - aOa) / D)
}

mean_r_candidate <- function(p, pars, target) {
  z_rho <- stats::rnorm(1)
  K     <- 1 + stats::rbinom(1, p - 1, 1 / pars$m)
  cl    <- sample.int(K, p, replace = TRUE)
  u     <- stats::runif(p)
  sgn   <- ifelse(stats::runif(p) < pars$pi_rev, -1, 1)
  O     <- if (K > 1) gen_onion(K, eta = 1) else NULL
  cand  <- list(z_rho = z_rho, K = K, cluster = cl, u = u, sgn = sgn, O = O)

  x  <- mean_r_mu_grid(pars)
  cf <- mean_r_coefs_grid(u, sgn, stats::plogis(x), pars$phi, cl, K, O, p)
  prior_mu <- if (pars$s_mu > 0) stats::dnorm(x, stats::qlogis(pars$mu), pars$s_mu) else 1
  dx <- if (length(x) > 1) x[2] - x[1] else 1

  if (K > 1 && pars$s_rho > 0) {
    # rho_j solved exactly at each grid value of mu_j.
    rho_star <- (target - cf[1, ]) / cf[2, ]
    ok <- is.finite(rho_star) & rho_star > 0 & rho_star < 1
    dens <- numeric(length(x))
    r <- rho_star[ok]
    dens[ok] <- stats::dnorm(stats::qlogis(r), stats::qlogis(pars$rho), pars$s_rho) /
      (abs(cf[2, ok]) * r * (1 - r))
    g <- dens * prior_mu
    cand$mode <- "rho"
    cand$grid <- x
    cand$g <- g
    cand$weight <- sum(g) * dx
  } else {
    # f does not depend on rho_j (one construct, or s_rho = 0): rho_j comes
    # from its prior and mu_j is found by root finding.
    rho_j <- stats::plogis(stats::qlogis(pars$rho) + pars$s_rho * z_rho)
    f <- cf[1, ] + rho_j * cf[2, ]
    cand$mode <- "mu"
    cand$rho_j <- rho_j
    cand$grid <- x
    cand$weight <- 0
    if (length(x) > 1) {
      h <- f - target
      idx <- which(h[-1] * h[-length(h)] <= 0 & (h[-1] != 0 | h[-length(h)] != 0))
      if (length(idx)) {
        slope <- abs(f[idx + 1] - f[idx]) / dx
        xm <- (x[idx] + x[idx + 1]) / 2
        wc <- ifelse(slope > 0,
                     stats::dnorm(xm, stats::qlogis(pars$mu), pars$s_mu) / slope, 0)
        cand$brackets <- idx
        cand$g <- wc
        cand$weight <- sum(wc)
      }
    }
  }
  cand
}

mean_r_resolve <- function(cand, p, pars, target) {
  x <- cand$grid
  dx <- if (length(x) > 1) x[2] - x[1] else 0
  coefs_at <- function(xx) mean_r_coefs(
    mean_r_loadings(cand$u, cand$sgn, stats::plogis(xx), pars$phi),
    cand$cluster, cand$K, cand$O, p)

  if (cand$mode == "rho") {
    i <- if (sum(cand$g > 0) == 1L) which(cand$g > 0) else sample.int(length(x), 1L, prob = cand$g)
    # Jitter within the grid cell; keep the grid value if rho_j leaves (0, 1).
    xj <- x[i] + stats::runif(1, -dx / 2, dx / 2)
    cf <- coefs_at(xj)
    rho_j <- (target - cf[1]) / cf[2]
    if (!is.finite(rho_j) || rho_j <= 0 || rho_j >= 1) {
      xj <- x[i]
      cf <- coefs_at(xj)
      rho_j <- (target - cf[1]) / cf[2]
    }
    x_mu <- xj
  } else {
    rho_j <- cand$rho_j
    k <- if (length(cand$g) == 1L) 1L else sample.int(length(cand$g), 1L, prob = cand$g)
    b <- cand$brackets[k]
    fx <- function(xx) { cf <- coefs_at(xx); cf[1] + rho_j * cf[2] - target }
    x_mu <- stats::uniroot(fx, c(x[b], x[b + 1]), tol = 1e-12)$root
  }

  mu_j <- stats::plogis(x_mu)
  lambda <- mean_r_loadings(cand$u, cand$sgn, mu_j, pars$phi)
  K <- cand$K
  Phi <- if (K > 1) construct_cor(rho_j, cand$O) else matrix(1)
  list(rho_j = rho_j, mu_j = mu_j, K = K, cluster = cand$cluster, lambda = lambda,
       Phi = Phi,
       z_rho = if (pars$s_rho > 0 && K > 1)
         (stats::qlogis(rho_j) - stats::qlogis(pars$rho)) / pars$s_rho else NA_real_,
       z_mu = if (pars$s_mu > 0)
         (x_mu - stats::qlogis(pars$mu)) / pars$s_mu else NA_real_)
}

# The generator's distribution of population mean r for tables of p
# variables: 2,000 unconditional draws, made with a fixed seed without touching
# the caller's random number stream, and cached for the session.
mean_r_cache <- new.env(parent = emptyenv())
mean_r_reference <- function(p, pars, size = 2000L) {
  key <- paste(p, paste(unlist(pars), collapse = ","), sep = "|")
  if (!is.null(mean_r_cache[[key]])) return(mean_r_cache[[key]])
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had_seed) assign(".Random.seed", old, envir = globalenv())
    else rm(".Random.seed", envir = globalenv())
  })
  set.seed(20261221L)
  ref <- vapply(seq_len(size), function(i) {
    d <- draw_clustered_structure(p, pars)
    a <- vapply(seq_len(d$K), function(k) sum(d$lambda[d$cluster == k]), numeric(1))
    (sum(a * (d$Phi %*% a)) - sum(d$lambda^2)) / (p * (p - 1))
  }, numeric(1))
  mean_r_cache[[key]] <- ref
  ref
}

check_mean_r_args <- function(p, mean_r, max_tries) {
  if (p < 2) stop("`mean_r` needs `p` of at least 2.", call. = FALSE)
  if (!is.numeric(mean_r) || length(mean_r) != 1L || !is.finite(mean_r) ||
      mean_r <= -1 || mean_r >= 1) {
    stop("`mean_r` must be NULL or a single number between -1 and 1.", call. = FALSE)
  }
  if (!is.numeric(max_tries) || length(max_tries) != 1L || !is.finite(max_tries) ||
      max_tries < 1) {
    stop("`max_tries` must be a single number of at least 1.", call. = FALSE)
  }
  invisible(TRUE)
}

stop_mean_r_unreachable <- function(p, mean_r, max_tries) {
  stop(sprintf(paste0(
    "None of %s candidate tables of %d variables could reach a population mean r ",
    "of %s with table-level levels within 8 SD of their calibrated values. ",
    "The target is far outside what the generator produces for this p; use a ",
    "less extreme `mean_r` or change the generator's parameters."),
    format(max_tries), p, format(mean_r)), call. = FALSE)
}

get_rng_state <- function() {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
  get(".Random.seed", envir = globalenv(), inherits = FALSE)
}
