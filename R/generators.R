#' Simulate realistic published correlation matrices (clustered constructs)
#'
#' `gen_clustered()` draws one correlation matrix of the kind reported in
#' published research: variables that measure a few correlated constructs,
#' with moderate and varying loadings, some reverse-keyed variables, and
#' optionally sampling error. The defaults were calibrated against the
#' MetaBUS corpus of published correlation tables: only the tables that
#' [check_corr_psd()] finds consistent with rounding were used, and only a
#' training set of 70% of the articles; the other 30% were held out and used
#' once, to test the final values. The calibration is documented in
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
#' 4. **Construct correlations.** \eqn{\Phi = (1 - w) J(\rho_j) +
#'    w R_{onion}(K, \eta = 1)}, where \eqn{J(\rho_j)} has unit diagonal
#'    and every off-diagonal at \eqn{\rho_j}, and \eqn{R_{onion}} is drawn by
#'    [gen_onion()].
#' 5. **Population matrix.** \eqn{R = \Lambda\Phi\Lambda' +
#'    \mathrm{diag}(1 - \lambda^2)}, which is positive definite by
#'    construction.
#' 6. **Sampling error (optional).** With a sample size `n`, the returned
#'    matrix is the correlation matrix of a Wishart draw with \eqn{n - 1}
#'    degrees of freedom and scale \eqn{R}.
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
#' @param rho Across-table typical construct-correlation level (the
#'   table-level \eqn{\rho_j} is centered on it on the logit scale).
#' @param w Weight of the onion component in \eqn{\Phi}.
#' @param s_rho,s_mu Between-table standard deviations, on the logit scale,
#'   of \eqn{\rho_j} and \eqn{\mu_j}.
#' @param n Sample size. `NULL` returns the population matrix (not for
#'   `gen_clustered_composite()`, whose composite is built from a sample
#'   covariance matrix); `"metabus"` draws \eqn{n} from a log-normal with
#'   median 200 and SD of \eqn{\log n} = .88, matching the MetaBUS
#'   quartiles; a number uses that \eqn{n}. \eqn{n} is raised to \eqn{p + 10}
#'   if smaller.
#' @param seed `NULL` (default) to use the current random number stream, or
#'   a number passed to [set.seed()] before drawing.
#' @param details `FALSE` (default) returns the correlation matrix only.
#'   `TRUE` returns a list with the matrix and everything needed to describe
#'   or reproduce it (see Value).
#' @param ... For `gen_clustered_high_loadings()`, further arguments passed
#'   to `gen_clustered()` (for example `seed` or `details`).
#'
#' @return With `details = FALSE`, a \eqn{p \times p} correlation matrix.
#'   With `details = TRUE`, a list (as Waller's generators in the fungible
#'   package return) with elements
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
#'     \item{`params`}{The generator's parameters.}
#'   }
#'   For `gen_clustered_composite()` the list has `R`, `n`, `seed`,
#'   `rng_state`, `composite_of` (the indices of the summed variables) and
#'   `items`, the `details = TRUE` list of the underlying population draw of
#'   the \eqn{p - 1} variables.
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
#' # Stress-test variants
#' R_high <- gen_clustered_high_loadings(8)
#' R_comp <- gen_clustered_composite(8)
#' min(eigen(R_comp, only.values = TRUE)$values)
#' @export
gen_clustered <- function(p, m = 4.5, mu = 0.57, phi = 2.8, pi_rev = 0.08,
                          rho = 0.56, w = 0.73, s_rho = 0.54, s_mu = 0.28,
                          n = NULL, seed = NULL, details = FALSE) {
  check_gen_p(p, 1L)
  if (!is.null(seed)) set.seed(seed)
  if (details) rng_state <- get_rng_state()

  rho_j  <- stats::plogis(stats::qlogis(rho) + stats::rnorm(1, 0, s_rho))
  mu_j   <- min(max(stats::plogis(stats::qlogis(mu) + stats::rnorm(1, 0, s_mu)), 0.02), 0.98)
  K      <- 1 + stats::rbinom(1, p - 1, 1 / m)
  cl     <- sample.int(K, p, replace = TRUE)
  lambda <- pmin(stats::rbeta(p, mu_j * phi, (1 - mu_j) * phi), 0.99) *
    ifelse(stats::runif(p) < pi_rev, -1, 1)

  Phi <- matrix(rho_j, K, K); diag(Phi) <- 1
  if (K > 1) Phi <- (1 - w) * Phi + w * gen_onion(K, eta = 1)

  L <- matrix(0, p, K); L[cbind(seq_len(p), cl)] <- lambda
  R <- L %*% Phi %*% t(L); diag(R) <- 1
  R_pop <- R

  n <- resolve_gen_n(n, p)
  if (!is.null(n)) R <- stats::cov2cor(matrix(stats::rWishart(1, n - 1, R)[, , 1], p, p))

  if (!details) return(R)
  list(R = R, R_pop = R_pop, n = n, seed = seed, rng_state = rng_state,
       K = K, cluster = cl, loadings = lambda, L = L, Phi = Phi,
       rho_j = rho_j, mu_j = mu_j,
       params = list(m = m, mu = mu, phi = phi, pi_rev = pi_rev, rho = rho,
                     w = w, s_rho = s_rho, s_mu = s_mu))
}

#' @rdname gen_clustered
#' @export
gen_clustered_high_loadings <- function(p, n = "metabus", ...) {
  gen_clustered(p, mu = 0.83, phi = 7.2, n = n, ...)
}

#' @rdname gen_clustered
#' @export
gen_clustered_composite <- function(p, n = "metabus", seed = NULL, details = FALSE) {
  check_gen_p(p, 3L)
  if (is.null(n)) {
    stop("`n` must not be NULL: the composite is built from a sample covariance matrix.",
         call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  if (details) rng_state <- get_rng_state()

  q <- p - 1
  n <- resolve_gen_n(n, q)
  items <- gen_clustered(q, details = details)
  S <- matrix(stats::rWishart(1, n - 1, if (details) items$R else items)[, , 1], q, q)
  k <- if (q <= 2) 2 else sample(2:min(5, q), 1)
  wt <- numeric(q); wt[sample.int(q, k)] <- 1
  S_full <- rbind(cbind(S, S %*% wt), c(t(wt) %*% S, t(wt) %*% S %*% wt))
  R <- stats::cov2cor(S_full)

  if (!details) return(R)
  list(R = R, n = n, seed = seed, rng_state = rng_state,
       composite_of = which(wt == 1), items = items)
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
gen_onion <- function(p, eta = 1) {
  check_gen_p(p, 1L)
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

# Internal helpers ---------------------------------------------------------

check_gen_p <- function(p, min_p) {
  if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p != round(p) || p < min_p) {
    stop(sprintf("`p` must be a single whole number of at least %d.", min_p), call. = FALSE)
  }
  invisible(TRUE)
}

resolve_gen_n <- function(n, p) {
  if (is.null(n)) return(NULL)
  if (identical(n, "metabus")) n <- round(exp(stats::rnorm(1, log(200), 0.88)))
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1) {
    stop('`n` must be NULL, "metabus" or a single positive number.', call. = FALSE)
  }
  max(n, p + 10)
}

get_rng_state <- function() {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
  get(".Random.seed", envir = globalenv(), inherits = FALSE)
}
