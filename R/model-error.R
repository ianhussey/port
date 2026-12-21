#' Add model error to a generated correlation matrix
#'
#' `gen_model_error()` takes the factor structure behind a [gen_clustered()]
#' draw (its loadings and construct correlations) and returns a population
#' correlation matrix that the clustered-constructs model fits only
#' approximately, with a chosen root mean square error of approximation
#' (RMSEA) and/or comparative fit index (CFI). Real data never follow a
#' factor model exactly, so this is useful for studying structural equation
#' and factor models under realistic misfit. The model error is added by
#' Waller's fungible package: `fungible::simFA()` builds the model from the
#' loadings and \eqn{\Phi}, and `fungible::noisemaker()` adds minor-factor
#' error by the Tucker, Koopman and Linn (TKL) method, or the Cudeck and
#' Browne (CB) or Wu and Browne (WB) methods.
#'
#' @details
#' Constructs that no variable loads on are dropped before the model is
#' built. With `n = NULL` the population matrix with model error is
#' returned; with a sample size (or `"metabus"`) sampling error is then
#' added by a Wishart draw, exactly as in [gen_clustered()].
#'
#' The fungible package is suggested, not required, and needs a recent
#' version of R. The function stops with an informative error when it is not
#' installed. fungible may reset the random number generator's seed
#' internally; the draw is still reproducible from `seed` or from the
#' `rng_state` returned with `details = TRUE`.
#'
#' @param x The list returned by `gen_clustered(..., details = TRUE)` (or by
#'   `gen_clustered_high_loadings(..., details = TRUE)`).
#' @param method Model-error method passed to `fungible::noisemaker()`:
#'   `"TKL"` (default), `"CB"` or `"WB"`.
#' @param target_rmsea Target RMSEA of the factor model in the population
#'   matrix with model error; `NULL` to target the CFI only.
#' @param target_cfi Target CFI, or `NULL` (default). Only the TKL method
#'   can target both.
#' @param n Sample size: `NULL` (default) returns the population matrix with
#'   model error; `"metabus"` or a number adds sampling error as in
#'   [gen_clustered()].
#' @param seed `NULL` (default) to use the current random number stream, or
#'   a number passed to [set.seed()] first.
#' @param details `FALSE` (default) returns the correlation matrix only;
#'   `TRUE` returns a list (see Value).
#' @param ... Further arguments passed to `fungible::noisemaker()`, such as
#'   `tkl_ctrl` or `wb_mod`.
#'
#' @return With `details = FALSE`, a correlation matrix. With
#'   `details = TRUE`, a list of class `corr_draw` (see [print.corr_draw()])
#'   with elements, besides `generator`,
#'   \describe{
#'     \item{`R`}{The returned correlation matrix (sampled if `n` was given).}
#'     \item{`R_pop_me`}{The population matrix with model error.}
#'     \item{`R_pop`}{The model-implied population matrix without model error
#'       (`x$R_pop`).}
#'     \item{`rmsea`, `cfi`}{The RMSEA and CFI of the factor model in
#'       `R_pop_me`.}
#'     \item{`method`}{The model-error method.}
#'     \item{`n`}{The sample size used, or `NULL`.}
#'     \item{`seed`, `rng_state`}{As in [gen_clustered()].}
#'     \item{`noisemaker`}{The full output of `fungible::noisemaker()`.}
#'   }
#'
#' @references
#' Tucker, L. R., Koopman, R. F., & Linn, R. L. (1969). Evaluation of factor
#' analytic research procedures by means of simulated correlation matrices.
#' *Psychometrika, 34*(4), 421--459. \doi{10.1007/BF02290601}
#'
#' Cudeck, R., & Browne, M. W. (1992). Constructing a covariance matrix that
#' yields a specified minimizer and a specified minimum discrepancy function
#' value. *Psychometrika, 57*(3), 357--369. \doi{10.1007/BF02295424}
#'
#' Wu, H., & Browne, M. W. (2015). Quantifying adventitious error in a
#' covariance structure as a random effect. *Psychometrika, 80*(3), 571--600.
#' \doi{10.1007/s11336-015-9451-3}
#'
#' @seealso [gen_clustered()]
#'
#' @examplesIf requireNamespace("fungible", quietly = TRUE)
#' d <- gen_clustered(9, seed = 1, details = TRUE)
#' R_me <- gen_model_error(d, target_rmsea = 0.05, seed = 2)
#' round(R_me - d$R_pop, 3)
#'
#' # With sampling error, and everything behind the draw
#' out <- gen_model_error(d, target_rmsea = 0.05, n = 300, seed = 2, details = TRUE)
#' c(rmsea = out$rmsea, cfi = out$cfi)
#' @export
gen_model_error <- function(x, method = c("TKL", "CB", "WB"), target_rmsea = 0.05,
                            target_cfi = NULL, n = NULL, seed = NULL,
                            details = FALSE, ...) {
  if (!requireNamespace("fungible", quietly = TRUE)) {
    stop("gen_model_error() needs the suggested package 'fungible'; ",
         "install it with install.packages(\"fungible\").", call. = FALSE)
  }
  method <- match.arg(method)
  if (!is.list(x) || is.null(x$L) || is.null(x$Phi) || is.null(x$R_pop)) {
    stop("`x` must be the list returned by gen_clustered(..., details = TRUE).",
         call. = FALSE)
  }
  if (is.null(target_rmsea) && is.null(target_cfi)) {
    stop("Give `target_rmsea`, `target_cfi` or both.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  if (details) rng_state <- get_rng_state()

  keep <- colSums(x$L != 0) > 0
  L <- x$L[, keep, drop = FALSE]
  Phi <- x$Phi[keep, keep, drop = FALSE]
  K <- ncol(L)
  model <- list(NFac = K, NItemPerFac = colSums(L != 0),
                Model = if (K > 1) "oblique" else "orthogonal")
  old_show <- options(show.error.messages = getOption("show.error.messages"))
  on.exit(options(old_show), add = TRUE)
  mod <- fungible::simFA(Model = model, Loadings = list(FacPattern = L),
                         Phi = list(PhiType = "user", UserPhi = Phi))
  nm <- fungible::noisemaker(mod, method = method, target_rmsea = target_rmsea,
                             target_cfi = target_cfi, ...)
  R_pop_me <- (nm$Sigma + t(nm$Sigma)) / 2
  diag(R_pop_me) <- 1

  p <- ncol(R_pop_me)
  R <- R_pop_me
  n <- resolve_gen_n(n, p)
  if (!is.null(n)) R <- stats::cov2cor(matrix(stats::rWishart(1, n - 1, R_pop_me)[, , 1], p, p))

  if (!details) return(R)
  new_corr_draw(list(R = R, R_pop_me = R_pop_me, R_pop = x$R_pop, rmsea = nm$rmsea,
                     cfi = nm$cfi, method = method, n = n, seed = seed,
                     rng_state = rng_state, noisemaker = nm),
                "gen_model_error")
}
