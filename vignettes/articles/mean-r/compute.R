# Check of gen_clustered(mean_r = ) for the article "Generating realistic
# correlation matrices".
#
# For every held-out (test-set) port-consistent MetaBUS table, draws one table
# with the same p and the same mean r from
#   - gen_clustered(p, mean_r = table's mean r)   (conditional on the mean)
#   - fungible::Ravgr(table's mean r, p)           (Waller, 2025)
#   - gen_clustered(p)                             (unconditional, reference)
# adds sampling error at the same MetaBUS-like n, and compares the tables'
# spread, negatives, largest r, smallest eigenvalue and Kaiser share with the
# real tables. Saves compact summaries to summary.rds next to this script.
#
# Run from the repository root:  Rscript vignettes/articles/mean-r/compute.R
# Needs: port, fungible (>= 2.4), the MetaBUS data in
# application/metabus/data/raw/matrixList.RData. About 5 minutes on 4 cores.

library(port)
library(parallel)

out_file <- "vignettes/articles/mean-r/summary.rds"
cores <- max(1L, min(4L, parallel::detectCores()))

load("application/metabus/data/raw/matrixList.RData")            # matrixList
screen <- read.csv("simulations/data/metabus_port_screen.csv")
split  <- read.csv("simulations/data/metabus_split.csv")
keep   <- intersect(screen$matrix_id[screen$verdict != "inconsistent"],
                    split$matrix_id[split$set == "test"])
metabus <- matrixList[names(matrixList) %in% keep]
metabus <- metabus[vapply(metabus, function(R) !anyNA(R) && ncol(R) >= 3, logical(1))]
n_tables <- length(metabus)

offdiag <- function(R) R[upper.tri(R)]
ps <- vapply(metabus, ncol, integer(1))
target <- vapply(metabus, function(R) mean(offdiag(R)), numeric(1))

set.seed(2026)
ns <- pmax(round(exp(rnorm(n_tables, log(200), 0.88))), ps + 10)
add_sampling_error <- function(R, n) {
  p <- ncol(R)
  stats::cov2cor(matrix(stats::rWishart(1, n - 1, R)[, , 1], p, p))
}

table_stats <- function(R) {
  r  <- offdiag(R)
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  c(mean_r = mean(r), sd_r = stats::sd(r), prop_neg = mean(r < 0),
    max_r = max(r), min_eig = min(ev), kaiser_prop = mean(ev > 1))
}

one <- function(i) {
  set.seed(100000 + i)
  p <- ps[i]; n <- ns[i]; t <- target[i]
  cond <- tryCatch(withCallingHandlers(
    gen_clustered(p, mean_r = t, details = TRUE),
    warning = function(w) invokeRestart("muffleWarning")),
    error = function(e) NULL)
  rav <- tryCatch(fungible::Ravgr(Rseed = t, NVar = p, SEED = i)$R, error = function(e) NULL)
  unc <- gen_clustered(p)
  na <- rep(NA_real_, 6)
  list(
    cond = if (is.null(cond)) na else table_stats(add_sampling_error(cond$R_pop, n)),
    ravgr = if (is.null(rav)) na else table_stats(add_sampling_error(rav, n)),
    unconditional = table_stats(add_sampling_error(unc, n)),
    percentile = if (is.null(cond)) NA_real_ else cond$percentile,
    failed = is.null(cond)
  )
}

t0 <- Sys.time()
res <- mclapply(seq_len(n_tables), one, mc.cores = cores)
message(round(difftime(Sys.time(), t0, units = "mins"), 1), " min")

stack <- function(name) {
  out <- as.data.frame(do.call(rbind, lapply(res, `[[`, name)))
  names(out) <- c("mean_r", "sd_r", "prop_neg", "max_r", "min_eig", "kaiser_prop")
  out
}
sets <- list(
  MetaBUS = as.data.frame(do.call(rbind, lapply(metabus, table_stats))),
  "gen_clustered(mean_r = )" = stack("cond"),
  "Ravgr (same mean r)" = stack("ravgr"),
  "gen_clustered() (unconditional)" = stack("unconditional")
)
rownames(sets$MetaBUS) <- NULL

summary <- list(
  n_tables = n_tables,
  p = ps,
  target = target,
  sets = lapply(sets, function(s) { s[] <- lapply(s, round, 3); s }),
  failed = vapply(res, `[[`, logical(1), "failed"),
  percentile = round(vapply(res, `[[`, numeric(1), "percentile"), 1),
  session = list(date = Sys.Date(), R = R.version.string,
                 port = as.character(utils::packageVersion("port")),
                 fungible = as.character(utils::packageVersion("fungible")))
)
saveRDS(summary, out_file, compress = "xz")
message("Saved ", out_file, " (", round(file.size(out_file) / 1024), " KB)")
