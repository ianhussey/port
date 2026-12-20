# Generator comparison for the article "Generating realistic correlation matrices".
#
# Draws one matrix per port-consistent MetaBUS table from each generator (same p,
# same sample size draw), adds sampling error, and saves compact summaries to
# results.rds next to this script. The article reads results.rds, so the site
# builds without the MetaBUS data or fungible.
#
# Run from the repository root:  Rscript vignettes/articles/generator-comparison/compute.R
# Needs: port, clusterGeneration, fungible (>= 2.4), and the MetaBUS data in
# application/metabus/data/raw/matrixList.RData. About 5 minutes.

library(port)

out_file <- "vignettes/articles/generator-comparison/results.rds"

# ---- MetaBUS: port-consistent tables only -----------------------------------
load("application/metabus/data/raw/matrixList.RData")            # matrixList
screen <- read.csv("simulations/data/metabus_port_screen.csv")   # port verdict per table
keep   <- screen$matrix_id[screen$verdict != "inconsistent"]
metabus <- matrixList[names(matrixList) %in% keep]
ps <- vapply(metabus, ncol, integer(1))
n_tables <- length(metabus)

offdiag <- function(R) R[upper.tri(R)]
mean_r_metabus <- mean(unlist(lapply(metabus, offdiag)))

# ---- Generators: each returns a population matrix for p variables ----------
# Model sizes for simFA: its default is 3 items per factor, so p variables give
# ceiling(p / 3) factors with items spread as evenly as possible.
simfa_model <- function(p) {
  K  <- max(1, ceiling(p / 3))
  ni <- rep(p %/% K, K)
  extra <- p - sum(ni)
  if (extra > 0) ni[seq_len(extra)] <- ni[seq_len(extra)] + 1
  list(NFac = K, NItemPerFac = ni)
}

generators <- list(
  "port: gen_clustered()" = function(p, i) gen_clustered(p),
  "Onion / LKJ (eta = 1)" = function(p, i) gen_onion(p, eta = 1),
  "clusterGeneration eigen (defaults)" = function(p, i)
    stats::cov2cor(clusterGeneration::genPositiveDefMat(p, covMethod = "eigen")$Sigma),
  "fungible simFA (defaults: orthogonal)" = function(p, i)
    fungible::simFA(Model = simfa_model(p), Seed = i)$Rpop,
  "fungible simFA (oblique, default Phi)" = function(p, i) {
    m <- simfa_model(p)
    if (m$NFac > 1) m$Model <- "oblique"
    fungible::simFA(Model = m, Seed = i)$Rpop
  },
  "fungible Ravgr (MetaBUS mean r)" = function(p, i)
    fungible::Ravgr(Rseed = mean_r_metabus, NVar = p, SEED = i)$R,
  "fungible Ravgr (each table's own mean r)" = function(p, i)
    fungible::Ravgr(Rseed = mean(offdiag(metabus[[i]])), NVar = p, SEED = i)$R
)

# ---- Sampling error: the same n for every generator ------------------------
set.seed(2026)
ns <- pmax(round(exp(rnorm(n_tables, log(200), 0.88))), ps + 10)
add_sampling_error <- function(R, n) {
  p <- ncol(R)
  stats::cov2cor(matrix(stats::rWishart(1, n - 1, R)[, , 1], p, p))
}

# ---- Summaries ---------------------------------------------------------------
p_bin  <- function(p) cut(p, c(2, 5, 10, 15, Inf), labels = c("3-5", "6-10", "11-15", "16+"))
breaks <- seq(-1, 1, by = 0.02)

table_stats <- function(R) {
  r  <- offdiag(R)
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  c(mean_r = mean(r), sd_r = if (length(r) > 1) stats::sd(r) else NA_real_,
    prop_neg = mean(r < 0), max_abs_r = max(abs(r)),
    min_eig = min(ev), kaiser_prop = mean(ev > 1))
}

summarise_set <- function(mats) {
  stats <- as.data.frame(do.call(rbind, lapply(mats, table_stats)))
  stats[] <- lapply(stats, round, 3)    # keeps results.rds small
  stats$p <- vapply(mats, ncol, integer(1))
  hist <- lapply(split(mats, p_bin(stats$p)), function(ms) {
    r <- unlist(lapply(ms, offdiag))
    graphics::hist(pmin(pmax(r, -1), 1), breaks = breaks, plot = FALSE)$counts
  })
  list(stats = stats, hist = hist)
}

results <- list(
  breaks = breaks,
  n_tables = n_tables,
  n_excluded = length(matrixList) - n_tables,
  mean_r_metabus = mean_r_metabus,
  sets = list(MetaBUS = summarise_set(metabus))
)

for (g in names(generators)) {
  message(g)
  set.seed(1)
  t0 <- Sys.time()
  mats <- vector("list", n_tables)
  for (i in seq_len(n_tables)) {
    R <- generators[[g]](ps[i], i)
    mats[[i]] <- add_sampling_error(R, ns[i])
  }
  results$sets[[g]] <- summarise_set(mats)
  message("  ", round(difftime(Sys.time(), t0, units = "secs")), " s")
}

# ---- Structural parameters behind gen_clustered() (for the defaults table) --
set.seed(3)
det <- lapply(sample(ps, 2000, replace = TRUE), function(p) gen_clustered(p, details = TRUE))
results$clustered_structure <- list(
  abs_loading_sd   = stats::sd(abs(unlist(lapply(det, `[[`, "loadings")))),
  abs_loading_mean = mean(abs(unlist(lapply(det, `[[`, "loadings")))),
  prop_reversed    = mean(unlist(lapply(det, `[[`, "loadings")) < 0),
  vars_per_construct = mean(vapply(det, function(d) length(d$loadings) / d$K, numeric(1))),
  phi_offdiag = unlist(lapply(det, function(d) if (d$K > 1) offdiag(d$Phi) else NULL))
)
results$clustered_structure$phi_quantiles <-
  stats::quantile(results$clustered_structure$phi_offdiag, c(.05, .25, .5, .75, .95))
results$clustered_structure$phi_offdiag <- NULL

results$session <- list(date = Sys.Date(), R = R.version.string,
                        port = as.character(utils::packageVersion("port")),
                        fungible = as.character(utils::packageVersion("fungible")),
                        clusterGeneration = as.character(utils::packageVersion("clusterGeneration")))
saveRDS(results, out_file, compress = "xz")
message("Saved ", out_file, " (", round(file.size(out_file) / 1024), " KB)")
