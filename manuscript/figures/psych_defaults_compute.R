# Paper A: how do the default correlation structures of the psych package compare with
# published tables? Each default (fixed number of variables) is drawn once per
# port-consistent MetaBUS table (11,676 draws), as in the generator comparison, and is
# compared with all of those tables, like the generators in Figure 1.
# Every simulated table gets Wishart sampling error at n ~ log-normal(median 200,
# SD log .88), n >= p + 10, as in vignettes/articles/generator-comparison/compute.R.
# Run from the repository root (about a minute):
#   Rscript manuscript/figures/psych_defaults_compute.R
# Writes manuscript/figures/psych_defaults.rds.
library(port)
library(psych)

load("application/metabus/data/raw/matrixList.RData")          # matrixList
screen <- read.csv("simulations/data/metabus_port_screen.csv")
stopifnot(identical(screen$matrix_id, names(matrixList)))
metabus <- matrixList[screen$verdict != "inconsistent"]
p_all   <- vapply(metabus, ncol, integer(1))

offdiag <- function(R) R[upper.tri(R)]
add_sampling_error <- function(R, n) stats::cov2cor(stats::rWishart(1, n - 1, R)[, , 1])
table_stats <- function(R) {
  r <- offdiag(R); ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  c(mean_r = mean(r), sd_r = stats::sd(r), prop_neg = mean(r < 0), min_eig = min(ev))
}

# Default population structures (psych 2.4.x). sim.minor() draws random minor factors
# and bipolar loadings, so it is redrawn for every table; the others are fixed.
defaults <- list(
  "psych::sim.congeneric()"  = list(p = 4,  draw = function() sim.congeneric()),
  "psych::sim.hierarchical()" = list(p = 9,  draw = function() sim.hierarchical()),
  "psych::sim.general()"     = list(p = 9,  draw = function() sim.general()),
  "psych::sim.minor()"       = list(p = 12, draw = function() sim.minor()$model)
)

set.seed(2026)
n_tab <- length(metabus)
out <- lapply(names(defaults), function(g) {
  d   <- defaults[[g]]
  ns  <- pmax(round(exp(rnorm(n_tab, log(200), 0.88))), d$p + 10)
  gen <- lapply(seq_len(n_tab), function(i) add_sampling_error(unclass(d$draw()), ns[i]))
  list(p = d$p, n_tables = n_tab,
       r     = unlist(lapply(gen, offdiag)),
       stats = as.data.frame(t(vapply(gen, table_stats, numeric(4)))))
})
names(out) <- names(defaults)
out$MetaBUS <- as.data.frame(t(vapply(metabus, table_stats, numeric(4))))
out$session <- list(date = Sys.Date(), R = R.version.string,
                    port = as.character(packageVersion("port")),
                    psych = as.character(packageVersion("psych")))
saveRDS(out, "manuscript/figures/psych_defaults.rds")
