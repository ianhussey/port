# Summaries for the article "Why rounded tables need a weak-PSD test".
# Condenses the cached results of simulations/02_rounding_simulation.qmd and
# simulations/04_weak_psd.qmd (and port's MetaBUS screen) into summary.rds,
# so the site builds without the large caches.
#
# Run from the repository root:  Rscript vignettes/articles/rounding/compute.R

out_file <- "vignettes/articles/rounding/summary.rds"
gen_lab <- c(clustered = "Realistic (gen_clustered)",
             clustered_high_loadings = "High loadings",
             clustered_composite = "Composite next to its items")

# ---- Simulation 02: rounding a valid matrix --------------------------------
s2 <- readRDS("simulations/data/simulation_2_results.rds")$sims
s2 <- as.data.frame(s2)
long <- do.call(rbind, lapply(c("half_away", "truncate"), function(m) {
  do.call(rbind, lapply(1:3, function(d) {
    col <- paste0(m, "_", d)
    delta <- 0.5 * 10^(-d)
    data.frame(generator = s2$generator, n_level = s2$n_level, p = s2$p,
               method = m, decimals = d,
               min_true = s2$min_eigen_true, min_rounded = s2[[col]],
               shift = (s2[[col]] - s2$min_eigen_true) / delta)
  }))
}))
long$strict_fail <- long$min_rounded < -1e-10
long$true_fail   <- long$min_true < -1e-10

agg <- function(x, by, f) {
  out <- aggregate(x, by = by, FUN = f)
  out
}
viol <- aggregate(cbind(strict_fail, true_fail) ~ generator + n_level + p + method + decimals,
                  data = long, FUN = mean)
shift_q <- aggregate(shift ~ generator + p + method + decimals, data = long,
                     FUN = function(x) stats::quantile(x, c(.001, .01, .5, .99, .999)))
shift_q <- do.call(data.frame, shift_q)
names(shift_q) <- sub("shift\\.", "q", names(shift_q))
overall_q <- stats::quantile(long$shift[long$method == "half_away" & long$decimals %in% 2:3],
                             c(.001, .005, .025, .5, .975, .995, .999))

# ---- Simulation 04: false alarms and detection -----------------------------
s4 <- readRDS("simulations/data/simulation_4_results.rds")
methods <- c("exact", "eigenvector", "weyl", "frobenius", "rule_3.5", "naive")
valid <- as.data.frame(s4$valid)
false_alarms <- aggregate(valid[methods], by = list(generator = valid$generator), FUN = mean)
false_alarms_n <- table(valid$generator)
errors <- as.data.frame(s4$errors)
errors <- errors[errors$applicable == 1, ]
detection <- aggregate(errors[methods], by = list(error = errors$error), FUN = mean)
detection_all <- colMeans(errors[methods])

# ---- MetaBUS screen ----------------------------------------------------------
screen <- read.csv("simulations/data/metabus_port_screen.csv")
metabus <- as.data.frame(table(verdict = screen$verdict))

saveRDS(list(gen_lab = gen_lab, viol = viol, shift_q = shift_q, overall_q = overall_q,
             K = readRDS("simulations/data/simulation_2_results.rds")$K,
             false_alarms = false_alarms, false_alarms_n = false_alarms_n,
             detection = detection, detection_all = detection_all,
             metabus = metabus, created = Sys.Date()),
        out_file, compress = "xz")
message("Saved ", out_file, " (", round(file.size(out_file) / 1024), " KB)")
