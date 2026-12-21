# Figure 1 of paper A: distribution of off-diagonal correlations from popular
# generators, run with their defaults, one facet per package, against the
# port-consistent ("trimmed") MetaBUS tables (grey, in every facet). The calibrated
# generator, port::gen_clustered(), has its own last facet.
# Data: vignettes/articles/generator-comparison/results.rds (clusterGeneration, fungible,
# port: one generated table per eligible MetaBUS table, same p, Wishart sampling error at
# log-normal N; the onion draws were made with port::gen_onion(), which reproduces
# clusterGeneration::genPositiveDefMat(covMethod = "onion") exactly) and
# manuscript/figures/psych_defaults.rds (psych_defaults_compute.R: each psych default,
# at its fixed number of variables, drawn once per eligible table, same sampling error).
# Run from the repository root: Rscript manuscript/figures/fig1_generators.R
library(ggplot2)
library(patchwork)

res  <- readRDS("vignettes/articles/generator-comparison/results.rds")
psy  <- readRDS("manuscript/figures/psych_defaults.rds")
brks <- res$breaks; bw <- diff(brks)[1]
mids <- head(brks, -1) + bw / 2
from_hist <- function(set) { h <- Reduce(`+`, res$sets[[set]]$hist); h / sum(h) / bw }
from_r    <- function(r) { h <- hist(pmin(pmax(r, -1), 1), breaks = brks, plot = FALSE)$counts
                           h / sum(h) / bw }
onion <- grep("^Onion", names(res$sets), value = TRUE)

# package facet, line label, density
lines <- list(
  list("clusterGeneration", "genPositiveDefMat(): onion, η = 1",           from_hist(onion)),
  list("clusterGeneration", "genPositiveDefMat(): eigenvalue (default)",   from_hist("clusterGeneration eigen (defaults)")),
  list("fungible", "simFA(): defaults, orthogonal",                         from_hist("fungible simFA (defaults: orthogonal)")),
  list("fungible", "simFA(): defaults, oblique",                            from_hist("fungible simFA (oblique, default Phi)")),
  list("fungible", "Ravgr(): MetaBUS mean r",                               from_hist("fungible Ravgr (MetaBUS mean r)")),
  list("fungible", "Ravgr(): each table's own mean r",                      from_hist("fungible Ravgr (each table's own mean r)")),
  list("psych", "sim.congeneric() (p = 4)",                                 from_r(psy[["psych::sim.congeneric()"]]$r)),
  list("psych", "sim.hierarchical() (p = 9)",                               from_r(psy[["psych::sim.hierarchical()"]]$r)),
  list("psych", "sim.general() (p = 9)",                                    from_r(psy[["psych::sim.general()"]]$r)),
  list("psych", "sim.minor() (p = 12)",                                     from_r(psy[["psych::sim.minor()"]]$r)),
  list("port (this article)", "gen_clustered(): calibrated, hierarchical",  from_hist("port: gen_clustered()"))
)
facets <- c("clusterGeneration", "fungible", "psych", "port (this article)")
d <- do.call(rbind, lapply(lines, function(l)
  data.frame(package = l[[1]], fun = l[[2]], r = mids, density = l[[3]])))
real <- data.frame(r = mids, density = from_hist("MetaBUS"))
ymax <- max(d$density, real$density)
okabe <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7")

# one plot per package, each with its own legend of that package's functions
panel <- function(pkg) {
  dd  <- d[d$package == pkg, ]
  dd$fun <- factor(dd$fun, levels = unique(dd$fun))
  pal <- if (pkg == "port (this article)") "black" else okabe[seq_along(levels(dd$fun))]
  ggplot() +
    geom_area(data = real, aes(r, density), fill = "grey82") +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
    geom_line(data = dd, aes(r, density, colour = fun), linewidth = .65) +
    scale_colour_manual(values = setNames(pal, levels(dd$fun)), name = NULL) +
    coord_cartesian(xlim = c(-.8, 1), ylim = c(0, ymax)) +
    labs(title = pkg, x = "Off-diagonal correlation r", y = "Density") +
    guides(colour = guide_legend(ncol = 1)) +
    theme_classic(base_size = 10.5) +
    theme(plot.title = element_text(face = "bold", hjust = .5, size = 11),
          legend.position = "bottom", legend.justification = "left",
          legend.text = element_text(size = 8.5), legend.key.height = unit(10, "pt"),
          legend.margin = margin(0, 0, 0, 0))
}

p <- wrap_plots(lapply(facets, panel), ncol = 2) +
  plot_annotation(caption = "Grey area in every panel: MetaBUS tables consistent with rounding (11,676 tables).",
                  theme = theme(plot.caption = element_text(hjust = 0, size = 9)))

ggsave("manuscript/figures/fig1_generators.png", p, width = 8.8, height = 8.6, dpi = 300)
ggsave("manuscript/figures/fig1_generators.pdf", p, width = 8.8, height = 8.6, device = cairo_pdf)
