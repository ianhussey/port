# Figure 2 of paper A: the default structures of psych's simulators against all
# port-consistent MetaBUS tables, with the calibrated generator as in Figure 1.
# Reads manuscript/figures/psych_defaults.rds (psych_defaults_compute.R: one draw of each
# default per MetaBUS table, with sampling error) and the cached generator comparison
# (vignettes/articles/generator-comparison/results.rds) for MetaBUS and gen_clustered().
# Run from the repository root: Rscript manuscript/figures/fig2_psych_defaults.R
library(ggplot2)
o   <- readRDS("manuscript/figures/psych_defaults.rds")
res <- readRDS("vignettes/articles/generator-comparison/results.rds")
breaks <- res$breaks; bw <- diff(breaks)[1]
mids   <- head(breaks, -1) + bw / 2
from_hist <- function(set) { h <- Reduce(`+`, res$sets[[set]]$hist); h / sum(h) / bw }
from_r    <- function(r) { h <- hist(pmin(pmax(r, -1), 1), breaks = breaks, plot = FALSE)$counts
                           h / sum(h) / bw }
titles <- c(
  "psych::sim.congeneric()"   = "psych::sim.congeneric()\none factor, loadings .8 to .5 (p = 4)",
  "psych::sim.hierarchical()" = "psych::sim.hierarchical()\ngeneral + 3 group factors (p = 9)",
  "psych::sim.general()"      = "psych::sim.general()\ngeneral .3 + group .3 (p = 9)",
  "psych::sim.minor()"        = "psych::sim.minor()\n3 bipolar factors + minor factors (p = 12)")
panels <- unname(titles)
gen   <- do.call(rbind, lapply(names(titles), function(g)
  data.frame(panel = titles[[g]], r = mids, density = from_r(o[[g]]$r))))
rep_p <- function(dens) do.call(rbind, lapply(panels, function(p) data.frame(panel = p, r = mids, density = dens)))
real  <- rep_p(from_hist("MetaBUS"))
cl    <- rep_p(from_hist("port: gen_clustered()"))
for (nm in c("gen", "real", "cl")) assign(nm, transform(get(nm), panel = factor(panel, levels = panels)))
lab_gen <- "psych default"; lab_cl <- "port::gen_clustered() (calibrated, hierarchical)"
lab_mb  <- "MetaBUS (port-consistent tables)"
p <- ggplot() +
  geom_area(data = real, aes(r, density, fill = lab_mb)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
  geom_line(data = gen, aes(r, density, colour = lab_gen), linewidth = .7) +
  geom_line(data = cl, aes(r, density, colour = lab_cl), linewidth = .5, linetype = "dashed") +
  scale_fill_manual(values = setNames("grey80", lab_mb), name = NULL) +
  scale_colour_manual(values = setNames(c("#c0392b", "black"), c(lab_gen, lab_cl)), name = NULL,
                      breaks = c(lab_gen, lab_cl)) +
  guides(colour = guide_legend(override.aes = list(linetype = c("solid", "dashed")))) +
  facet_wrap(~ panel, ncol = 2) +
  coord_cartesian(xlim = c(-.8, 1)) +
  labs(x = "Off-diagonal correlation r", y = "Density") +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 9))
ggsave("manuscript/figures/fig2_psych_defaults.png", p, width = 8.8, height = 5.8, dpi = 300)
ggsave("manuscript/figures/fig2_psych_defaults.pdf", p, width = 8.8, height = 5.8, device = cairo_pdf)
