# Figure 1 of paper A: distribution of off-diagonal correlations from common generators
# (package defaults) against the port-consistent ("trimmed") MetaBUS tables, with the
# final hierarchical generator as a reference line in every panel.
# Reads the cached comparison in vignettes/articles/generator-comparison/results.rds
# (one generated table per eligible MetaBUS table, same p, Wishart sampling error at
# log-normal N). The onion draws were made with port::gen_onion(), which gives draws
# identical to clusterGeneration::genPositiveDefMat(covMethod = "onion", eta = 1).
# Run from the repository root:
#   Rscript manuscript/figures/fig1_generators.R
library(ggplot2)

res  <- readRDS("vignettes/articles/generator-comparison/results.rds")
mids <- head(res$breaks, -1) + diff(res$breaks) / 2
bw   <- diff(res$breaks)[1]

# pooled over all table sizes: sum the histogram counts of the four p bins
pooled_density <- function(set) {
  h <- Reduce(`+`, res$sets[[set]]$hist)
  data.frame(r = mids, density = h / sum(h) / bw)
}

labels <- c(
  "Onion / LKJ (η = 1)"                      = "clusterGeneration::genPositiveDefMat()\nonion method, η = 1",
  "clusterGeneration eigen (defaults)"       = "clusterGeneration::genPositiveDefMat()\neigenvalue method (default)",
  "fungible simFA (defaults: orthogonal)"    = "fungible::simFA()\ndefaults, orthogonal",
  "fungible simFA (oblique, default Phi)"    = "fungible::simFA()\ndefaults, oblique",
  "fungible Ravgr (MetaBUS mean r)"          = "fungible::Ravgr()\nMetaBUS mean r",
  "fungible Ravgr (each table's own mean r)" = "fungible::Ravgr()\neach table's own mean r"
)
names(labels)[1] <- grep("^Onion", names(res$sets), value = TRUE)

comp  <- do.call(rbind, lapply(names(labels), function(g)
  cbind(pooled_density(g), panel = labels[[g]])))
comp$panel <- factor(comp$panel, levels = labels)
panels <- levels(comp$panel)
rep_panels <- function(d) do.call(rbind, lapply(panels, function(p) cbind(d, panel = p)))
real  <- rep_panels(pooled_density("MetaBUS"))
final <- rep_panels(pooled_density("port: gen_clustered()"))
real$panel  <- factor(real$panel, levels = panels)
final$panel <- factor(final$panel, levels = panels)

p <- ggplot() +
  geom_area(data = real, aes(r, density, fill = "MetaBUS (port-consistent tables)")) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
  geom_line(data = comp, aes(r, density, colour = "Generator in panel"), linewidth = .7) +
  geom_line(data = final, aes(r, density, colour = "port::gen_clustered() (calibrated, hierarchical)"),
            linewidth = .5, linetype = "dashed") +
  scale_fill_manual(values = c("MetaBUS (port-consistent tables)" = "grey80"), name = NULL) +
  scale_colour_manual(values = c("Generator in panel" = "#c0392b",
                                 "port::gen_clustered() (calibrated, hierarchical)" = "black"), name = NULL,
                      breaks = c("Generator in panel", "port::gen_clustered() (calibrated, hierarchical)")) +
  guides(colour = guide_legend(override.aes = list(linetype = c("solid", "dashed")))) +
  facet_wrap(~ panel, ncol = 3) +
  coord_cartesian(xlim = c(-.8, 1)) +
  labs(x = "Off-diagonal correlation r", y = "Density") +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 9))

ggsave("manuscript/figures/fig1_generators.png", p, width = 8.8, height = 5.8, dpi = 300)
ggsave("manuscript/figures/fig1_generators.pdf", p, width = 8.8, height = 5.8, device = cairo_pdf)
