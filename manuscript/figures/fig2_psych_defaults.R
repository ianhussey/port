# Figure 2 of paper A: the default structures of psych's simulators against the
# port-consistent MetaBUS tables of the same size, with port::gen_clustered() twins.
# Reads manuscript/figures/psych_defaults.rds (from psych_defaults_compute.R).
# Run from the repository root: Rscript manuscript/figures/fig2_psych_defaults.R
library(ggplot2)
o <- readRDS("manuscript/figures/psych_defaults.rds")
o$session <- NULL
breaks <- seq(-1, 1, by = 0.02); mids <- head(breaks, -1) + 0.01
dens <- function(r) { h <- hist(pmin(pmax(r, -1), 1), breaks = breaks, plot = FALSE)$counts
                      h / sum(h) / 0.02 }
titles <- c(
  "psych::sim.congeneric()"   = "psych::sim.congeneric()\none factor, loadings .8 to .5 (p = 4)",
  "psych::sim.hierarchical()" = "psych::sim.hierarchical()\ngeneral + 3 group factors (p = 9)",
  "psych::sim.general()"      = "psych::sim.general()\ngeneral .3 + group .3 (p = 9)",
  "psych::sim.minor()"        = "psych::sim.minor()\n3 bipolar factors + minor factors (p = 12)")
d <- do.call(rbind, lapply(names(o), function(g) do.call(rbind, lapply(names(o[[g]]$r), function(s)
  data.frame(panel = paste0(titles[[g]], "\nMetaBUS tables: ", format(o[[g]]$n_tables, big.mark = ",")),
             set = s, r = mids, density = dens(o[[g]]$r[[s]]))))))
d$panel <- factor(d$panel, levels = unique(d$panel))
lab_gen <- "psych default"; lab_cl <- "port::gen_clustered() (calibrated, hierarchical)"
p <- ggplot() +
  geom_area(data = subset(d, set == "MetaBUS"), aes(r, density, fill = "MetaBUS (port-consistent tables, same p)")) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
  geom_line(data = subset(d, set == "generator"), aes(r, density, colour = lab_gen), linewidth = .7) +
  geom_line(data = subset(d, set == "port::gen_clustered()"), aes(r, density, colour = lab_cl),
            linewidth = .5, linetype = "dashed") +
  scale_fill_manual(values = c("MetaBUS (port-consistent tables, same p)" = "grey80"), name = NULL) +
  scale_colour_manual(values = setNames(c("#c0392b", "black"), c(lab_gen, lab_cl)), name = NULL,
                      breaks = c(lab_gen, lab_cl)) +
  guides(colour = guide_legend(override.aes = list(linetype = c("solid", "dashed")))) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  coord_cartesian(xlim = c(-.8, 1)) +
  labs(x = "Off-diagonal correlation r", y = "Density") +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", legend.box = "horizontal", strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 9))
ggsave("manuscript/figures/fig2_psych_defaults.png", p, width = 8.8, height = 6.2, dpi = 300)
ggsave("manuscript/figures/fig2_psych_defaults.pdf", p, width = 8.8, height = 6.2, device = cairo_pdf)
