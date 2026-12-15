# =============================================================================
#  FigS5_sizediv_null.R -- does size diversity carry information beyond the species
#  present? Rao's Q of log10 ESD against depth, observed vs standardised effect size (SES).
#  Fig. S5; its statistics are reported in Table S3.
#
#  Self-contained; depends only on functions.R.
#  Output: figures/FigS5_sizediv_null.png, figures/tables/FigS5_sizediv_null.csv
#
#  Method
#    - Groups, species and samples as Fig. 4: species with an ESD value; a sample enters a group
#      only with >= 3 species of that group.
#    - Null: ESD values shuffled among the species of the group (species identity, richness and
#      abundances of every sample kept), 9,999 draws; SES = (observed - mean null) / sd null.
#    - Spearman rho with depth and 95% CI (Fisher z), all depths and <= 200 m; hollow = P >= 0.05 (uncorrected).
#
#  Run from anywhere inside the repository:  Rscript Code/FigS5_sizediv_null.R
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
NS <- as.integer(Sys.getenv("NS", "9999"))

is_lor <- tr$morphotype == "loricate"
GRP <- list(ALL = rep(TRUE, ncol(comm)), aloricate = !is_lor, loricate = is_lor,
            hyaline = is_lor & tr$lorica_type == "hyaline")
GRP_LAB <- c(ALL = "All species", aloricate = "Aloricate", loricate = "Tintinnid", hyaline = "Hyaline")
MIN_S <- 3

# Rao's Q of every sample at once: rows of relative abundance p, |x_i - x_j| distances
rao_all <- function(p, x) rowSums((p %*% abs(outer(x, x, "-"))) * p)

set.seed(123)
V <- do.call(rbind, lapply(names(GRP), function(g) {
  has <- GRP[[g]] & is.finite(tr$ESD_um)
  w <- comm[, has, drop = FALSE]; keep <- rowSums(w > 0) >= MIN_S
  p <- w[keep, , drop = FALSE]; p <- p / rowSums(p); x <- log10(tr$ESD_um[has])
  obs <- rao_all(p, x)
  nul <- replicate(NS, rao_all(p, sample(x)))
  data.frame(group = g, depth = dat$depth[keep], obs = obs,
             ses = (obs - rowMeans(nul)) / apply(nul, 1, sd))
}))

MET <- c(obs = "Rao's Q (ESD)", ses = "SES of Rao's Q")
RANGES <- list(all = rep(TRUE, nrow(V)), le200 = V$depth <= 200)
RHO <- do.call(rbind, lapply(names(RANGES), function(rg) do.call(rbind, lapply(names(GRP), function(g)
  do.call(rbind, lapply(names(MET), function(mt) {
    i <- RANGES[[rg]] & V$group == g; s <- sp_cor(V[[mt]][i], V$depth[i])
    data.frame(range = rg, group = g, metric = mt, est = unname(s["rho"]), p = unname(s["p"]), n_used = unname(s["n"]))
  }))))))
z <- atanh(RHO$est); se <- sqrt(1.06 / (RHO$n_used - 3))
RHO$lo <- tanh(z - 1.96 * se); RHO$hi <- tanh(z + 1.96 * se)
dir.create(file.path(FIG_DIR, "tables"), showWarnings = FALSE)
write.csv(RHO, file.path(FIG_DIR, "tables", "FigS5_sizediv_null.csv"), row.names = FALSE)

# ---- figure: same layout as Fig. 4c ----------------------------------------------------------
COL_ALL <- "grey25"; COL_LE <- "#B23A48"
RHO$y <- match(RHO$group, rev(names(GRP))) + ifelse(RHO$range == "all", .15, -.15)
RHO$metric <- factor(MET[RHO$metric], levels = MET)
RHO$fillk <- ifelse(RHO$p < 0.05, RHO$range, "ns")
p <- ggplot(RHO, aes(est, y)) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey30") +
  geom_errorbar(aes(xmin = lo, xmax = hi, colour = range), width = .12, orientation = "y", linewidth = .4) +
  geom_point(aes(colour = range, fill = fillk), shape = 21, size = 2, stroke = .5) +
  facet_grid(. ~ metric) +
  scale_colour_manual(values = c(all = COL_ALL, le200 = COL_LE), labels = c(all = "Full-depth", le200 = "≤200 m"),
                      name = NULL) +
  scale_fill_manual(values = c(all = COL_ALL, le200 = COL_LE, ns = "white"), guide = "none") +
  scale_y_continuous(breaks = seq_along(GRP), labels = rev(GRP_LAB[names(GRP)]),
                     limits = c(.55, length(GRP) + .45), expand = c(0, 0)) +
  scale_x_continuous(breaks = c(-0.8, -0.4, 0, 0.4), limits = c(-1, 0.6)) +
  labs(x = expression(Spearman~rho~with~depth), y = NULL) +
  theme_ms + theme(axis.title = element_text(size = 8), axis.text = element_text(size = 7),
                   strip.text = element_text(size = 8), panel.grid.major.y = element_blank(),
                   legend.position = "bottom", legend.text = element_text(size = 8))
ggsave(file.path(FIG_DIR, "FigS5_sizediv_null.png"), p, width = 4.2, height = 3.2, dpi = 400)

cat(sprintf("null draws: %d; samples per group: %s\n", NS,
            paste(names(GRP), table(factor(V$group, levels = names(GRP))), sep = "=", collapse = ", ")))
print(RHO[, c("range", "group", "metric", "est", "lo", "hi", "p", "n_used")], row.names = FALSE, digits = 3)
