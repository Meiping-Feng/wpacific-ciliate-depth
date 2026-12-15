# =============================================================================
#  Fig4_ordination_alpha.R -- community differentiation (PCoA) and the depth
#  trends of alpha diversity (taxonomic vs size) in four groups.
#
#  Self-contained: data/ -> statistics -> figure, no intermediate tables.
#  Depends only on functions.R.
#  Output: figures/Fig4_ordination_alpha.{pdf,png}; tables in figures/tables/
#
#  Run from anywhere inside the repository:
#    Rscript Code/Fig4_ordination_alpha.R
#
#  Method
#    - a  PCoA of square-root presence-absence Jaccard distances (Euclidean, so no
#         negative eigenvalues; percentages of the positive eigenvalue sum).
#         Square-rooting is the correction for non-Euclidean dissimilarities
#         listed by Legendre & Anderson (1999). PERMANOVA of depth zone alone
#         (adonis2, 9,999 permutations); PERMDISP on the same distances.
#         Marginal boxplot: PCoA1 scores by zone, Spearman rho with depth.
#         Pairwise PERMANOVA between zones (Holm) -> figures/tables/Fig4_pairwise_PERMANOVA.csv.
#    - Alpha per sample and group (all species, aloricate, tintinnid, hyaline): Shannon H and size diversity
#         = Rao's Q of log10 cell ESD (species with an ESD value only, 57 of 59; relative abundance renormalised
#         within the group). A sample enters a group only with >= 3 species of that group (agglutinated: too few).
#    - b  all species, sample values by zone (half violin, points, mean +- SE); Kruskal-Wallis across zones;
#         letters = pairwise Wilcoxon tests (Holm), zones sharing a letter do not differ (omitted when none differ).
#    - c  Spearman rho with depth and 95% CI (Fisher z, SE = sqrt(1.06 / (n - 3))), all depths and <= 200 m
#         (hollow, no * = P >= 0.05); shaded column * = Kruskal-Wallis P < 0.05 between zones. All P uncorrected.
#    - Inverse Simpson is tabulated (text: same pattern as Shannon H) but not drawn.
#    - Tables: figures/tables/Fig4_alpha_depth_ranges.csv (incl. > 200 m), Fig4_alpha_zone_KW.csv.
#    - The richness-controlled null of Rao Q (SES) is in FigS5_sizediv_null.R.
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(cowplot))
NPERM <- as.integer(Sys.getenv("NPERM", "9999"))

dat$zone5 <- zf(dat$zone5)
ld <- log10(dat$depth + 1)

# ---- a: PCoA of square-root Jaccard distances ------------------------------------------------
pa_mat <- 1 * (comm > 0)
D  <- sqrt(vegan::vegdist(pa_mat, method = "jaccard", binary = TRUE))   # square-root Jaccard (Euclidean)
pc <- cmdscale(D, k = 2, eig = TRUE)
ev <- pc$eig[pc$eig > 0]; expl <- 100 * ev / sum(ev)
sc <- data.frame(PCo1 = pc$points[, 1], PCo2 = pc$points[, 2],
                 zone = dat$zone5, station = dat$station)

set.seed(123); pm <- adonis2(D ~ zone5, data = dat, permutations = NPERM)
bd <- betadisper(D, dat$zone5); set.seed(123); pdisp <- permutest(bd, permutations = NPERM)

r_pc1 <- sp_cor(sc$PCo1, ld)
r_pc2 <- sp_cor(sc$PCo2, ld)

pad <- function(v, f = .25) { r <- range(v); e <- diff(r) * f; r + c(-e, e) }
xr <- pad(sc$PCo1, .06); yr <- pad(sc$PCo2, .05)
yr[2] <- yr[2] + diff(yr) * .16
fmt_pe <- function(p) if (p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%.3f'", p)

# points are drawn zone by zone (alphabetical zone code), which sets the overplotting
pa <- ggplot(transform(merge(sc, data.frame(zone = ZONE_CODES), by = "zone"), g = "x"), aes(PCo1, PCo2)) +
  geom_hline(yintercept = 0, linewidth = .25, colour = "grey88") +
  geom_vline(xintercept = 0, linewidth = .25, colour = "grey88") +
  geom_point(aes(fill = zone, shape = zone), size = 2.1, colour = "grey25", stroke = .3) +
  scale_fill_manual(values = ZONE_COL, labels = ZONE_LAB_SHORT, drop = FALSE, name = "Depth zone") +
  scale_colour_manual(values = ZONE_COL, guide = "none") +
  scale_shape_manual(values = ZONE_SHAPE, labels = ZONE_LAB_SHORT, drop = FALSE, name = "Depth zone") +
  coord_cartesian(xlim = xr, ylim = yr) +
  annotate("text", x = xr[2], y = yr[2], hjust = 1.02, vjust = 1.2, size = 2.4, colour = "grey20", parse = TRUE,
           label = sprintf("'PERMANOVA '*R^2 == '%.3f' * ',' ~ %s", pm$R2[1], fmt_pe(pm$`Pr(>F)`[1]))) +
  annotate("text", x = xr[2], y = yr[2], hjust = 1.02, vjust = 3.6, size = 2.4, colour = "grey20", parse = TRUE,
           label = sprintf("'PERMDISP '*%s", fmt_pe(pdisp$tab$`Pr(>F)`[1]))) +
  labs(x = NULL, y = sprintf("PCoA 2 (%.1f%%)", expl[2]), title = "a") +
  theme_ms + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
                   axis.text.x = element_blank(), axis.ticks.x = element_blank())

pa_box <- ggplot(sc, aes(PCo1, factor(zone, levels = rev(ZONE_CODES)), fill = zone)) +
  geom_boxplot(width = .6, outlier.shape = NA, linewidth = .3, colour = "grey25") +
  geom_jitter(height = .1, size = .9, shape = 21, colour = "grey25", stroke = .2, alpha = .8) +
  scale_fill_manual(values = ZONE_COL, drop = FALSE, guide = "none") +
  coord_cartesian(xlim = xr) +
  scale_y_discrete(expand = expansion(add = c(.6, 1.2))) +
  annotate("text", x = xr[1], y = Inf, hjust = -.02, vjust = 1.4, size = 2.4, colour = "grey20", parse = TRUE,
           label = sprintf("'PCoA 1 vs depth: '*rho == '%+.2f' * ',' ~ %s", r_pc1[["rho"]], fmt_pe(r_pc1[["p"]]))) +
  labs(x = sprintf("PCoA 1 (%.1f%%)", expl[1]), y = NULL) +
  theme_ms + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())


# pairwise PERMANOVA between zones (Holm over the 10 pairs) -> table (Table S2, block B)
pr <- t(combn(ZONE_CODES, 2))
PW <- do.call(rbind, lapply(seq_len(nrow(pr)), function(i) {
  k <- dat$zone5 %in% pr[i, ]; g <- droplevels(dat$zone5[k])
  set.seed(123); a <- adonis2(as.dist(as.matrix(D)[k, k]) ~ g, permutations = NPERM)
  data.frame(zone1 = pr[i, 1], zone2 = pr[i, 2], n = sum(k), R2 = a$R2[1], F = a$F[1], P = a$`Pr(>F)`[1])
}))
PW$P_holm <- p.adjust(PW$P, "holm")
dir.create(file.path(FIG_DIR, "tables"), showWarnings = FALSE)
write.csv(PW, file.path(FIG_DIR, "tables", "Fig4_pairwise_PERMANOVA.csv"), row.names = FALSE)

# ---- per-sample alpha diversity within groups ----------------------------------------------
is_lor <- tr$morphotype == "loricate"
grp3 <- ifelse(!is_lor, "aloricate", ifelse(tr$lorica_type == "hyaline", "hyaline", "agglutinated"))
GRP <- list(ALL       = rep(TRUE, ncol(comm)),
            aloricate = grp3 == "aloricate",
            loricate  = is_lor,
            hyaline   = grp3 == "hyaline")   # agglutinated: too few samples with >= 3 species (no BAT sample)
esd_cell <- tr$ESD_um   # species without an ESD value (2 of 59) are excluded
MIN_S <- 3              # a sample enters a group only with >= 3 species of that group

P <- do.call(rbind, lapply(names(GRP), function(g) {
  has <- GRP[[g]] & is.finite(esd_cell)
  w <- comm[, has, drop = FALSE]; S <- rowSums(w > 0); keep <- S >= MIN_S
  wr <- w / pmax(rowSums(w), 1)
  rao <- raoQ(wr, dist(log10(esd_cell[has])))
  data.frame(group = g, sample = dat$sample, depth = dat$depth, zone5 = dat$zone5, S = S,
             shannon_H = ifelse(keep, diversity(w, "shannon"), NA), RaoQ_ESD = ifelse(keep, rao, NA),
             invsimpson = ifelse(keep, diversity(w, "invsimpson"), NA))   # tables only (text)
}))

GRP_LAB <- c(ALL = "All species", aloricate = "Aloricate", loricate = "Tintinnid", hyaline = "Hyaline")   # as Fig. 2/3
MET <- c(shannon_H = "Shannon H", RaoQ_ESD = "Rao's Q (ESD)")   # size diversity: Rao Q of log10 ESD; drawn
MET_T <- c(MET, invsimpson = "Inverse Simpson")                   # tabulated

# Spearman rho with depth (95% CI: Fisher z, SE = sqrt(1.06 / (n - 3))) for all depths, <= 200 m, > 200 m
RANGES <- list(all = rep(TRUE, nrow(P)), le200 = P$depth <= 200, gt200 = P$depth > 200)
RHO <- do.call(rbind, lapply(names(RANGES), function(rg) do.call(rbind, lapply(names(GRP), function(g)
  do.call(rbind, lapply(names(MET_T), function(mt) {
    i <- RANGES[[rg]] & P$group == g; s <- sp_cor(P[[mt]][i], P$depth[i])
    data.frame(range = rg, group = g, metric = mt, est = unname(s["rho"]), p = unname(s["p"]), n_used = unname(s["n"]))
  }))))))
z <- atanh(RHO$est); se <- sqrt(1.06 / (RHO$n_used - 3))
RHO$lo <- tanh(z - 1.96 * se); RHO$hi <- tanh(z + 1.96 * se)
write.csv(RHO, file.path(FIG_DIR, "tables", "Fig4_alpha_depth_ranges.csv"), row.names = FALSE)

# Kruskal-Wallis across the five zones
KWZ <- do.call(rbind, lapply(names(GRP), function(g) do.call(rbind, lapply(names(MET_T), function(mt) {
  i <- P$group == g & is.finite(P[[mt]]); k <- kruskal.test(P[[mt]][i] ~ P$zone5[i])
  data.frame(group = g, metric = mt, chi2 = unname(k$statistic), df = unname(k$parameter), p = k$p.value, n_used = sum(i))
}))))
write.csv(KWZ, file.path(FIG_DIR, "tables", "Fig4_alpha_zone_KW.csv"), row.names = FALSE)

fmt_pl <- function(p) if (p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%.3f'", p)
ANN <- 2.4
tb <- theme_ms + theme(axis.title = element_text(size = 8), axis.text = element_text(size = 7),
                       strip.text = element_text(size = 8),
                       plot.title = element_text(face = "bold", size = 10, margin = margin(t = 2, b = 1)))

# ---- b: all species, sample values by zone (as Fig. 3e: half violin, points, mean +- SE) ----------------
# letters: pairwise Wilcoxon tests between zones (Holm); zones sharing a letter do not differ (P >= 0.05)
if (!requireNamespace("multcompView", quietly = TRUE)) stop("Package 'multcompView' is required.")
zone_letters <- function(y, z) {
  pw <- suppressWarnings(pairwise.wilcox.test(y, z, p.adjust.method = "holm"))$p.value
  v <- c(); for (a in rownames(pw)) for (b in colnames(pw)) if (!is.na(pw[a, b])) v[paste(b, a, sep = "-")] <- pw[a, b]
  list(p = v, let = multcompView::multcompLetters(v, threshold = 0.05)$Letters[ZONE_CODES])
}
zone_panel <- function(mt) {
  d <- P[P$group == "ALL" & is.finite(P[[mt]]), ]; d$i <- as.integer(d$zone5)
  set.seed(1); d$xj <- d$i + runif(nrow(d), .06, .30)
  bw <- bw.nrd0(d[[mt]])
  cloud <- do.call(rbind, lapply(1:5, function(i) { y <- d[[mt]][d$i == i]
    k <- density(y, bw = bw, from = min(y), to = max(y), n = 128); h <- k$y / max(k$y) * .30
    data.frame(i = i, y = c(k$x, rev(k$x)), x = i - .04 - c(h, rep(0, length(h)))) }))
  m <- do.call(rbind, lapply(1:5, function(i) { v <- d[[mt]][d$i == i]
    data.frame(x = i, m = mean(v), se = sd(v) / sqrt(length(v))) }))
  kw <- KWZ$p[KWZ$group == "ALL" & KWZ$metric == mt]
  zl <- zone_letters(d[[mt]], d$zone5); LET[[mt]] <<- zl
  lt <- data.frame(x = 1:5 + .06, y = tapply(d[[mt]], d$i, max) + diff(range(d[[mt]])) * .07, lab = zl$let)
  if (length(unique(zl$let)) == 1) lt <- lt[0, ]   # no letters when no pair differs
  ggplot() +
    geom_polygon(data = cloud, aes(x, y, group = i), fill = "grey75", colour = NA, alpha = .55) +
    geom_point(data = d, aes(xj, .data[[mt]], fill = zone5, shape = zone5), colour = "grey25", size = 1.3, stroke = .25) +
    geom_line(data = m, aes(x, m), colour = "grey10", linewidth = .5) +
    geom_errorbar(data = m, aes(x, ymin = m - se, ymax = m + se), width = .08, linewidth = .35, colour = "grey10") +
    geom_point(data = m, aes(x, m), fill = "white", shape = 23, size = 2.2, stroke = .55, colour = "grey10") +
    geom_text(data = lt, aes(x, y, label = lab), size = 2.5, fontface = "italic", colour = "grey15", vjust = 0) +
    annotate("text", x = .55, y = Inf, hjust = 0, vjust = 1.5, size = ANN, colour = "grey20", parse = TRUE,
             label = sprintf("'Between zones: '~%s", fmt_pl(kw))) +
    scale_fill_manual(values = ZONE_COL, guide = "none") + scale_shape_manual(values = ZONE_SHAPE, guide = "none") +
    scale_x_continuous(breaks = 1:5, labels = ZONE_CODES, expand = expansion(.03)) +
    scale_y_continuous(breaks = if (mt == "shannon_H") 0:2 else seq(0, .3, .1), expand = expansion(mult = c(.04, .34))) +
    labs(x = NULL, y = MET[[mt]]) + tb
}
LET <- list()
pb1 <- (zone_panel("shannon_H") + labs(title = "b") +
         theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), plot.margin = margin(2, 5.5, 1, 5.5)))
pb2 <-
      (zone_panel("RaoQ_ESD") + theme(plot.margin = margin(2, 5.5, 2, 5.5)))

# ---- c: groups, Spearman rho with depth (full-depth, <= 200 m) + between-zone Kruskal-Wallis ------------------
COL_ALL <- "grey25"; COL_LE <- "#B23A48"   # full-depth; <= 200 m
C <- RHO[RHO$range != "gt200" & RHO$metric %in% names(MET), ]
C$y <- match(C$group, rev(names(GRP))) + ifelse(C$range == "all", .17, -.17)
C$metric <- factor(MET[C$metric], levels = MET)
C$fillk <- ifelse(C$p < 0.05, C$range, "ns")
K <- KWZ[KWZ$metric %in% names(MET), ]; K$y <- match(K$group, rev(names(GRP))); K$metric <- factor(MET[K$metric], levels = MET)
K$txt <- ifelse(K$p < 0.05, "*", "")   # as the other main figures: * = P < 0.05
XK <- c(.36, 1.04); xk <- mean(XK)        # shaded column of the between-zone test
YTOP <- length(GRP) + .85
hdr <- data.frame(metric = factor(MET, levels = MET), x = xk, y = length(GRP) + .52)
pc <- ggplot(C, aes(est, y)) +
  annotate("rect", xmin = XK[1], xmax = XK[2], ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey30") +
  geom_errorbar(aes(xmin = lo, xmax = hi, colour = range), width = .14, orientation = "y", linewidth = .4) +
  geom_point(aes(colour = range, fill = fillk), shape = 21, size = 1.9, stroke = .5) +
  geom_text(data = C[C$p < 0.05, ], aes(x = hi + .045, colour = range, label = "*"), size = 3.2, vjust = .75,
            hjust = 0, show.legend = FALSE) +
  geom_text(data = K, aes(x = xk, y = y, label = txt), size = 3.6, vjust = .75, colour = "grey10") +
  geom_text(data = hdr, aes(x, y, label = "Between\nzones"), size = 2.0, lineheight = .85, colour = "grey30") +
  facet_grid(. ~ metric) +
  scale_colour_manual(values = c(all = COL_ALL, le200 = COL_LE), labels = c(all = "Full-depth", le200 = "≤200 m"),
                      name = NULL) +
  scale_fill_manual(values = c(all = COL_ALL, le200 = COL_LE, ns = "white"), guide = "none") +
  scale_y_continuous(breaks = seq_along(GRP), labels = rev(GRP_LAB[names(GRP)]),
                     limits = c(.6, YTOP), expand = c(0, 0)) +
  scale_x_continuous(breaks = c(-0.8, -0.4, 0), limits = c(-1, XK[2]), expand = c(0, 0)) +
  labs(x = expression(Spearman~rho~with~depth), y = NULL, title = "c") +
  tb + theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), legend.position = "bottom",
             legend.text = element_text(size = 7.5), legend.margin = margin(0, 0, 0, 0),
             legend.box.margin = margin(-6, 0, 0, 0), legend.key.width = unit(14, "pt"),
             panel.spacing.x = unit(6, "pt"), plot.margin = margin(2, 5.5, 2, 5.5))

# ---- assemble ------------------------------------------------------------------------
zone_legend <- cowplot::get_legend(pa + guides(fill = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  theme(legend.position = "bottom",
  legend.text = element_text(size = 8), legend.title = element_text(size = 8)))
pa_al <- pa + theme(legend.position = "none")
leftcol  <- (pa_al / pa_box / wrap_elements(zone_legend)) + plot_layout(heights = c(1.55, 1, .28))
rightcol <- pb1 / pb2 / pc + plot_layout(heights = c(.5, .5, 1))   # one patchwork: panel edges aligned
FIG_H <- 5.4
# the two halves are laid out independently (no cross-alignment), side by side
save_figure(cowplot::plot_grid(leftcol, rightcol, ncol = 2), "Fig4_ordination_alpha", width = 7.2, height = FIG_H)

# ---- numbers -------------------------------------------------------------------------
cat("species with ESD per group:", paste(names(GRP), sapply(GRP, function(g) sum(g & is.finite(esd_cell))), sep = "=", collapse = ", "), "\n")
cat(sprintf("a  PCoA1 %.1f%%, PCoA2 %.1f%%\n", expl[1], expl[2]))
cat(sprintf("a  PERMANOVA zone R2 = %.3f (P = %.4f); PERMDISP P = %.4f\n",
            pm$R2[1], pm$`Pr(>F)`[1], pdisp$tab$`Pr(>F)`[1]))
cat(sprintf("a  PCoA1 vs depth rho = %.2f (P = %.3g); PCoA2 rho = %.2f (P = %.3g)\n",
            r_pc1[["rho"]], r_pc1[["p"]], r_pc2[["rho"]], r_pc2[["p"]]))
cat("a  PCoA1 median by zone:", sprintf("%s %.3f", ZONE_CODES, tapply(sc$PCo1, sc$zone, median)[ZONE_CODES]), "\n")
cat("a  pairwise PERMANOVA (Holm):\n"); print(PW, row.names = FALSE, digits = 3)
cat("b  all species, mean by zone:\n")
print(sapply(names(MET_T), function(mt) tapply(P[[mt]][P$group == "ALL"], P$zone5[P$group == "ALL"], mean, na.rm = TRUE)), digits = 3)
cat("c  Spearman rho with depth:\n"); print(RHO[, c("range", "group", "metric", "est", "lo", "hi", "p", "n_used")], row.names = FALSE, digits = 3)
cat("b  pairwise Wilcoxon (Holm) and letters:\n"); print(LET)
cat("c  Kruskal-Wallis across 5 zones:\n"); print(KWZ, row.names = FALSE, digits = 3)
cat("median by zone (KW groups):\n")
print(do.call(rbind, lapply(names(GRP), function(g) sapply(names(MET_T), function(mt)
  sprintf("%s %s: %s", g, mt, paste(sprintf("%.3f", tapply(P[[mt]][P$group == g], P$zone5[P$group == g], median, na.rm = TRUE)), collapse = " "))))))
