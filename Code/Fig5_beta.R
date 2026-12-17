# =============================================================================
#  Fig5_beta.R -- partition of taxonomic beta diversity into turnover and
#  nestedness across depth.
#
#  Self-contained: data/ -> statistics -> figure, no intermediate tables.
#  Depends only on functions.R and betapart. The permutation tests are cached
#  in cache/fig5_beta_tests_v2.RData, cache/fig5_depth_tests_v3.RData and
#  cache/fig5_b_richness_mantel_v1.RData.
#  Output: figures/Fig5_beta.{png,pdf} (7.2 x 6.0 in), figures/tables/Fig5_stats.csv,
#          Fig5_b_richness_mantel.csv, Fig5_e_station_partition.csv (+ _by_station)
#
#  Run from anywhere inside the repository:
#    Rscript Code/Fig5_beta.R
#
#  Method (presence-absence; groups: all species, aloricate, tintinnid, hyaline)
#    - Pairwise Jaccard dissimilarity split into turnover (beta.jtu) and
#      nestedness-resultant (beta.jne) components (betapart::beta.pair).
#    - a  mean turnover and nestedness of each sample against the other samples of its
#         depth zone (all species, aloricate, tintinnid); the R2 and P of the zone
#         PERMANOVA are written in the panels.
#    - b  all species: pairwise nestedness against the species-richness difference
#         |S_i - S_j| of the two samples; Spearman Mantel test, one-sided P. Nestedness
#         follows |dS| almost by construction, so b illustrates what nestedness means
#         here. (The turnover Mantel rho stays in Fig5_b_richness_mantel.csv, not plotted.)
#    - c, d  R2 of depth alone for turnover and nestedness, four groups, two blocks:
#         All depths = depth zone (adonis2(D ~ zone5), all 53 samples); <= 200 m =
#         log10(depth + 1) (only SRF and EPI occur there). c = taxonomic Jaccard;
#         d = ESD-based: phylogenetic Jaccard (betapart::phylo.beta.pair) on an UPGMA
#         tree of log10 ESD of the species with an ESD value. Stars only: * P < 0.05,
#         ** < 0.01, *** < 0.001. R2 of c and d are not compared in size (different
#         distance matrices). The Jaccard totals and the null thresholds (95th
#         percentile of R2 under free permutation of the samples) are written to
#         Fig5_stats.csv, not plotted; the Jaccard totals are reported in Table S2.
#    - e  within-station multiple-site Sorensen dissimilarity split into turnover
#         (beta.SIM) and nestedness (beta.SNE) as % of beta.SOR, mean over stations, for all
#         samples and for samples <= 200 m. (Computed within stations; station is not a
#         model term anywhere in this script.)
#    - All permutation tests: 9,999 permutations, set.seed(123) before each.
#    - All PERMANOVAs on the Jaccard matrices (total, turnover, nestedness) use
#      sqrt.dist = TRUE (square root of the dissimilarities, which makes these
#      Jaccard-type matrices Euclidean; square-rooting is the correction for
#      non-Euclidean dissimilarities listed by Legendre & Anderson, 1999). The null
#      thresholds use the same transform.
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(betapart))
SEED  <- 123
NPERM <- as.integer(Sys.getenv("NPERM", "9999"))

pa      <- 1 * (comm > 0)
station <- factor(dat$station)
z5      <- zf(dat$zone5)
GROUPS <- list(all       = rep(TRUE, ncol(pa)),
               aloricate = tr$morphotype == "aloricate",
               tintinnid = tr$morphotype == "loricate",
               hyaline   = tr$lorica_type == "hyaline")
AXES <- c("beta.jac", "beta.jtu", "beta.jne")
cat("species per group:", paste(names(GROUPS), sapply(GROUPS, sum), sep = "=", collapse = ", "), "\n")
bp <- lapply(GROUPS, function(sel) betapart::beta.pair(pa[, sel, drop = FALSE], index.family = "jaccard"))

# ---- PERMANOVA tests and permutation thresholds ---------------------------------------
# thr95: 95th percentile of R2 under free permutation of the samples; X = model matrix of the
# single term. G is Gower-centred, so the intercept column of X contributes 0 and
# sum(H * G) / tr(G) is the R2 of that term.
SQRT_DIST <- TRUE   # square-root transform of the dissimilarities (see header); same as adonis2(sqrt.dist = TRUE)
gower <- function(D) { D <- as.matrix(D); if (SQRT_DIST) D <- sqrt(D)
                       A <- -0.5 * D^2; r <- rowMeans(A)
                       A - r[row(A)] - r[col(A)] + mean(A) }
thr95 <- function(D, X) {
  G <- gower(D); tot <- sum(diag(G)); H <- tcrossprod(qr.Q(qr(X))); n <- nrow(G)
  set.seed(SEED)
  quantile(vapply(seq_len(NPERM), function(i) { p <- sample.int(n); sum(H * G[p, p]) / tot }, numeric(1)), .95, names = FALSE)
}

T5_3 <- cached("fig5_beta_tests_v2", list(pa, z5, GROUPS, NPERM, SEED, SQRT_DIST), {
  do.call(rbind, lapply(names(GROUPS), function(g) do.call(rbind, lapply(AXES, function(ax) {
    D <- bp[[g]][[ax]]
    set.seed(SEED); a1 <- adonis2(D ~ z5, permutations = NPERM, sqrt.dist = SQRT_DIST)
    data.frame(group = g, axis = ax,
               zone5_R2 = a1$R2[1], zone5_p = a1$`Pr(>F)`[1],
               zone5_thr95 = thr95(D, model.matrix(~ z5)))
  }))))
})
val  <- function(g, ax, field) T5_3[[field]][T5_3$group == g & T5_3$axis == ax]
pfmt <- function(p) if (p < 0.001) "P < 0.001" else sprintf("P = %.3f", p)

# ---- a: mean within-zone turnover and nestedness, per group ------------------------------------------
COMP_COL <- c(Turnover = "#CBD5DC", Nestedness = "#3D9CB5")
GRP_C <- c(`All species` = "grey45", Aloricate = "#2E6B8C", Tintinnid = "#8C3B2E", Hyaline = "#C98A7D")
GN <- names(GRP_C)
mean_within_zone <- function(D) {
  M <- as.matrix(D); diag(M) <- NA
  vapply(seq_len(nrow(M)), function(i) mean(M[i, z5 == z5[i]], na.rm = TRUE), numeric(1))
}
G_A <- GN[1:3]                          # a shows three groups; hyaline appears in c-e
a_df <- do.call(rbind, lapply(seq_along(G_A), function(i) {
  g <- names(GROUPS)[i]
  rbind(data.frame(grp = G_A[i], zone = z5, comp = "Turnover",   val = mean_within_zone(bp[[g]]$beta.jtu)),
        data.frame(grp = G_A[i], zone = z5, comp = "Nestedness", val = mean_within_zone(bp[[g]]$beta.jne)))
}))
a_df$grp  <- factor(a_df$grp, levels = G_A)
a_df$comp <- factor(a_df$comp, levels = c("Turnover", "Nestedness"))
a_lab <- do.call(rbind, lapply(seq_along(G_A), function(i) { g <- names(GROUPS)[i]
  data.frame(grp = G_A[i], lab = sprintf("Turnover:    R² = %.3f, %s\nNestedness: R² = %.3f, %s",
    val(g, "beta.jtu", "zone5_R2"), pfmt(val(g, "beta.jtu", "zone5_p")),
    val(g, "beta.jne", "zone5_R2"), pfmt(val(g, "beta.jne", "zone5_p")))) }))
a_lab$grp <- factor(a_lab$grp, levels = G_A)

theme_fig <- theme(plot.title = element_text(face = "bold", size = 12), plot.margin = margin(3, 4, 3, 3),
                   legend.title = element_text(size = 8), legend.text = element_text(size = 8),
                   legend.key.size = unit(10, "pt"), legend.margin = margin(t = -4, b = -2))
TXT <- 2.3
p_a <- ggplot(a_df, aes(zone, val, fill = comp)) +
  geom_boxplot(width = .62, outlier.shape = NA, linewidth = .3, colour = "grey25", position = position_dodge(width = .72)) +
  geom_point(aes(group = comp), position = position_jitterdodge(jitter.width = .18, dodge.width = .72, seed = 1238263987),
             size = .7, shape = 21, colour = "grey25", stroke = .2, alpha = .7) +
  geom_text(data = a_lab, aes(x = Inf, y = -Inf, label = lab), inherit.aes = FALSE, hjust = -0.02, vjust = 1.25,
            size = 1.65, lineheight = .95, colour = "grey20") +
  facet_wrap(~ grp, nrow = 1) +
  scale_x_discrete(limits = rev(levels(a_df$zone)), expand = expansion(add = c(.6, 1.5))) +   # headroom above SRF for the statistics
  scale_y_continuous(breaks = c(0, .2, .4, .6), expand = expansion(mult = c(.03, .05))) +
  scale_fill_manual(values = COMP_COL, name = NULL) +
  coord_flip() +
  labs(x = NULL, y = "Mean within-zone Jaccard component", title = "a") +
  theme_ms + theme_fig + theme(legend.position = "bottom", panel.grid.major.y = element_blank())

# ---- b: nestedness / turnover against species-richness difference (All species) -------------------
# Mantel (Spearman) of the pairwise component against |S_i - S_j|; permutation P is one-sided
# (positive association), so it is reported for nestedness only; turnover shows rho.
S_all <- rowSums(pa); dS <- as.dist(abs(outer(S_all, S_all, "-")))
MANTEL <- cached("fig5_b_richness_mantel_v1", list(pa, SEED, NPERM), {
  do.call(rbind, lapply(c("beta.jne", "beta.jtu"), function(ax) {
    set.seed(SEED); m <- vegan::mantel(bp$all[[ax]], dS, method = "spearman", permutations = NPERM)
    data.frame(component = ax, rho = m$statistic, P_one_sided = m$signif) }))
})
b_df <- data.frame(dS = as.vector(dS), D = as.vector(bp$all$beta.jne))
mj <- MANTEL[MANTEL$component == "beta.jne", ]
b_lab <- sprintf("Mantel ρ = %+.2f, %s", mj$rho, pfmt(mj$P_one_sided))
p_b <- ggplot(b_df, aes(dS, D)) +
  geom_point(position = position_jitter(width = .25, height = 0, seed = 2098159268), size = .5, alpha = .22, colour = "#3D9CB5") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = .8, colour = "#2A7F98") +
  annotate("text", x = Inf, y = 1.0, label = b_lab, hjust = 1.02, size = TXT, colour = "#2A7F98") +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, .25)) +
  labs(x = "Richness difference, |ΔS|", y = "Pairwise nestedness", title = "b") +
  theme_ms + theme_fig


# ---- depth tests: depth zone (all samples) and log10(depth + 1) (<= 200 m) ----------------------
# layer tax = taxonomic Jaccard; esd_tree = phylogenetic Jaccard on an UPGMA tree of log10 ESD of all
# species with an ESD value.
# scope zone: adonis2(D ~ zone5), all samples; scope le200: adonis2(D ~ log10(depth + 1)), samples <= 200 m
# (only SRF and EPI occur there, so the continuous depth term is used).
photic <- dat$depth <= 200
esd_sp <- setNames(tr$ESD_um, tr$species)
depth_test <- function(D, x) {   # R2 and P of one term (factor or numeric) alone, and its null threshold
  Dm <- as.matrix(D)
  if (all(Dm[lower.tri(Dm)] == 0) || length(unique(x)) < 2) return(c(R2 = NA, p = NA, thr95 = NA))
  set.seed(SEED); a <- adonis2(D ~ x, permutations = NPERM, sqrt.dist = SQRT_DIST)
  c(R2 = a$R2[1], p = a$`Pr(>F)`[1], thr95 = thr95(D, model.matrix(~ x)))
}
SCOPES <- list(zone = rep(TRUE, nrow(pa)), le200 = photic)
DEPTH_TESTS <- cached("fig5_depth_tests_v3", list(pa, dat$depth, z5, GROUPS, esd_sp, NPERM, SEED, SQRT_DIST), {
  rows <- list()
  for (sc in names(SCOPES)) for (g in names(GROUPS)) {
    sm <- SCOPES[[sc]]
    x_all <- if (sc == "zone") z5[sm] else log10(dat$depth[sm] + 1)
    PA0 <- pa[sm, GROUPS[[g]], drop = FALSE]; PA0 <- PA0[, colSums(PA0) > 0, drop = FALSE]
    for (layer in c("tax", "esd_tree")) {
      sp <- colnames(PA0)
      if (layer != "tax") sp <- sp[is.finite(esd_sp[sp])]
      PA_l <- PA0[, sp, drop = FALSE]; keep <- rowSums(PA_l) > 0
      ok <- length(sp) >= 2 && sum(keep) >= 3 && (layer == "tax" || length(unique(esd_sp[sp])) >= 2)
      if (ok) {
        PA_l <- PA_l[keep, , drop = FALSE]
        if (layer == "tax") { bpl <- betapart::beta.pair(PA_l, index.family = "jaccard"); pre <- "beta." }
        else {
          tree <- ape::as.phylo(hclust(dist(log10(esd_sp[sp])), method = "average"))
          bpl <- betapart::phylo.beta.pair(PA_l, tree, index.family = "jaccard"); pre <- "phylo.beta."
        }
      }
      for (comp in c("jac", "jtu", "jne")) {
        r <- if (ok) depth_test(bpl[[paste0(pre, comp)]], x_all[keep]) else c(R2 = NA, p = NA, thr95 = NA)
        rows[[length(rows) + 1]] <- data.frame(scope = sc, layer = layer, group = g, axis = comp,
          R2 = unname(r["R2"]), p = unname(r["p"]), thr95 = unname(r["thr95"]),
          n_samples = if (ok) sum(keep) else NA, n_species = length(sp))
      }
    }
  }
  do.call(rbind, rows)
})

# ---- c, d: depth R2 (PERMANOVA) of turnover and nestedness, stars only --------------------------------------
SCOPE_LAB <- c("All depths", "≤200 m")
GLAB <- c(all = "All species", aloricate = "Aloricate", tintinnid = "Tintinnid", hyaline = "Hyaline")
glev <- function(x) factor(x, levels = rev(names(GLAB)), labels = rev(unname(GLAB)))
LINE_COL <- c(Turnover = "#8FA3AE", Nestedness = "#3D9CB5")
COMPLEV <- c("Nestedness", "Turnover")        # Turnover drawn on top within each group
res <- DEPTH_TESTS[DEPTH_TESTS$layer %in% c("tax", "esd_tree") & DEPTH_TESTS$axis %in% c("jtu", "jne"), ]
res$scope <- factor(res$scope, levels = c("zone", "le200"), labels = SCOPE_LAB)
res$group <- glev(res$group)
res$comp  <- factor(res$axis, levels = c("jne", "jtu"), labels = COMPLEV)
res$star  <- ifelse(is.na(res$p), "", ifelse(res$p < .001, "***", ifelse(res$p < .01, "**", ifelse(res$p < .05, "*", ""))))
res$R2p   <- pmax(res$R2, 0)

# ---- e: within-station multiple-site Sorensen partition, four groups ----------------------------------------
# Computed within stations (station is not a model term anywhere in this script); mean over stations.
STRAT <- list(pooled = rep(TRUE, nrow(pa)), photic = photic)
rows <- list()
for (stl in names(STRAT)) for (g in names(GROUPS)) for (stn in unique(as.character(station))) {
  sel <- STRAT[[stl]] & (as.character(station) == stn)
  if (sum(sel) < 2) next
  m <- pa[sel, GROUPS[[g]], drop = FALSE]; m <- m[, colSums(m) > 0, drop = FALSE]
  if (ncol(m) < 2) next
  b <- betapart::beta.multi(betapart::betapart.core(m), index.family = "sorensen")
  if (!is.finite(b$beta.SOR) || b$beta.SOR == 0) next
  rows[[length(rows) + 1]] <- data.frame(stratum = stl, group = g, station = stn, SOR = b$beta.SOR,
    Turnover = 100 * b$beta.SIM / b$beta.SOR, Nestedness = 100 * b$beta.SNE / b$beta.SOR)
}
PS <- do.call(rbind, rows)
CS <- aggregate(cbind(Turnover, Nestedness, SOR) ~ stratum + group, PS, mean)
CS$n_station <- as.vector(table(PS$stratum, PS$group)[cbind(CS$stratum, CS$group)])
st <- rbind(data.frame(CS[c("stratum", "group")], comp = "Turnover", pct = CS$Turnover),
            data.frame(CS[c("stratum", "group")], comp = "Nestedness", pct = CS$Nestedness))
st$scope <- factor(st$stratum, levels = c("pooled", "photic"), labels = SCOPE_LAB)
st$group <- glev(st$group); st$comp <- factor(st$comp, levels = COMPLEV)
st$col <- "Within station"

base_theme <- function(first) theme_ms + theme_fig + theme(
  panel.grid.major.y = element_blank(), strip.placement = "outside",
  strip.text.y.left = if (first) element_text(angle = 90, size = 7.5) else element_blank(),
  strip.background.y = if (first) element_rect(fill = "grey92", colour = NA) else element_blank(),
  strip.background.x = element_rect(fill = "grey92", colour = NA),
  axis.text.y = if (first) element_text(size = 8) else element_blank(),
  axis.ticks.y = if (first) element_line() else element_blank())
mk <- function(layer_, title, first, collab) {
  d <- res[res$layer == layer_, ]; d$col <- collab
  ggplot(d, aes(R2p, group, fill = comp)) +
    geom_linerange(aes(xmin = 0, xmax = R2p, colour = comp), linewidth = .7, position = position_dodge(width = .7)) +
    geom_point(shape = 21, size = 2, stroke = .3, colour = "grey20", position = position_dodge(width = .7)) +
    geom_text(aes(label = star), hjust = -0.3, vjust = .75, size = 3.2, colour = "grey15", position = position_dodge(width = .7)) +
    facet_grid(scope ~ col, switch = "y") +
    scale_fill_manual(values = COMP_COL, breaks = c("Turnover", "Nestedness"), name = NULL) +
    scale_colour_manual(values = LINE_COL, breaks = c("Turnover", "Nestedness"), name = NULL) +
    scale_x_continuous(breaks = c(0, .1, .2, .3), expand = expansion(mult = c(0.02, 0.2))) +
    labs(x = expression(R^2), y = NULL, title = title) + base_theme(first)
}
p_c <- mk("tax", "c", TRUE, "Taxonomic")
p_d <- mk("esd_tree", "d", FALSE, "ESD-based") + guides(fill = "none", colour = "none")
p_e <- ggplot(st, aes(pct, group, fill = comp)) +
  geom_col(width = .78, colour = "white", linewidth = .3) +
  facet_grid(scope ~ col, switch = "y") +
  scale_fill_manual(values = COMP_COL, breaks = c("Turnover", "Nestedness"), name = NULL) +
  scale_x_continuous(breaks = c(0, 100), expand = expansion(mult = c(0, .02))) +
  labs(x = "% Sørensen β", y = NULL, title = "e") + base_theme(FALSE) + guides(fill = "none")

# ---- assemble: row 1 = a, b; row 2 = c, d, e (7.2 x 6.0 in); rows wrapped so a's axis does not shift row 2 -----
row1 <- (p_a + theme(legend.position = "none") | p_b) + plot_layout(widths = c(2.7, 0.9))
row2 <- (p_c | p_d | p_e) + plot_layout(widths = c(1.25, .85, .4), guides = "collect") & theme(legend.position = "bottom")
FIG <- wrap_elements(full = row1) / wrap_elements(full = row2) + plot_layout(heights = c(.78, 1))
save_figure(FIG, "Fig5_beta", width = 7.2, height = 6.0)   # PNG + PDF

# ---- tables --------------------------------------------------------------------------------
# Fig5_stats.csv holds every test (tax / esd_tree x zone / le200 x jac / jtu / jne);
# panel marks what is plotted (c, d); the Jaccard totals are not plotted and are reported in Table S2.
TAB_DIR <- here::here("figures", "tables"); dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
STAB <- data.frame(panel = ifelse(DEPTH_TESTS$layer == "tax", "c", "d"), DEPTH_TESTS[c("layer", "scope", "group")],
  component = DEPTH_TESTS$axis,
  term = ifelse(DEPTH_TESTS$scope == "zone", "zone5 (alone), all samples", "log10(depth+1) (alone), <=200 m"),
  DEPTH_TESTS[c("R2", "p", "thr95", "n_samples", "n_species")])
names(STAB)[names(STAB) == "p"] <- "P"
STAB$panel[STAB$component == "jac"] <- "S3 only"
write.csv(STAB, file.path(TAB_DIR, "Fig5_stats.csv"), row.names = FALSE)
write.csv(data.frame(panel = "b", group = "all", MANTEL, n_pairs = length(dS), note = "Spearman Mantel of pairwise component vs |delta S|; P is one-sided (positive association), NPERM permutations"),
          file.path(TAB_DIR, "Fig5_b_richness_mantel.csv"), row.names = FALSE)
write.csv(CS, file.path(TAB_DIR, "Fig5_e_station_partition.csv"), row.names = FALSE)
write.csv(PS, file.path(TAB_DIR, "Fig5_e_station_partition_by_station.csv"), row.names = FALSE)

# ---- numbers -------------------------------------------------------------------------------
print(T5_3, row.names = FALSE, digits = 3)
print(DEPTH_TESTS, row.names = FALSE, digits = 3)
print(CS, row.names = FALSE, digits = 3)
print(MANTEL, row.names = FALSE, digits = 4)
