# =============================================================================
#  FigS6_permdisp_nestedness.R -- Fig. S6: dispersion of nestedness among depth zones
#  (PERMDISP) and its sensitivity to single hyaline tintinnid species.
#
#  Self-contained: data/ -> statistics -> figure. Depends on functions.R and betapart.
#  The permutation tests are cached in cache/figS6_permdisp_v1.RData.
#  Output: figures/FigS6_permdisp_nestedness.png (7.2 x 3.4 in),
#          figures/tables/FigS6_stats.csv
#
#  Run from anywhere inside the repository:
#    Rscript Code/FigS6_permdisp_nestedness.R
#
#  Method (presence-absence; same groups, same distances and same test as Fig5_beta.R /
#  TableS_all.R block C')
#    - Pairwise Jaccard nestedness-resultant component (beta.jne, betapart::beta.pair)
#      of all 53 samples, square-root transformed; betadisper(type = "median") of the
#      five depth zones; permutest with 9,999 permutations, set.seed(123).
#    - a  distance of each sample to the spatial median of its depth zone for all
#         species, aloricate ciliates, tintinnids and hyaline tintinnids; box = median
#         and quartiles, points = samples (jitter, fixed seed); PERMDISP F and P in
#         the panels.
#    - b  leave-one-species-out for the 8 hyaline tintinnids: each species is removed
#         in turn, nestedness is recomputed on the remaining 7 and the PERMDISP is
#         repeated (samples left without hyaline species are dropped, n in the table).
#         Dashed line = F with all 8 species.
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(betapart))
SEED  <- 123
NPERM <- as.integer(Sys.getenv("NPERM", "9999"))

pa <- 1 * (comm > 0)
z5 <- zf(dat$zone5)
GROUPS <- list(all       = rep(TRUE, ncol(pa)),
               aloricate = tr$morphotype == "aloricate",
               tintinnid = tr$morphotype == "loricate",
               hyaline   = tr$lorica_type == "hyaline")
stopifnot(sum(GROUPS$hyaline) == 8)

# betadisper + permutest on sqrt(D); distances are returned for the boxplots
disp <- function(D, g) {
  g <- droplevels(g)
  b <- betadisper(sqrt(D), g, type = "median")
  set.seed(SEED); p <- permutest(b, permutations = NPERM)
  list(F = p$tab$F[1], P = p$tab$`Pr(>F)`[1], dist = unname(b$distances))
}

RES <- cached("figS6_permdisp_v1", list(pa, z5, GROUPS, tr$species, NPERM, SEED), {
  a <- lapply(GROUPS, function(sel) {
    D <- betapart::beta.pair(pa[, sel, drop = FALSE], index.family = "jaccard")$beta.jne
    disp(D, z5)
  })
  hy <- colnames(pa)[GROUPS$hyaline]
  b <- do.call(rbind, lapply(hy, function(sp) {
    m <- pa[, setdiff(hy, sp), drop = FALSE]; keep <- rowSums(m) > 0
    D <- betapart::beta.pair(m[keep, , drop = FALSE], index.family = "jaccard")$beta.jne
    r <- disp(D, z5[keep])
    data.frame(dropped = sp, n = sum(keep), F = r$F, P = r$P)
  }))
  list(a = a, b = b)
})

# ---- a --------------------------------------------------------------------------------------
GN <- c(all = "All species", aloricate = "Aloricate ciliates", tintinnid = "Tintinnids", hyaline = "Hyaline tintinnids")
a_df <- do.call(rbind, lapply(names(GN), function(g)
  data.frame(grp = GN[[g]], zone = z5, dist = RES$a[[g]]$dist)))
a_df$grp <- factor(a_df$grp, levels = unname(GN))
pf <- function(p) if (p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%.3f'", p)
a_lab <- do.call(rbind, lapply(names(GN), function(g)
  data.frame(grp = factor(GN[[g]], levels = unname(GN)),
             lab = sprintf("PERMDISP~italic(F) == '%.2f' * ',' ~ %s", RES$a[[g]]$F, pf(RES$a[[g]]$P)))))

theme_fig <- theme(axis.title = element_text(size = 8), axis.text = element_text(size = 6.5),
                   plot.title = element_text(face = "bold", size = 11), strip.text = element_text(size = 7),
                   plot.margin = margin(4, 5, 2, 3))
p_a <- ggplot(a_df, aes(zone, dist, fill = zone)) +
  geom_boxplot(width = .65, outlier.shape = NA, linewidth = .3, colour = "grey25", alpha = .9) +
  geom_point(position = position_jitter(width = .15, height = 0, seed = 123), size = .8, shape = 21,
             colour = "grey20", stroke = .2, alpha = .75) +
  geom_text(data = a_lab, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE, parse = TRUE,
            hjust = -0.03, vjust = 1.4, size = 2.1, colour = "grey15") +
  facet_wrap(~ grp, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = ZONE_COL, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(.03, .14))) +
  labs(x = NULL, y = "Distance to zone median (nestedness)", title = "a") +
  theme_ms + theme_fig

# ---- b --------------------------------------------------------------------------------------
Fall <- RES$a$hyaline$F
b_df <- RES$b
b_df <- b_df[order(b_df$F), ]
b_df$dropped <- factor(b_df$dropped, levels = b_df$dropped)
b_df$lab <- ifelse(b_df$P < 0.001, "P < 0.001", sprintf("P = %.3f", b_df$P))
b_df$sp <- sprintf("italic('%s')", b_df$dropped)
xr <- range(c(b_df$F, Fall))
p_b <- ggplot(b_df, aes(F, dropped)) +
  geom_vline(xintercept = Fall, linetype = "dashed", colour = "grey30", linewidth = .4) +
  geom_point(shape = 21, size = 2.2, fill = GRP3_COL[["Hyaline"]], colour = "grey15", stroke = .3) +
  geom_text(aes(label = lab), hjust = -0.2, size = 2.1, colour = "grey20") +
  annotate("text", x = Fall, y = Inf, label = sprintf("all 8: F = %.2f", Fall), hjust = 1.05, vjust = 1.5,
           size = 2.1, colour = "grey30") +
  scale_y_discrete(labels = function(x) parse(text = sprintf("italic('%s')", x))) +
  scale_x_continuous(limits = c(xr[1] - 0.3, xr[2] + 1.3), breaks = seq(0, 12, 1)) +
  labs(x = "PERMDISP F without the species", y = "Species removed", title = "b") +
  theme_ms + theme_fig + theme(axis.text.y = element_text(size = 6.5))

FIG <- wrap_elements(full = p_a) / wrap_elements(full = p_b) + plot_layout(heights = c(1, 1))
save_figure(FIG, "FigS6_permdisp_nestedness", width = FIG_W, height = 6.0, dpi = 300, pdf = FALSE)

# ---- table ---------------------------------------------------------------------------------
TAB_DIR <- here::here("figures", "tables"); dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
STAB <- rbind(
  data.frame(panel = "a", group = names(GN), dropped = NA, n = nrow(pa),
             F = sapply(RES$a, `[[`, "F"), P = sapply(RES$a, `[[`, "P")),
  data.frame(panel = "b", group = "hyaline", dropped = RES$b$dropped, n = RES$b$n, F = RES$b$F, P = RES$b$P))
STAB$nperm <- NPERM
write.csv(STAB, file.path(TAB_DIR, "FigS6_stats.csv"), row.names = FALSE)
print(STAB, row.names = FALSE, digits = 4)

# ---- check against Table S2 (C', PERMDISP, tax, jne, whole) ---------------------------------
# (TableS_all.R runs after this script; the check is skipped when TableS2.csv does not exist yet)
if (file.exists(file.path(here::here("figures", "tables"), "TableS2.csv"))) {
  t2 <- read.csv(file.path(here::here("figures", "tables"), "TableS2.csv"), check.names = FALSE)
  t2 <- t2[t2$test == "PERMDISP" & t2$distance == "tax" & t2$component == "jne" & t2$stratum == "whole", ]
  chk <- merge(STAB[STAB$panel == "a", c("group", "F", "P")], t2[c("group", "F", "P")], by = "group", suffixes = c("_S6", "_TableS2"))
  chk$match <- abs(chk$F_S6 - chk$F_TableS2) < 1e-6 & abs(chk$P_S6 - chk$P_TableS2) < 1e-9
  cat("check vs TableS2 PERMDISP:\n"); print(chk, row.names = FALSE, digits = 6)
} else cat("TableS2.csv not yet generated; check skipped\n")
