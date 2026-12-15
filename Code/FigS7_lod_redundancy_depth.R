# =============================================================================
#  FigS7_lod_redundancy_depth.R -- Fig. S7: tintinnid species richness, occupied LOD
#  size-classes and redundancy against depth; detection frequency by depth zone.
#
#  Self-contained: data/ -> counts -> figure. Depends only on functions.R.
#  No resampling and no null model (direct counts, as Fig. 7).
#  Output: figures/FigS7_lod_redundancy_depth.png (7.2 x 7.5 in),
#          figures/tables/FigS7_stats.csv
#
#  Run from anywhere inside the repository:
#    Rscript Code/FigS7_lod_redundancy_depth.R
#
#  Method (presence-absence of the 19 tintinnid species with an LOD; ten LOD size-classes,
#  same definitions as Fig7_tintinnid_lod.R)
#    - a  per sample: tintinnid species richness (SR), occupied LOD size-classes (SC),
#         redundancy R = SR - SC and %R = 100 R / SR against depth (log10(depth + 1) axis,
#         labels in metres). Spearman rho and P (whole water column, <= 200 m, > 200 m)
#         in the panels; dashed line = 200 m. Every sample holds >= 1 of the 19 species,
#         so %R is defined for all 53 samples.
#    - b  detection frequency of each tintinnid in the five depth zones (% of the samples
#         of the zone in which the species was detected), hyaline and agglutinated
#         species separately, ordered by LOD within each block.
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")

strata <- function(d, st) switch(st, whole = rep(TRUE, length(d)), le200 = d <= 200, gt200 = d > 200)

lodsp <- which(tr$morphotype == "loricate" & !is.na(tr$LOD_size_class) & tr$LOD_size_class != "")
stopifnot(length(lodsp) == 19)
lod_um  <- as.numeric(tr$LOD_um[lodsp])
lod_cls <- tr$LOD_size_class[lodsp]
Plod  <- (comm[, lodsp, drop = FALSE] > 0) * 1
npres <- rowSums(Plod); stopifnot(all(npres > 0))
occ_sc <- function(p) length(unique(lod_cls[p > 0]))
SB <- data.frame(sample = dat$sample, depth = dat$depth, zone = zf(dat$zone5), SR = npres,
                 SC = apply(Plod, 1, occ_sc))
SB$R <- SB$SR - SB$SC; SB$pctR <- 100 * SB$R / SB$SR

# ---- a ---------------------------------------------------------------------------------------
VARS <- c(SR = "Tintinnid SR", SC = "Occupied LOD size-classes", R = "Redundant species (R)", pctR = "%R (R / SR × 100)")
ST <- c(whole = "Full-depth", le200 = "≤200 m", gt200 = ">200 m")
COR <- do.call(rbind, lapply(names(VARS), function(v) do.call(rbind, lapply(names(ST), function(s) {
  k <- strata(SB$depth, s); r <- sp_cor(SB[[v]][k], log10(SB$depth[k] + 1))
  data.frame(var = v, stratum = s, n = r[["n"]], rho = r[["rho"]], P = r[["p"]]) }))))
fmtP <- function(p) if (p < 0.001) "P < 0.001" else sprintf("P = %.3f", p)
COR$lab <- sprintf("%s: ρ = %+.2f, %s", unname(ST[COR$stratum]), COR$rho, sapply(COR$P, fmtP))

theme_fig <- theme(axis.title = element_text(size = 8), axis.text = element_text(size = 6.5),
                   plot.title = element_text(face = "bold", size = 11), strip.text = element_text(size = 7),
                   legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5),
                   legend.key.size = unit(8, "pt"), legend.margin = margin(0, 0, 0, 0),
                   plot.margin = margin(4, 5, 2, 3))
panel_a <- function(v, title) {
  rng <- range(SB[[v]]); span <- diff(rng)
  lab <- COR[COR$var == v, ]
  lab$y <- rng[2] + span * (0.62 - 0.17 * (seq_len(3) - 1))   # three rows above the data
  ggplot(SB, aes(depth + 1, .data[[v]])) +
    annotate("segment", x = 201, xend = 201, y = -Inf, yend = rng[2] + span * .08, linetype = "dashed", colour = "grey35", linewidth = .4) +
    geom_point(aes(fill = zone, shape = zone), size = 1.7, colour = "grey20", stroke = .25, alpha = .85) +
    geom_text(data = lab, aes(x = 1, y = y, label = lab), inherit.aes = FALSE, hjust = 0, size = 1.8, colour = "grey15") +
    scale_x_log10(name = "Depth (m)", breaks = c(1, 11, 101, 1001, 5001), labels = c(0, 10, 100, 1000, 5000),
                  expand = expansion(mult = .05)) +
    scale_y_continuous(name = unname(VARS[v]), breaks = scales::breaks_pretty(4)) +
    coord_cartesian(ylim = c(rng[1] - span * .05, rng[2] + span * .78)) +
    scale_fill_manual(values = ZONE_COL, name = ZONE_LEG_TITLE, drop = FALSE) +
    scale_shape_manual(values = ZONE_SHAPE, name = ZONE_LEG_TITLE, drop = FALSE) +
    labs(title = title) + theme_ms + theme_fig
}
pa_ <- (panel_a("SR", "a") | panel_a("SC", "") | panel_a("R", "") | panel_a("pctR", "")) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

# ---- b ---------------------------------------------------------------------------------------
nz <- table(dat$zone5)[ZONE_CODES]
sp_nm <- colnames(Plod)
HM <- do.call(rbind, lapply(ZONE_CODES, function(z) data.frame(species = sp_nm, zone = z,
  freq = 100 * colMeans(Plod[dat$zone5 == z, , drop = FALSE]), n = sum(dat$zone5 == z))))
meta <- data.frame(species = sp_nm, LOD = lod_um,
                   type = ifelse(tr$lorica_type[lodsp] == "hyaline", "Hyaline", "Agglutinated"))
stopifnot(sum(meta$type == "Hyaline") == 8, sum(meta$type == "Agglutinated") == 11)
HM <- merge(HM, meta, by = "species")
HM$type <- factor(HM$type, levels = c("Hyaline", "Agglutinated"))
ord <- meta[order(meta$type != "Hyaline", meta$LOD), ]
mklab <- function(sp, lod) sprintf("italic('%s')~'(%.1f)'", sp, lod)
HM$ylab <- factor(mklab(HM$species, HM$LOD), levels = rev(mklab(ord$species, ord$LOD)))
HM$zone <- factor(HM$zone, levels = ZONE_CODES)
HM$txt <- sprintf("%.0f", HM$freq)
HM_COL <- c("#FFFFFF", "#F2DAD3", "#D9A193", "#B4685A", unname(GRP3_COL[["Hyaline"]]))
p_b <- ggplot(HM, aes(zone, ylab, fill = freq)) +
  geom_tile(colour = "white", linewidth = .5) +
  geom_text(aes(label = txt, colour = freq > 55), size = 2.0) +
  facet_grid(type ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradientn(colours = HM_COL, limits = c(0, 100), breaks = c(0, 25, 50, 75, 100),
                       name = "Detection frequency (%)",
                       guide = guide_colourbar(barwidth = unit(6, "lines"), barheight = unit(.45, "lines"), title.vjust = 1)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"), guide = "none") +
  scale_x_discrete(labels = sprintf("%s (n=%d)", ZONE_CODES, as.integer(nz)), expand = c(0, 0)) +
  scale_y_discrete(labels = function(x) parse(text = x), expand = c(0, 0)) +
  labs(x = "Depth zone", y = "Species (LOD, µm)", title = "b") +
  theme_ms + theme_fig + theme(panel.grid = element_blank(), panel.border = element_blank(), axis.ticks = element_blank(),
                               strip.placement = "outside", strip.text.y.left = element_text(angle = 90, size = 7),
                               axis.text.y = element_text(size = 6.5), legend.position = "bottom")

FIG <- wrap_elements(full = pa_) / wrap_elements(full = p_b) + plot_layout(heights = c(1, 2.4))
save_figure(FIG, "FigS7_lod_redundancy_depth", width = FIG_W, height = 7.5, dpi = 300, pdf = FALSE)

# ---- table and check against Fig7_additional_stats ---------------------------------------------
TAB_DIR <- here::here("figures", "tables"); dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
SOUT <- rbind(
  data.frame(panel = "a", item = paste("Spearman rho with log10(depth+1):", COR$var), stratum = COR$stratum, n = COR$n, estimate = COR$rho, P = COR$P),
  data.frame(panel = "b", item = paste("detection frequency (%):", HM$species), stratum = as.character(HM$zone), n = HM$n,
             estimate = HM$freq, P = NA))
write.csv(SOUT, file.path(TAB_DIR, "FigS7_stats.csv"), row.names = FALSE)

# (TableS_all.R runs after this script; the check is skipped when Fig7_additional_stats.csv does not exist yet)
if (file.exists(file.path(TAB_DIR, "Fig7_additional_stats.csv"))) {
  f7 <- read.csv(file.path(TAB_DIR, "Fig7_additional_stats.csv"), check.names = FALSE)
  ref <- rbind(f7[f7$block == "SR/SC/R vs depth", ], f7[f7$item == "%R rho with depth", ])
  ref$var <- ifelse(grepl("%R", ref$item), "pctR", sub(".*: ", "", ref$item))
  chk <- merge(COR[c("var", "stratum", "n", "rho", "P")], ref[c("var", "stratum", "n", "estimate", "P")],
               by = c("var", "stratum"), suffixes = c("_S7", "_Fig7"))
  chk$match <- chk$n_S7 == chk$n_Fig7 & abs(chk$rho - chk$estimate) < 1e-6 & abs(chk$P_S7 - chk$P_Fig7) < 1e-7
  cat("check vs Fig7_additional_stats.csv (rows matched:", nrow(chk), "of", nrow(COR), "; all match:", all(chk$match), ")\n")
  print(chk, row.names = FALSE, digits = 5)
} else cat("Fig7_additional_stats.csv not yet generated; check skipped\n")
