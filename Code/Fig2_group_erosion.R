# =============================================================================
#  Fig2_group_erosion.R -- composition and richness of aloricate, hyaline and
#  agglutinated ciliates across depth.
#
#  Self-contained: data/ -> statistics -> figure, no intermediate tables.
#  Depends only on functions.R.
#  Output: figures/Fig2_group_erosion.{png,pdf}  (PDF only when FREEZE <- TRUE)
#          figures/tables/Fig2_stats_*.csv
#
#  Run from anywhere inside the repository:
#    Rscript Code/Fig2_group_erosion.R
#
#  Method
#    - Unit = sample (n = 53), equal weights; relative abundance = share of the
#      sample's ciliate reads (rarefied table); richness = species detected.
#    - a  mean relative abundance per depth zone; All = all samples.
#    - b  species detected in each depth zone (samples pooled; counts depend on the
#         number of samples per zone); All = species pool (59).
#    - c  Spearman rho of relative abundance and of richness with depth, for all
#         samples, samples <= 200 m (n = 28) and samples > 200 m (n = 25).
#    - Printed / saved: Mann-Whitney tests between samples <= 200 m and > 200 m
#      (descriptive, uncorrected, 6 tests).
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(ggpattern))

FREEZE <- TRUE    # TRUE: PNG + PDF; FALSE: PNG only

se <- function(x) if (length(x) < 2) NA_real_ else stats::sd(x) / sqrt(length(x))
RHO <- "ρ"; LE200 <- "≤200 m"; MINUS <- "−"

# ---- groups and per-sample values ---------------------------------------------
dat$zone5 <- zf(dat$zone5)
rel <- comm / rowSums(comm)

group_levels  <- c("Aloricate", "Hyaline", "Agglutinated")
species_group <- ifelse(tr$morphotype != "loricate", "Aloricate",
                        ifelse(tr$lorica_type == "hyaline", "Hyaline", "Agglutinated"))
stopifnot(identical(as.integer(table(factor(species_group, levels = group_levels))),
                    c(40L, 8L, 11L)))

group_share    <- sapply(group_levels, function(g) rowSums(rel[, species_group == g, drop = FALSE]))
group_richness <- sapply(group_levels, function(g) rowSums(comm[, species_group == g, drop = FALSE] > 0))
group_col     <- GRP3_COL[group_levels]
group_pattern <- GRP3_PATT[group_levels]

# ---- shared bar styling -------------------------------------------------------
col_bars <- function(width, legend = TRUE) list(
  geom_col_pattern(width = width, colour = "white", linewidth = .35,
                   pattern_fill = "white", pattern_colour = NA,
                   pattern_density = .32, pattern_spacing = .03,
                   pattern_angle = 45, pattern_key_scale_factor = .55,
                   position = position_stack(reverse = TRUE)),
  scale_fill_manual(values = group_col, name = NULL,
                    guide = if (legend) guide_legend(order = 1, override.aes = list(
                      pattern = unname(group_pattern), colour = "grey35")) else "none"),
  scale_pattern_manual(values = c(stripe = "stripe", none = "none"), guide = "none"))

theme_fig <- theme(legend.title = element_text(size = 8), legend.text = element_text(size = 8),
                   legend.key.size = unit(10, "pt"), plot.title = element_text(face = "bold", size = 12))
strip_fmt <- theme(strip.background = element_rect(fill = "grey94", colour = NA),
                   strip.text = element_text(face = "bold", size = 7))

# ---- a, b, c: horizontal stacked bars; All on top, then SRF ... ABY -------------
YPOS <- c(All = 6.5, SRF = 5, EPI = 4, MESO = 3, BAT = 2, ABY = 1)
y_axis <- function(show) list(
  scale_y_continuous(breaks = YPOS, labels = names(YPOS), expand = expansion(add = c(.55, .55))),
  geom_hline(yintercept = 5.75, colour = "grey60", linewidth = .3),
  if (!show) theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()))
finish <- function(z) {
  z$ypos  <- YPOS[as.character(z$x)]
  z$group <- factor(z$group, levels = group_levels)
  z$patt  <- group_pattern[as.character(z$group)]
  z
}
zone_value <- function(f_all, f_zone) {
  out <- rbind(data.frame(x = "All", group = group_levels, val = f_all()),
               do.call(rbind, lapply(ZONE_CODES, function(zn)
                 data.frame(x = zn, group = group_levels, val = f_zone(dat$zone5 == zn)))))
  finish(out)
}
# a: mean relative abundance (%), equal weight per sample
zone_share <- zone_value(function() 100 * colMeans(group_share),
                         function(i) 100 * colMeans(group_share[i, , drop = FALSE]))
# b: mean species richness per sample
zone_rich <- zone_value(function() colMeans(group_richness),
                        function(i) colMeans(group_richness[i, , drop = FALSE]))
# c: species detected in the zone (samples pooled), All = species pool
detected <- function(i) vapply(group_levels, function(g)
  sum(colSums(comm[i, species_group == g, drop = FALSE]) > 0), numeric(1))
zone_det <- zone_value(function() detected(rep(TRUE, nrow(dat))), detected)
stopifnot(identical(zone_det$val[zone_det$x == "All"], c(40, 8, 11)))

hbar <- function(legend) list(
  geom_col_pattern(width = .72, colour = "white", linewidth = .35, orientation = "y",
                   pattern_fill = "white", pattern_colour = NA,
                   pattern_density = .32, pattern_spacing = .03,
                   pattern_angle = 45, pattern_key_scale_factor = .55,
                   position = position_stack(reverse = TRUE)),
  scale_fill_manual(values = group_col, name = NULL,
                    guide = if (legend) guide_legend(order = 1, override.aes = list(
                      pattern = unname(group_pattern), colour = "grey35")) else "none"),
  scale_pattern_manual(values = c(stripe = "stripe", none = "none"), guide = "none"))
bar_labels <- function(d, min_val, fmt, size = 2.1) {
  d <- d[order(d$ypos, d$group), ]
  d$xmid <- ave(d$val, d$ypos, FUN = function(v) cumsum(v) - v / 2)
  d$lab  <- ifelse(d$val >= min_val, sprintf(fmt, d$val), "")
  list(geom_text(data = subset(d, group != "Agglutinated"), aes(x = xmid, y = ypos, label = lab),
                 inherit.aes = FALSE, colour = "white", size = size),
       geom_label(data = subset(d, group == "Agglutinated" & lab != ""), aes(x = xmid, y = ypos, label = lab),
                  inherit.aes = FALSE, colour = group_col[["Agglutinated"]], fill = "white", linewidth = 0,
                  label.padding = unit(1, "pt"), size = size, show.legend = FALSE))
}
bar_theme <- theme(panel.grid.major.y = element_blank(), plot.margin = margin(4, 12, 2, 3))

p_a <- ggplot(zone_share, aes(x = val, y = ypos, fill = group, pattern = patt)) +
  hbar(TRUE) + bar_labels(zone_share, 8, "%.0f%%") + y_axis(TRUE) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = expansion(mult = c(0, 0))) +
  labs(x = "Mean relative abundance (%)", y = "Depth zone", title = "a") +
  theme_ms + theme_fig + bar_theme

p_b <- ggplot(zone_rich, aes(x = val, y = ypos, fill = group, pattern = patt)) +
  hbar(FALSE) + y_axis(FALSE) +
  scale_x_continuous(limits = c(0, 27), breaks = c(0, 10, 20), expand = expansion(mult = c(0, 0))) +
  labs(x = "Mean richness per sample", y = NULL, title = "b") +
  theme_ms + theme_fig + bar_theme + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

p_c <- ggplot(zone_det, aes(x = val, y = ypos, fill = group, pattern = patt)) +
  hbar(FALSE) + y_axis(FALSE) +
  scale_x_continuous(limits = c(0, 62), breaks = c(0, 20, 40, 60), expand = expansion(mult = c(0, 0))) +
  labs(x = "Species detected", y = NULL, title = "c") +
  theme_ms + theme_fig + bar_theme + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
# ---- d: Spearman rho with depth; groups side by side, depth ranges stacked ----
scope_levels <- c("All depths", LE200, ">200 m")
scope_idx <- list(rep(TRUE, nrow(dat)), dat$depth <= 200, dat$depth > 200)
scope_n   <- vapply(scope_idx, sum, integer(1))
metric_levels <- c("Relative abundance", "Species richness")

depth_effect <- do.call(rbind, lapply(seq_along(scope_levels), function(i) {
  idx <- scope_idx[[i]]
  do.call(rbind, lapply(seq_along(group_levels), function(k) {
    s <- sp_cor(group_share[idx, k], dat$depth[idx])
    r <- sp_cor(group_richness[idx, k], dat$depth[idx])
    data.frame(scope = scope_levels[i], n = scope_n[i], group = group_levels[k], metric = metric_levels,
               rho = unname(c(s["rho"], r["rho"])), p = unname(c(s["p"], r["p"])))
  }))
}))
depth_effect$scope   <- factor(depth_effect$scope, levels = scope_levels)
depth_effect$metric  <- factor(depth_effect$metric, levels = metric_levels)
depth_effect$group_f <- factor(depth_effect$group, levels = group_levels)
depth_effect$sig     <- depth_effect$p < .05
depth_effect$ypos    <- (4 - as.integer(depth_effect$scope)) + c(.2, -.2)[as.integer(depth_effect$metric)]
depth_effect$fill_col <- ifelse(depth_effect$sig, group_col[as.character(depth_effect$group)], "white")
depth_effect$label <- paste0(sprintf("%+.2f", depth_effect$rho),
  ifelse(depth_effect$p < .001, "***", ifelse(depth_effect$p < .01, "**", ifelse(depth_effect$p < .05, "*", ""))))
depth_effect$label <- sub("-", MINUS, depth_effect$label, fixed = TRUE)

p_d <- ggplot(depth_effect, aes(y = ypos, colour = group_f)) +
  geom_hline(yintercept = c(1.5, 2.5), colour = "grey85", linewidth = .3) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = .4) +
  geom_segment(aes(x = 0, xend = rho, yend = ypos), linewidth = .55) +
  geom_point(aes(x = rho, fill = fill_col, shape = metric), size = 2.2, stroke = .55) +
  geom_text(aes(x = rho, label = label, hjust = ifelse(rho >= 0, -.25, 1.25)), size = 2.05, show.legend = FALSE) +
  facet_grid(. ~ group_f) +
  scale_colour_manual(values = group_col, guide = "none") +
  scale_fill_identity(guide = "none") +
  scale_shape_manual(values = setNames(c(21, 23), metric_levels), name = NULL,
                     guide = guide_legend(order = 2, override.aes = list(fill = "grey70", colour = "grey35"))) +
  scale_x_continuous(limits = c(-.85, .85), breaks = c(-.6, -.3, 0, .3, .6), expand = expansion(mult = 0),
                     labels = function(x) sub("-", MINUS, format(x), fixed = TRUE)) +
  scale_y_continuous(breaks = 3:1, labels = scope_levels, limits = c(.5, 3.5), expand = expansion(mult = 0)) +
  labs(x = paste0("Spearman ", RHO, " with depth (m)"), y = NULL, title = "d") +
  theme_ms + theme_fig + strip_fmt +
  theme(panel.grid.major.y = element_blank(), plot.margin = margin(4, 5, 2, 3))

# ---- samples <= 200 m vs > 200 m: Mann-Whitney (descriptive) ------------------
lo <- dat$depth <= 200
mw <- do.call(rbind, lapply(seq_along(group_levels), function(k) do.call(rbind, lapply(
  c("Relative abundance (%)", "Species richness"), function(m) {
    v <- if (m == "Species richness") group_richness[, k] else 100 * group_share[, k]
    data.frame(group = group_levels[k], metric = m, mean_le200 = mean(v[lo]), mean_gt200 = mean(v[!lo]),
               mw_p = suppressWarnings(wilcox.test(v[lo], v[!lo], exact = FALSE)$p.value))
  }))))

# ---- assemble -----------------------------------------------------------------
fig_group_erosion <- ((p_a | p_b | p_c) / p_d) +
  plot_layout(heights = c(1, 1.1), guides = "collect") & theme(legend.position = "bottom", legend.box = "horizontal")
ggsave(file.path(FIG_DIR, "Fig2_group_erosion.png"), fig_group_erosion, width = 7.2, height = 5.4, dpi = 400)
if (FREEZE)
  ggsave(file.path(FIG_DIR, "Fig2_group_erosion.pdf"), fig_group_erosion, device = grDevices::cairo_pdf,
         width = 7.2, height = 5.4)

dir.create(file.path(FIG_DIR, "tables"), showWarnings = FALSE)
utils::write.csv(data.frame(panel = "d", depth_effect[, c("group", "metric", "scope", "n", "rho", "p")]),
                 file.path(FIG_DIR, "tables", "Fig2_stats_depth_rho.csv"), row.names = FALSE)
utils::write.csv(mw, file.path(FIG_DIR, "tables", "Fig2_stats_le200_vs_gt200.csv"), row.names = FALSE)

print(depth_effect[, c("group", "metric", "scope", "n", "rho", "p")], row.names = FALSE, digits = 3)
print(mw, row.names = FALSE, digits = 3)
