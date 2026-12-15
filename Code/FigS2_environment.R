# =============================================================================
#  FigS2_environment.R -- Fig. S2: temperature and salinity profiles of the stations.
#
#  Self-contained: data/environment.csv -> figure. Depends only on functions.R.
#  Output: figures/FigS2_environment.png (7.2 x 3.6 in), figures/tables/FigS2_stats.csv
#
#  Run from anywhere inside the repository:
#    Rscript Code/FigS2_environment.R
#
#  Method
#    - One line per station (APEI-3 and APEI-4 are two casts of one station and are
#      merged into "APEI"; 6 stations), points connected in order of depth, points
#      coloured by depth zone. Depth axis on log10(depth + 1), labelled in metres,
#      increasing downwards; dashed line = 200 m.
#    - Only the samples analysed for ciliates are shown (53); the sample without
#      ciliate reads (A5, 2,000 m) is left out (`env` as built by functions.R).
#    - No statistics in the panels; ranges and n are written to FigS2_stats.csv.
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")

stopifnot(nrow(env) == 53, !anyNA(env$Temperature), !anyNA(env$Salinity))
d <- data.frame(station = env$Station, depth = env$Depth_m, zone = zf(env$Depth_layer),
                Temperature = as.numeric(env$Temperature), Salinity = as.numeric(env$Salinity))
d <- d[order(d$station, d$depth), ]
STN <- sort(unique(d$station))
STN_LT <- setNames(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")[seq_along(STN)], STN)
STN_COL <- setNames(c("grey15", "grey35", "grey50", "grey25", "grey60", "grey40")[seq_along(STN)], STN)

theme_fig <- theme(axis.title = element_text(size = 8), axis.text = element_text(size = 6.5),
                   plot.title = element_text(face = "bold", size = 11),
                   legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5),
                   legend.key.size = unit(8, "pt"), legend.margin = margin(0, 0, 0, 0),
                   plot.margin = margin(4, 5, 2, 3))
prof <- function(v, xlab, title, show_y) {
  ggplot(d, aes(.data[[v]], depth + 1)) +
    geom_hline(yintercept = 201, linetype = "dashed", colour = "grey35", linewidth = .4) +
    geom_path(aes(group = station, linetype = station, colour = station), linewidth = .4) +
    geom_point(aes(fill = zone, shape = zone), size = 1.8, colour = "grey20", stroke = .3) +
    scale_y_log10(name = if (show_y) "Depth (m)" else NULL, trans = scales::compose_trans("log10", "reverse"),
                  breaks = c(1, 11, 51, 101, 201, 501, 1001, 5001),
                  labels = c(0, 10, 50, 100, 200, 500, 1000, 5000), expand = expansion(mult = .05)) +
    scale_linetype_manual(values = STN_LT, name = "Station") +
    scale_colour_manual(values = STN_COL, name = "Station") +
    scale_fill_manual(values = ZONE_COL, name = ZONE_LEG_TITLE, drop = FALSE) +
    scale_shape_manual(values = ZONE_SHAPE, name = ZONE_LEG_TITLE, drop = FALSE) +
    labs(x = xlab, title = title) + theme_ms + theme_fig
}
pa_ <- prof("Temperature", "Temperature (°C)", "a", TRUE)
pb_ <- prof("Salinity", "Salinity", "b", FALSE)
FIG <- (pa_ | pb_) + plot_layout(guides = "collect") & theme(legend.position = "right")
save_figure(FIG, "FigS2_environment", width = FIG_W, height = 3.6, dpi = 300, pdf = FALSE)

# ---- table ---------------------------------------------------------------------------------
TAB_DIR <- here::here("figures", "tables"); dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
STAB <- do.call(rbind, lapply(c("Temperature", "Salinity"), function(v)
  data.frame(variable = v, n = sum(is.finite(d[[v]])), n_stations = length(STN),
             min = min(d[[v]]), max = max(d[[v]]))))
write.csv(STAB, file.path(TAB_DIR, "FigS2_stats.csv"), row.names = FALSE)
print(STAB, row.names = FALSE, digits = 4)
