# =============================================================================
#  Fig3_composition.R -- species filtering by occupancy and size structure across depth.
#
#  Self-contained: data/ -> statistics -> figure, no intermediate tables.
#  Depends only on functions.R (and ggrepel for the numbered labels in a).
#  Output: figures/Fig3_composition.{pdf,png}
#          figures/tables/Fig3_stats.csv, figures/tables/Fig3_core_species_key.csv
#
#  Run from anywhere inside the repository:
#    Rscript Code/Fig3_composition.R
#
#  Method
#    - Species classes by occupancy (share of the 53 samples with the species detected,
#      rarefied table): core >= 90 %, satellite <= 10 %, intermediate in between
#      (conventional cut-offs, not literature thresholds). Relative abundance = within-sample
#      share of reads; mean over samples.
#    - Presence-absence (PA) is the main basis; relative abundance (RA, reads) enters c and f only.
#    - a  mean relative abundance x occupancy of the 59 species (colour = class, shape = lorica type);
#         the six core species are numbered by mean relative abundance (key in Fig3_core_species_key.csv).
#         Spearman rho of log10 mean relative abundance with occupancy.
#    - b  per-sample proportion of species (richness share) of each class in the five depth zones
#         (mean); ribbons join the stacks; Kruskal-Wallis across zones per class.
#    - c  per-sample relative abundance (reads) of each class in the five zones (mean); same layout.
#    - d  detection frequency of each species in <= 200 m and > 200 m samples (thin lines = species,
#         thick line = class mean); paired Wilcoxon signed-rank test per class.
#    - e  ESD of the species detected in each zone (PA; half violin + points, colour = class,
#         shape = lorica type; species without an ESD are not shown) and the sample-level median ESD of
#         the detected species (white diamond +- SE, line); Kruskal-Wallis of the sample medians.
#    - f  abundance-weighted geometric-mean ESD of each sample against depth, all depths; the fit
#         (lm on log10(depth + 1), +- 95 % CI) and the Spearman rho are for <= 200 m and for all
#         depths; dashed vertical line = 200 m. Dark points <= 200 m, light points > 200 m.
#    No permutation test is used in this figure (rank tests only).
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
if (!requireNamespace("ggrepel", quietly = TRUE))
  stop("Package 'ggrepel' is required. Install it with install.packages('ggrepel').")
set.seed(123)

OCC_CORE <- 0.90   # occupancy >= : core
OCC_SAT  <- 0.10   # occupancy <= : satellite

# ---- prepare --------------------------------------------------------------------
dat$zone5 <- zf(dat$zone5)
PA  <- comm > 0
dep <- dat$depth
ld  <- log10(dep + 1)
rel <- comm / rowSums(comm)                    # within-sample relative abundance (fraction)
esd <- tr$ESD_um                               # literature-based ESD; NA = no size record, no donor
le  <- dep <= 200

cl <- data.frame(species = colnames(comm),
                 occ      = colMeans(PA),
                 mean_rel = colMeans(rel),
                 occ_le200 = colMeans(PA[le, , drop = FALSE]),
                 occ_gt200 = colMeans(PA[!le, , drop = FALSE]),
                 esd = esd, stringsAsFactors = FALSE)
cl$cls <- factor(ifelse(cl$occ >= OCC_CORE, "core", ifelse(cl$occ > OCC_SAT, "intermediate", "satellite")),
                 levels = c("core", "intermediate", "satellite"))
cl$shell <- factor(ifelse(tr$morphotype == "aloricate", "aloricate",
                          ifelse(tr$lorica_type == "hyaline", "hyaline", "agglutinated")),
                   levels = c("aloricate", "hyaline", "agglutinated"))
cl$pct  <- 100 * cl$mean_rel
cl$occp <- 100 * cl$occ
stopifnot(identical(as.integer(table(cl$cls)), c(6L, 27L, 26L)))

core <- cl[cl$cls == "core", ]; core <- core[order(-core$pct), ]
core$num <- seq_len(nrow(core))
key <- data.frame(number = core$num, species = core$species, lorica_type = as.character(core$shell),
                  ESD_um = core$esd, mean_relative_abundance_pct = round(core$pct, 2),
                  occupancy_pct = round(core$occp, 1))

# sample-level quantities
n_cls <- table(cl$cls)
share_class <- sapply(levels(cl$cls), function(k) rowSums(rel[, cl$cls == k, drop = FALSE]))     # RA (fraction)
rich_class  <- sapply(levels(cl$cls), function(k) rowSums(PA[, cl$cls == k, drop = FALSE]))      # species per sample
prop_sp     <- rich_class / rowSums(PA)
w_gmean <- apply(rel, 1, function(r) { e <- is.finite(esd) & r > 0; exp(sum(r[e] * log(esd[e])) / sum(r[e])) })
pa_med  <- apply(PA, 1, function(p) median(esd[p & is.finite(esd)]))

# ---- statistics --------------------------------------------------------------------
fmt_pl <- function(p) if (p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%.3f'", p)
rho_a <- cor.test(log10(cl$pct), cl$occ, method = "spearman", exact = FALSE)
wil   <- sapply(levels(cl$cls), function(k) { i <- cl$cls == k
  wilcox.test(cl$occ_le200[i], cl$occ_gt200[i], paired = TRUE, exact = FALSE)$p.value })
kw_prop <- sapply(levels(cl$cls), function(k) kruskal.test(prop_sp[, k] ~ dat$zone5)$p.value)
kw_ra   <- sapply(levels(cl$cls), function(k) kruskal.test(share_class[, k] ~ dat$zone5)$p.value)
kw_med  <- kruskal.test(pa_med ~ dat$zone5)$p.value
r_w_le  <- sp_cor(w_gmean[le], ld[le]); r_w_all <- sp_cor(w_gmean, ld)
r_core_le <- sp_cor(share_class[le, "core"], ld[le]); r_core_all <- sp_cor(share_class[, "core"], ld)

# ---- theme / palettes -------------------------------------------------------------------
CLS_LAB   <- c(core = "Core", intermediate = "Intermediate", satellite = "Satellite")
CLS_COL   <- c(core = "#3C5488", intermediate = "#E69F00", satellite = "#91D1C2")
SHELL_SHAPE <- c(aloricate = 21, hyaline = 24, agglutinated = 22)
SHELL_LAB   <- c(aloricate = "Aloricate", hyaline = "Hyaline", agglutinated = "Agglutinated")
ANN <- 2.1
ts <- theme_ms + theme(axis.title = element_text(size = 8), axis.text = element_text(size = 6.5),
  plot.title = element_text(face = "bold", size = 11), strip.text = element_text(size = 7),
  legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5), legend.key.size = unit(8, "pt"),
  legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, 0),
  legend.spacing.x = unit(1, "pt"), plot.margin = margin(4, 5, 2, 3))

# ---- a: mean relative abundance x occupancy ------------------------------------------------
pa <- ggplot(cl, aes(pct, occp, shape = shell, fill = cls)) +
  geom_hline(yintercept = c(100 * OCC_SAT, 100 * OCC_CORE), linewidth = .3, colour = "grey45", linetype = "42") +
  geom_point(size = 2, stroke = .3, colour = "grey20", alpha = .95) +
  ggrepel::geom_text_repel(data = core, aes(x = pct, y = occp, label = num), inherit.aes = FALSE, size = 2.1,
                           colour = "grey10", segment.size = .2, min.segment.length = .3, box.padding = .1,
                           point.padding = .12, max.overlaps = Inf, seed = 1) +
  annotate("text", x = 150, y = 20, hjust = 1, size = ANN, colour = "grey20", parse = TRUE,
           label = stat_expr(unname(rho_a$estimate), rho_a$p.value)) +
  annotate("text", x = 150, y = 100 * OCC_CORE + 1, hjust = 1, vjust = 0, size = 1.9, colour = "grey35", label = "90%") +
  annotate("text", x = 150, y = 100 * OCC_SAT + 1, hjust = 1, vjust = 0, size = 1.9, colour = "grey35", label = "10%") +
  scale_fill_manual(values = CLS_COL, labels = CLS_LAB, name = NULL,
                    guide = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 21, size = 2.4))) +
  scale_shape_manual(values = SHELL_SHAPE, labels = SHELL_LAB, name = NULL,
                     guide = guide_legend(order = 2, nrow = 1, override.aes = list(fill = "grey70", size = 2.4))) +
  scale_x_log10(breaks = c(1e-3, 1e-1, 10), labels = c("0.001", "0.1", "10"), expand = expansion(mult = c(.03, .08))) +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25), expand = expansion(mult = c(.02, 0))) +
  labs(x = "Mean relative abundance (%)", y = "Occupancy (%)", title = "a") + ts

# ---- b, c: class composition in the five depth zones (stacked bars + ribbons) ----------------------
BW_ <- .38
bar_zone <- function(M, kp, ylab, ttl, brk, lim) {
  d <- do.call(rbind, lapply(levels(cl$cls), function(k) data.frame(
    x = 1:5, cls = k, m = as.numeric(tapply(M[, k], dat$zone5, mean)[ZONE_CODES]))))
  d$cls <- factor(d$cls, levels = levels(cl$cls)); d <- d[order(d$x, d$cls), ]
  d$ymax <- ave(d$m, d$x, FUN = cumsum); d$ymin <- d$ymax - d$m
  rb <- do.call(rbind, lapply(levels(cl$cls), function(k) do.call(rbind, lapply(1:4, function(i) {
    a_ <- d[d$cls == k & d$x == i, ]; b_ <- d[d$cls == k & d$x == i + 1, ]
    data.frame(g = paste(k, i), cls = k, x = c(i + BW_ / 2, i + 1 - BW_ / 2, i + 1 - BW_ / 2, i + BW_ / 2),
               y = c(a_$ymax, b_$ymax, b_$ymin, a_$ymin)) }))))
  ggplot() +
    geom_polygon(data = rb, aes(x, y, group = g, fill = cls), alpha = .3, colour = NA) +
    geom_rect(data = d, aes(xmin = x - BW_ / 2, xmax = x + BW_ / 2, ymin = ymin, ymax = ymax, fill = cls),
              colour = "grey25", linewidth = .2) +
    annotate("text", x = .55, y = Inf, hjust = 0, vjust = c(1.35, 2.5, 3.65), size = 1.9, colour = "grey20", parse = TRUE,
             label = sprintf("'%s: '~%s", CLS_LAB, sapply(kp, fmt_pl))) +
    scale_fill_manual(values = CLS_COL, labels = CLS_LAB, name = NULL, guide = "none") +
    scale_x_continuous(breaks = 1:5, labels = ZONE_CODES, expand = expansion(add = .45)) +
    scale_y_continuous(limits = c(0, lim), breaks = brk, expand = expansion(mult = c(0, 0))) +
    labs(x = "Depth zone", y = ylab, title = ttl) + ts
}
pb <- bar_zone(prop_sp, kw_prop, "Proportion of species", "b", seq(0, 1, .25), 1.38)
pc <- bar_zone(100 * share_class, kw_ra, "Relative abundance (%)", "c", seq(0, 100, 25), 138)

# ---- d: detection frequency, <= 200 m vs > 200 m, per species ------------------------------------------
bl <- rbind(data.frame(species = cl$species, cls = cl$cls, set = "≤200 m", v = 100 * cl$occ_le200),
            data.frame(species = cl$species, cls = cl$cls, set = ">200 m", v = 100 * cl$occ_gt200))
bl$set <- factor(bl$set, levels = c("≤200 m", ">200 m"))
bm <- aggregate(v ~ cls + set, bl, mean)
ann_d <- data.frame(cls = factor(levels(cl$cls), levels = levels(cl$cls)),
  lab = sprintf("atop('%d species', %s)", as.integer(n_cls), sapply(wil, fmt_pl)))
pd <- ggplot(bl, aes(set, v, group = species)) +
  geom_line(aes(colour = cls), linewidth = .25, alpha = .5) +
  geom_line(data = bm, aes(set, v, group = cls, colour = cls), inherit.aes = FALSE, linewidth = .9) +
  geom_point(data = bm, aes(set, v, fill = cls), inherit.aes = FALSE, shape = 21, size = 2.6, stroke = .45, colour = "grey10") +
  geom_text(data = ann_d, aes(x = 1.5, y = 127, label = lab), inherit.aes = FALSE, vjust = 1, size = ANN, colour = "grey20", parse = TRUE) +
  facet_wrap(~cls, nrow = 1, labeller = as_labeller(CLS_LAB)) +
  scale_colour_manual(values = CLS_COL, guide = "none") + scale_fill_manual(values = CLS_COL, guide = "none") +
  scale_x_discrete(expand = expansion(add = .5), labels = c("≤200", ">200")) +
  scale_y_continuous(limits = c(0, 130), breaks = seq(0, 100, 25), expand = expansion(mult = c(.02, 0))) +
  labs(x = "Depth (m)", y = "Detection frequency (%)", title = "d") + ts

# ---- e: species ESD in each zone (PA) + sample-level median ESD ----------------------------------------
ee <- do.call(rbind, lapply(seq_along(ZONE_CODES), function(i) { d <- which(colSums(PA[dat$zone5 == ZONE_CODES[i], , drop = FALSE]) > 0)
  data.frame(i = i, cls = cl$cls[d], shell = cl$shell[d], esd = esd[d]) }))
ee <- ee[is.finite(ee$esd), ]
ee$xj <- ee$i + runif(nrow(ee), .08, .36)
BWE <- bw.nrd0(log10(ee$esd))
cloud <- do.call(rbind, lapply(seq_along(ZONE_CODES), function(i) { x <- log10(ee$esd[ee$i == i])
  k <- density(x, bw = BWE, from = min(x), to = max(x), n = 128); h <- k$y / max(k$y) * .40
  data.frame(i = i, y = 10^c(k$x, rev(k$x)), x = i - .04 - c(h, rep(0, length(h)))) }))
mdf <- do.call(rbind, lapply(seq_along(ZONE_CODES), function(i) { v <- pa_med[dat$zone5 == ZONE_CODES[i]]
  data.frame(x = i, m = mean(v), se = sd(v) / sqrt(length(v))) }))
pe <- ggplot() +
  geom_polygon(data = cloud, aes(x, y, group = i), fill = "grey75", colour = NA, alpha = .55) +
  geom_point(data = ee, aes(xj, esd, shape = shell, fill = cls), colour = "grey20", size = 1.6, stroke = .25, alpha = .92) +
  geom_line(data = mdf, aes(x, m), colour = "grey10", linewidth = .55) +
  geom_errorbar(data = mdf, aes(x, ymin = m - se, ymax = m + se), width = .08, linewidth = .35, colour = "grey10") +
  geom_point(data = mdf, aes(x, m), fill = "white", shape = 23, size = 2.4, stroke = .6, colour = "grey10") +
  annotate("text", x = .55, y = Inf, hjust = 0, vjust = 1.5, size = ANN, colour = "grey20", parse = TRUE,
           label = sprintf("'Sample median: '~%s", fmt_pl(kw_med))) +
  scale_shape_manual(values = SHELL_SHAPE, guide = "none") + scale_fill_manual(values = CLS_COL, guide = "none") +
  scale_x_continuous(breaks = 1:5, labels = ZONE_CODES, expand = expansion(.03)) +
  scale_y_log10(breaks = c(10, 20, 40, 80, 160), expand = expansion(mult = c(.04, .14))) +
  labs(x = "Depth zone", y = "ESD (µm)", title = "e") + ts

# ---- f: abundance-weighted ESD against depth ----------------------------------------------------------
df <- data.frame(depth = dep, y = w_gmean)
pf <- ggplot(df, aes(depth + 1, y)) +
  geom_vline(xintercept = 201, linetype = "42", colour = "grey45", linewidth = .35) +
  geom_smooth(data = subset(df, depth <= 200), method = "lm", formula = y ~ x, se = TRUE, colour = "grey15",
              fill = "grey50", alpha = .15, linewidth = .5) +
  geom_point(aes(fill = depth <= 200), shape = 21, size = 1.9, stroke = .3, colour = "grey20") +
  annotate("text", x = 1.1, y = Inf, hjust = 0, vjust = c(1.5, 3.0), size = ANN, colour = "grey20", parse = TRUE,
           label = c(stat_expr_lab("≤200 m:", r_w_le[["rho"]], r_w_le[["p"]]),
                     stat_expr_lab("All:", r_w_all[["rho"]], r_w_all[["p"]]))) +
  scale_fill_manual(values = c(`TRUE` = "grey25", `FALSE` = "grey85"), guide = "none") +
  scale_x_log10(breaks = c(1, 11, 101, 1001, 5001), labels = c(0, 10, 100, 1000, 5000), expand = expansion(mult = .05)) +
  scale_y_log10(breaks = c(40, 60, 80), expand = expansion(mult = c(.03, .16))) +
  labs(x = "Depth (m)", y = "Weighted ESD (µm)", title = "f") + ts

# ---- assemble: one image, the legend of a below the whole figure -------------------------------------------
fig <- (pa + pb + pc) / (pd + pe + pf) + plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")
save_figure(fig, "Fig3_composition", width = 7.2, height = 5.8)

# ---- tables and numbers -------------------------------------------------------------------------------
dir.create(file.path(FIG_DIR, "tables"), showWarnings = FALSE)
pz <- function(M, k) paste(sprintf("%s %.3f", ZONE_CODES, tapply(M[, k], dat$zone5, mean)[ZONE_CODES]), collapse = "; ")
stats <- rbind(
  data.frame(panel = "a", test = "Spearman log10 mean RA ~ occupancy", group = "all species", n = nrow(cl), estimate = unname(rho_a$estimate), P = rho_a$p.value),
  data.frame(panel = "b", test = "Kruskal across zones, proportion of species", group = names(kw_prop), n = 53, estimate = NA, P = kw_prop),
  data.frame(panel = "c", test = "Kruskal across zones, relative abundance", group = names(kw_ra), n = 53, estimate = NA, P = kw_ra),
  data.frame(panel = "d", test = "paired Wilcoxon detection frequency <=200 vs >200 m", group = names(wil), n = as.integer(n_cls), estimate = NA, P = wil),
  data.frame(panel = "e", test = "Kruskal across zones, sample median ESD (PA)", group = "all", n = 53, estimate = NA, P = kw_med),
  data.frame(panel = "f", test = "Spearman weighted geometric-mean ESD ~ log10(depth+1)", group = c("<=200 m", "all depths"),
             n = c(r_w_le[["n"]], r_w_all[["n"]]), estimate = c(r_w_le[["rho"]], r_w_all[["rho"]]), P = c(r_w_le[["p"]], r_w_all[["p"]])),
  data.frame(panel = "text", test = "Spearman core relative abundance ~ log10(depth+1)", group = c("<=200 m", "all depths"),
             n = c(r_core_le[["n"]], r_core_all[["n"]]), estimate = c(r_core_le[["rho"]], r_core_all[["rho"]]), P = c(r_core_le[["p"]], r_core_all[["p"]])))
# numbers quoted in the text (no figure panel): PA ESD indices of the detected species, ESD vs class and retention, species pool
srho <- function(y, s) { i <- s & is.finite(y); if (length(unique(y[i])) < 2) return(c(rho = NA_real_, p = NA_real_, n = sum(i))); sp_cor(y[i], ld[i]) }
pa_idx <- list(median = pa_med,
               gmean = apply(PA, 1, function(p) exp(mean(log(esd[p & is.finite(esd)])))),
               min = apply(PA, 1, function(p) min(esd[p & is.finite(esd)])),
               max = apply(PA, 1, function(p) max(esd[p & is.finite(esd)])),
               CV  = apply(PA, 1, function(p) { v <- esd[p & is.finite(esd)]; sd(v) / mean(v) }))
ret <- ifelse(cl$occ_le200 > 0, cl$occ_gt200 / cl$occ_le200, NA)
pool <- table(cl$cls, ifelse(colSums(PA[le, ]) > 0 & colSums(PA[!le, ]) > 0, "both",
                       ifelse(colSums(PA[le, ]) > 0, "only <=200 m", "only >200 m")))
extra <- rbind(
  do.call(rbind, lapply(names(pa_idx), function(m) do.call(rbind, lapply(c("<=200 m", "all depths"), function(s) {
    r <- srho(pa_idx[[m]], if (s == "<=200 m") le else rep(TRUE, 53))
    data.frame(panel = "text", test = paste("Spearman PA", m, "ESD of detected species ~ log10(depth+1)"), group = s, n = r[["n"]], estimate = r[["rho"]], P = r[["p"]]) })))),
  do.call(rbind, lapply(levels(cl$cls), function(k) do.call(rbind, lapply(c("<=200 m", "all depths"), function(s) {
    g <- apply(PA[, cl$cls == k, drop = FALSE], 1, function(p) { v <- esd[cl$cls == k][p]; v <- v[is.finite(v)]; if (length(v)) exp(mean(log(v))) else NA_real_ })
    r <- srho(g, if (s == "<=200 m") le else rep(TRUE, 53))
    data.frame(panel = "text", test = paste("Spearman PA geometric-mean ESD of the", k, "species detected ~ log10(depth+1)"), group = s, n = r[["n"]], estimate = r[["rho"]], P = r[["p"]]) })))),
  data.frame(panel = "text", test = "Kruskal across zones, weighted geometric-mean ESD", group = "all", n = 53, estimate = NA, P = kruskal.test(w_gmean ~ dat$zone5)$p.value),
  data.frame(panel = "text", test = "Kruskal species ESD ~ class", group = "species with ESD", n = sum(is.finite(cl$esd)), estimate = NA, P = kruskal.test(esd ~ cls, cl)$p.value),
  data.frame(panel = "text", test = "Spearman species ESD ~ occupancy", group = "species with ESD", n = sum(is.finite(cl$esd)), estimate = unname(cor.test(cl$esd, cl$occ, method = "spearman", exact = FALSE)$estimate), P = cor.test(cl$esd, cl$occ, method = "spearman", exact = FALSE)$p.value),
  data.frame(panel = "text", test = "Spearman species ESD ~ retention (occupancy >200 m / <=200 m)", group = "species with ESD", n = sum(is.finite(cl$esd) & is.finite(ret)), estimate = unname(cor.test(cl$esd, ret, method = "spearman", exact = FALSE)$estimate), P = cor.test(cl$esd, ret, method = "spearman", exact = FALSE)$p.value))
stats <- rbind(stats, extra)
write.csv(stats, file.path(FIG_DIR, "tables", "Fig3_stats.csv"), row.names = FALSE)
write.csv(key, file.path(FIG_DIR, "tables", "Fig3_core_species_key.csv"), row.names = FALSE)

cat(sprintf("classes: core %d (RA %.3f), intermediate %d (%.3f), satellite %d (%.3f)\n", n_cls[["core"]], sum(cl$mean_rel[cl$cls == "core"]),
            n_cls[["intermediate"]], sum(cl$mean_rel[cl$cls == "intermediate"]), n_cls[["satellite"]], sum(cl$mean_rel[cl$cls == "satellite"])))
print(key, row.names = FALSE)
print(stats, row.names = FALSE, digits = 3)
for (k in levels(cl$cls)) cat(sprintf("%-12s proportion of species by zone: %s | RA (%%) by zone: %s\n", k, pz(prop_sp, k),
    paste(sprintf("%s %.1f", ZONE_CODES, tapply(100 * share_class[, k], dat$zone5, mean)[ZONE_CODES]), collapse = "; ")))
for (k in levels(cl$cls)) cat(sprintf("%-12s detection frequency <=200 %.3f, >200 %.3f\n", k,
    mean(cl$occ_le200[cl$cls == k]), mean(cl$occ_gt200[cl$cls == k])))
cat(sprintf("species per sample, <=200 vs >200 m: %s\n", paste(sapply(levels(cl$cls), function(k)
    sprintf("%s %.1f vs %.1f (diff %.1f)", k, mean(rich_class[le, k]), mean(rich_class[!le, k]), mean(rich_class[le, k]) - mean(rich_class[!le, k]))), collapse = "; ")))
cat("species pool by occupancy class (detected in <=200 m and/or >200 m samples):
"); print(pool)
cat("median ESD by class (species with ESD):", paste(names(tapply(cl$esd, cl$cls, median, na.rm = TRUE)), sprintf("%.1f", tapply(cl$esd, cl$cls, median, na.rm = TRUE))), "
")
cat(sprintf("species without ESD: %s\n", paste(sprintf("%s (%s)", cl$species[!is.finite(esd)], cl$cls[!is.finite(esd)]), collapse = "; ")))
cat("weighted ESD, mean by zone:", sprintf("%s %.1f", ZONE_CODES, tapply(w_gmean, dat$zone5, mean)[ZONE_CODES]), "\n")
