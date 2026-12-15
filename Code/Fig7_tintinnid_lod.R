# =============================================================================
#  Fig7_tintinnid_lod.R -- tintinnid within-class redundancy and species
#  persistence across depth (manuscript Fig. 7).
#
#  Self-contained: data/ -> counts -> figure, no intermediate tables.
#  Depends only on functions.R (and lme4 for the GLMM).
#  No resampling and no null model (Dolan et al. 2016 style direct counts).
#  Output: figures/Fig7_tintinnid_lod.{pdf,png}, figures/tables/Fig7_stats.csv
#
#  Run from anywhere inside the repository:
#    Rscript Code/Fig7_tintinnid_lod.R
#
#  Method (presence-absence of the 19 tintinnid species with an LOD; ten
#  original 4-um LOD size classes, LOD-SC)
#    - a  LOD-SC composition: per sample share of detected species in each of the
#         ten classes, averaged over Full-depth, <=200 m, >200 m and the five zones
#         samples; numbers above bars = LOD width of the species detected in the set
#         (pooled; max - min). Share in 36-40 um: Wilcoxon <=200 vs >200 m, KW zones.
#    - b  redundancy per LOD-SC, same columns as a, pooled per set: label "1+r" =
#         one occupant + r redundant species ("1+0" = single-species class, "–" = not
#         detected); fill = share of samples in which the class is occupied; top row =
#         pooled R (%R) of the set (Dolan et al. 2016 Table 1).
#    - c  per sample, occupied LOD-SC against species richness (SR); line =
#         no redundancy (LOD-SC = SR), dashed = mean %R = R / SR, R = SR - occupied
#         LOD-SC. %R against depth (Spearman) and across zones (Kruskal-Wallis).
#         Large symbols = zone means (+/- SE).
#    - d  detection frequency of each tintinnid in <=200 m and >200 m samples (Fig. 3d
#         style), five facets: Core | Intermediate | Satellite (thick line = class mean,
#         Fig. 3 colours; paired Wilcoxon where >= 5 species) | Hyaline | Agglutinated
#         (thick lines = mean of 36-40 um species, solid, and of other classes, dashed).
#         Thin lines = species, dark red = 36-40 um, grey = other classes. Agglutinated
#         facet: binomial GLMM 36-40 um richness ~ type * scale(log10(depth+1)) +
#         (1 | sample) (no station term), type x depth P.
#  Layout as Fig. 3: 7.2 in (18.3 cm) wide; axis titles 8 pt, ticks / legend 6.5 pt,
#  strips 7 pt, in-panel text size 2.1 (ANN). Numbers above the bars of a = LOD
#  range of detected species (stated in the caption).
#    - text only: ESD of each species against the number of depth zones where it is
#         detected (Kruskal-Wallis; all five vs fewer, Wilcoxon); Levins' B across the
#         five zones (zone means of within-sample relative abundance) against ESD.
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(lme4))

strata <- function(d, st) switch(st, whole = rep(TRUE, length(d)), photic = d <= 200, aphotic = d > 200)
stat_annot <- function(x, vjust, label, colour, hjust = 0)
  annotate("label", x = x, y = Inf, label = label, parse = TRUE, hjust = hjust, vjust = vjust, size = 2.2,
           colour = colour, fill = "white", alpha = .85, linewidth = 0, label.padding = unit(0.10, "lines"))
theme_fig <- theme(axis.title = element_text(size = 8), axis.text = element_text(size = 6.5),   # as Fig. 3
                   plot.title = element_text(face = "bold", size = 11), strip.text = element_text(size = 7),
                   legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5),
                   legend.key.size = unit(8, "pt"), legend.margin = margin(0, 0, 0, 0),
                   plot.margin = margin(4, 5, 2, 3))
ANN <- 2.1
p_txt <- function(p) if (p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%.3f'", p)
short_sp <- function(s) sub("^(\\w)\\w+ ", "\\1. ", s)

# ---- tintinnid presence-absence -------------------------------------------------------
lodsp <- which(tr$morphotype == "loricate" & !is.na(tr$LOD_size_class) & tr$LOD_size_class != "")
stopifnot(length(lodsp) == 19)
lod_um  <- as.numeric(tr$LOD_um[lodsp])
lod_cls <- tr$LOD_size_class[lodsp]
CLS_LEV <- names(sort(tapply(lod_um, lod_cls, mean)))
stopifnot(length(CLS_LEV) == 10)
Rlod  <- comm[, lodsp, drop = FALSE]
Plod  <- (Rlod > 0) * 1
npres <- rowSums(Plod); stopifnot(all(npres > 0))

# ---- c: per-sample SR, occupied LOD-SC, R, %R ------------------------------------------
occ_sc <- function(p) length(unique(lod_cls[p > 0]))
SBd <- data.frame(sample = dat$sample, depth = dat$depth, zone = zf(dat$zone5), SR = npres,
                  SC = apply(Plod, 1, occ_sc))
SBd$R <- SBd$SR - SBd$SC; SBd$pctR <- 100 * SBd$R / SBd$SR
r_pctR <- lapply(c(whole = "whole", photic = "photic", aphotic = "aphotic"), function(st) {
  k <- strata(SBd$depth, st); sp_cor(SBd$pctR[k], SBd$depth[k]) })
kw_pctR <- kruskal.test(pctR ~ zone, SBd)$p.value
mean_pctR <- mean(SBd$pctR)

pool_zone <- function(rows) {
  x <- colSums(Rlod[rows, , drop = FALSE]); det <- x > 0; dom <- which.max(x)
  SR <- sum(det); SC <- length(unique(lod_cls[det]))
  data.frame(n = length(rows), SR = SR, SC = SC, R = SR - SC, pctR = 100 * (SR - SC) / SR,
             minLOD = min(lod_um[det]), maxLOD = max(lod_um[det]), width = max(lod_um[det]) - min(lod_um[det]),
             dominant = colnames(Rlod)[dom], others = sum(det & lod_cls == lod_cls[dom]) - 1)
}
ZT <- do.call(rbind, lapply(ZONE_CODES, function(z) cbind(zone = z, pool_zone(which(dat$zone5 == z)))))
ZM <- do.call(rbind, lapply(ZONE_CODES, function(z) { k <- SBd$zone == z
  data.frame(zone = z, SR = mean(SBd$SR[k]), SC = mean(SBd$SC[k]),
             SR_se = sd(SBd$SR[k]) / sqrt(sum(k)), SC_se = sd(SBd$SC[k]) / sqrt(sum(k))) }))
ZM$zone <- zf(ZM$zone)

set.seed(123)   # jitter in panels a, b and d
p7c <- ggplot(SBd, aes(SR, SC)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey10", linewidth = .5) +
  geom_abline(slope = 1 - mean_pctR / 100, intercept = 0, colour = "grey45", linetype = "22", linewidth = .5) +
  geom_point(aes(fill = zone, shape = zone), size = 1.5, colour = "grey45", stroke = .25, alpha = .55,
             position = position_jitter(width = .15, height = .12, seed = 123)) +
  geom_errorbar(data = ZM, aes(x = SR, ymin = SC - SC_se, ymax = SC + SC_se), inherit.aes = FALSE, width = 0, linewidth = .45) +
  geom_errorbarh(data = ZM, aes(y = SC, xmin = SR - SR_se, xmax = SR + SR_se), inherit.aes = FALSE, height = 0, linewidth = .45) +
  geom_point(data = ZM, aes(SR, SC, fill = zone, shape = zone), size = 3.4, colour = "black", stroke = .6) +
  annotate("text", x = 7.6, y = 8.15, hjust = 1, size = 2.2, colour = "grey10", label = "No redundancy") +
  annotate("text", x = 15.8, y = 15.8 * (1 - mean_pctR / 100) + .35, hjust = 1, vjust = 0, size = 2.2, colour = "grey35",
           label = sprintf("Mean %%R = %.0f%%", mean_pctR)) +
  stat_annot(0.4, 1.3, sprintf("'%%R vs depth: '*rho == '%+.2f' * ','  ~ %s", r_pctR$whole["rho"], r_pctR$whole["p"] |> p_txt()), "grey20") +
  stat_annot(0.4, 2.6, sprintf("'%%R across zones: Kruskal–Wallis' ~ %s", p_txt(kw_pctR)), "grey20") +
  scale_fill_manual(values = ZONE_COL, labels = ZONE_LAB_SHORT, drop = FALSE, name = "Depth zone") +
  scale_shape_manual(values = ZONE_SHAPE, labels = ZONE_LAB_SHORT, drop = FALSE, name = "Depth zone") +
  scale_x_continuous(limits = c(0, 16), breaks = seq(0, 16, 2), expand = expansion(mult = .02)) +
  scale_y_continuous(limits = c(0, 12), breaks = seq(0, 10, 2), expand = expansion(mult = c(.02, .12))) +
  labs(x = "Species richness per sample", y = "Occupied LOD-SC per sample", title = "c") +
  theme_ms + theme_fig + theme(legend.position = "inside", legend.position.inside = c(.985, .03),
                               legend.justification = c(1, 0), legend.background = element_rect(fill = "white", colour = NA))

# ---- Fig. 3 occupancy classes of the 19 tintinnids (same cut-offs and colours as Fig. 3) ----
occ_all <- colMeans(comm > 0)
f3 <- ifelse(occ_all >= .90, "core", ifelse(occ_all > .10, "intermediate", "satellite"))[lodsp]
F3_LEV <- c("core", "intermediate", "satellite")
F3_COL <- c(core = "#3C5488", intermediate = "#E69F00", satellite = "#91D1C2")
F3_LAB <- c(core = "Core", intermediate = "Intermediate", satellite = "Satellite")
le200 <- dat$depth <= 200

# ---- sample sets: Full-depth, <=200 m, >200 m, five zones --------------------------------
SETS <- c("Full-depth", "≤200 m", ">200 m")
set_rows <- c(list(`Full-depth` = rep(TRUE, nrow(dat)), `≤200 m` = le200, `>200 m` = !le200),
              setNames(lapply(ZONE_CODES, function(z) dat$zone5 == z), ZONE_CODES))

# ---- a: LOD-SC composition, per sample share of detected species in each class -----------------
# bars = mean over samples of (species in class / SR); top row = LOD width of the species
# detected in the set (pooled; max - min)
AX <- c(SETS, "GAP", ZONE_CODES)
CA <- do.call(rbind, lapply(names(set_rows), function(st) { k <- set_rows[[st]]
  data.frame(set = st, cls = CLS_LEV, share = sapply(CLS_LEV, function(c)
    mean(rowSums(Plod[k, lod_cls == c, drop = FALSE]) / npres[k]))) }))
CA$set <- factor(CA$set, levels = AX); CA$cls <- factor(CA$cls, levels = rev(CLS_LEV))
WA <- do.call(rbind, lapply(names(set_rows), function(st) { d <- colSums(Plod[set_rows[[st]], , drop = FALSE]) > 0
  data.frame(set = factor(st, levels = AX), lab = sprintf("%.0f", max(lod_um[d]) - min(lod_um[d]))) }))
share36 <- rowSums(Plod[, lod_cls == "36-40", drop = FALSE]) / npres
p_share_lay <- suppressWarnings(wilcox.test(share36[le200], share36[!le200])$p.value)
p_share_zone <- kruskal.test(share36 ~ zf(dat$zone5))$p.value
small <- CLS_LEV[match(CLS_LEV, CLS_LEV) < match("36-40", CLS_LEV)]
large <- CLS_LEV[match(CLS_LEV, CLS_LEV) > match("36-40", CLS_LEV)]
CLS_FILL <- c(setNames(colorRampPalette(c("#F6E3DE", "#D9A193"))(length(small)), small),
              `36-40` = unname(GRP3_COL[["Hyaline"]]),
              setNames(colorRampPalette(c("#E3E3E3", "#6E6E6E"))(length(large)), large))
p7a <- ggplot(CA, aes(set, share, fill = cls)) +
  geom_col(width = .72, colour = "white", linewidth = .2) +
  geom_text(data = WA, aes(set, 1.075, label = lab), inherit.aes = FALSE, size = ANN, colour = "grey15") +
  scale_fill_manual(values = CLS_FILL, breaks = CLS_LEV, labels = sub("-", "–", CLS_LEV), name = "LOD-SC (µm)",
                    guide = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_x_discrete(limits = AX, labels = c(`Full-depth` = "Full", `≤200 m` = "≤200", `>200 m` = ">200", GAP = "", ZONE_LAB_SHORT),
                   expand = expansion(add = .5)) +
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, .25), expand = expansion(mult = c(0, .02))) +
  coord_cartesian(ylim = c(0, 1.1), xlim = c(.5, length(AX) + .5), clip = "off") +
  labs(x = "Depth zone", y = "Proportion of detected species", title = "a") +
  theme_ms + theme_fig + theme(panel.grid.major.x = element_blank(), legend.position = "bottom")

# <=200 m vs >200 m per class (Wilcoxon on per-sample species counts, BH across the 10 classes; text only)
WB <- data.frame(cls = CLS_LEV, p = sapply(CLS_LEV, function(k) {
  n <- rowSums(Plod[, lod_cls == k, drop = FALSE]); suppressWarnings(wilcox.test(n[le200], n[!le200])$p.value) }))
WB$p_BH <- p.adjust(WB$p, "BH")

# mean LOD of the detected species per sample (CWM, presence-absence; text only)
cwm <- as.vector(Plod %*% lod_um) / npres
r_cwm <- lapply(c(whole = "whole", photic = "photic", aphotic = "aphotic"), function(st) {
  k <- strata(dat$depth, st); sp_cor(cwm[k], dat$depth[k]) })
cwm_zone <- data.frame(zone = zf(ZONE_CODES), cwm = as.vector(tapply(cwm, dat$zone5, mean)[ZONE_CODES]))

# ---- 36-40 um class: richness of hyaline vs agglutinated per sample, GLMM (shown in f) ----
lt <- tr$lorica_type
sel_h36 <- tr$morphotype == "loricate" & tr$LOD_size_class == "36-40" & lt == "hyaline"
sel_a36 <- tr$morphotype == "loricate" & tr$LOD_size_class == "36-40" &
           lt %in% c("partially agglutinated", "totally agglutinated")
stopifnot(sum(sel_h36) == 3, sum(sel_a36) == 4)
PA <- comm > 0
rh <- rowSums(PA[, sel_h36, drop = FALSE]); ra <- rowSums(PA[, sel_a36, drop = FALSE])
r36 <- do.call(rbind, lapply(c("whole", "photic", "aphotic"), function(st) {
  k <- strata(dat$depth, st)
  rbind(data.frame(group = "hyaline", stratum = st, t(sp_cor(rh[k], dat$depth[k]))),
        data.frame(group = "agglutinated", stratum = st, t(sp_cor(ra[k], dat$depth[k]))))
}))
s_h <- unlist(r36[r36$group == "hyaline" & r36$stratum == "whole", c("rho", "p")])
s_a <- unlist(r36[r36$group == "agglutinated" & r36$stratum == "whole", c("rho", "p")])

long <- rbind(data.frame(sample = dat$sample, type = "hyaline", count = rh, total = sum(sel_h36)),
              data.frame(sample = dat$sample, type = "agglutinated", count = ra, total = sum(sel_a36)))
long$depth <- rep(dat$depth, 2)
long$zd <- as.numeric(scale(log10(long$depth + 1)))
long$type <- factor(long$type, levels = c("hyaline", "agglutinated"))
m36 <- suppressWarnings(glmer(cbind(count, total - count) ~ type * zd + (1 | sample), long,
                              family = binomial, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))))
ctr <- summary(m36)$coefficients["typeagglutinated:zd", ]
ctr <- data.frame(est = ctr[[1]], p = ctr[[4]])

# ---- b: redundancy per LOD-SC (pooled per set): label = 1 + redundant species -----------------
# columns as in a; fill = share of samples in which the class is occupied (per sample);
# label "1+r" = species detected in the set in that class, written as 1 occupant + r redundant
# species ("–" = class not detected); top row = pooled R (%R) of the set (Dolan et al. 2016).
HB <- do.call(rbind, lapply(names(set_rows), function(st) { k <- set_rows[[st]]
  det <- colSums(Plod[k, , drop = FALSE]) > 0
  data.frame(set = st, cls = CLS_LEV,
             occ = sapply(CLS_LEV, function(c) mean(rowSums(Plod[k, lod_cls == c, drop = FALSE]) > 0)),
             n = sapply(CLS_LEV, function(c) sum(det & lod_cls == c))) }))
HB$lab <- ifelse(HB$n > 0, paste0("1+", HB$n - 1), "–")
HB$set <- factor(HB$set, levels = AX); HB$cls <- factor(HB$cls, levels = CLS_LEV)
PR <- do.call(rbind, lapply(names(set_rows), function(st) { det <- colSums(Plod[set_rows[[st]], , drop = FALSE]) > 0
  SR <- sum(det); SC <- length(unique(lod_cls[det]))
  data.frame(set = factor(st, levels = AX), SR = SR, SC = SC, R = SR - SC, pctR = 100 * (SR - SC) / SR) }))
PR$lab <- sprintf("%d\n(%.0f%%)", PR$R, PR$pctR)
core_row <- match("36-40", CLS_LEV)
HM_COL <- c("#FFFFFF", "#F2DAD3", "#D9A193", "#B4685A", GRP3_COL[["Hyaline"]])
TOPY <- length(CLS_LEV) + 1.1
p7b <- ggplot(HB, aes(set, as.numeric(cls))) +
  geom_tile(aes(fill = occ), colour = "white", linewidth = .5, height = 1) +
  geom_text(aes(label = lab, colour = occ > .55), size = 1.9) +
  annotate("rect", xmin = .5, xmax = length(AX) + .5, ymin = core_row - .5, ymax = core_row + .5,
           fill = NA, colour = "grey10", linewidth = .6) +
  geom_tile(data = PR, aes(set, TOPY), inherit.aes = FALSE, fill = "grey88", colour = "white", linewidth = .5, height = .95) +
  geom_text(data = PR, aes(set, TOPY, label = lab), inherit.aes = FALSE, size = 1.9, lineheight = .85, colour = "grey15") +
  scale_fill_gradientn(colours = HM_COL, limits = c(0, 1), labels = scales::percent, name = "Samples with\nclass occupied",
                       breaks = c(0, .5, 1), guide = guide_colourbar(barwidth = unit(4, "lines"), barheight = unit(.45, "lines"), title.vjust = 1)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"), guide = "none") +
  scale_x_discrete(limits = AX, labels = c(`Full-depth` = "Full", `≤200 m` = "≤200", `>200 m` = ">200", GAP = "", ZONE_LAB_SHORT),
                   expand = expansion(add = .5)) +
  scale_y_continuous(breaks = c(seq_along(CLS_LEV), TOPY), labels = c(sub("-", "–", CLS_LEV), "R (%R)"),
                     expand = expansion(add = .05)) +
  labs(x = "Depth zone", y = "LOD-SC (µm)", title = "b") +
  theme_ms + theme_fig + theme(panel.grid = element_blank(), panel.border = element_blank(), axis.ticks = element_blank(),
                               legend.position = "bottom")

# zone x class occupancy and pooled species (text only)
HM <- HB[HB$set %in% ZONE_CODES, c("cls", "set", "occ", "n")]; names(HM)[2] <- "zone"

# ---- d: detection frequency <=200 m vs >200 m per species (Fig. 3d style), five facets ------------
# left three facets = Fig. 3 occupancy class (thick line = class mean, Fig. 3 colours);
# right two facets = lorica type (thick lines = mean of 36-40 um species, solid, and of the
# other classes, dashed). Thin lines = species: dark red = 36-40 um, grey = other classes.
SPD <- data.frame(species = colnames(Rlod), cls = lod_cls, f3 = factor(f3, levels = F3_LEV),
                  shell = ifelse(tr$lorica_type[lodsp] == "hyaline", "Hyaline", "Agglutinated"),
                  le = 100 * colMeans(Plod[le200, , drop = FALSE]), gt = 100 * colMeans(Plod[!le200, , drop = FALSE]))
SPD$modal <- SPD$cls == "36-40"
stopifnot(sum(SPD$shell == "Hyaline") == 8, sum(SPD$shell == "Agglutinated") == 11)
long_sp <- function(d) { x <- rbind(data.frame(d, set = "≤200 m", v = d$le), data.frame(d, set = ">200 m", v = d$gt))
  x$set <- factor(x$set, levels = c("≤200 m", ">200 m")); x$grp <- ifelse(x$modal, "36–40 µm", "Other LOD-SC"); x }
pw <- function(i) if (sum(i) >= 5) wilcox.test(SPD$le[i], SPD$gt[i], paired = TRUE, exact = FALSE)$p.value else NA
fmt_pl <- function(p) if (is.na(p)) "''" else if (p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%.3f'", p)
SP_COL <- c(`36–40 µm` = unname(GRP3_COL[["Hyaline"]]), `Other LOD-SC` = "grey65")
SHELL_COL <- c(Hyaline = unname(GRP3_COL[["Hyaline"]]), Agglutinated = "#C79A1E")
SH_LEV <- c("Hyaline", "Agglutinated")
d_common <- list(
  scale_colour_manual(values = SP_COL, name = NULL),
  scale_linewidth_manual(values = c(`36–40 µm` = .55, `Other LOD-SC` = .3), guide = "none"),
  scale_x_discrete(expand = expansion(add = .4), labels = c("≤200", ">200")),
  scale_y_continuous(limits = c(0, 130), breaks = seq(0, 100, 25), expand = expansion(mult = c(.02, 0))),
  theme_ms, theme_fig, theme(legend.position = "bottom", panel.grid.minor = element_blank()))

L3 <- long_sp(SPD); M3 <- aggregate(v ~ set + f3, L3, mean)
ann3 <- data.frame(f3 = factor(F3_LEV, levels = F3_LEV),
  lab = sprintf("atop('%d species', %s)", as.integer(table(SPD$f3)), sapply(F3_LEV, function(f) fmt_pl(pw(SPD$f3 == f)))))
p7d1 <- ggplot(L3, aes(set, v, group = species)) +
  geom_line(aes(colour = grp, linewidth = grp), alpha = .85) +
  lapply(F3_LEV, function(f) geom_line(data = M3[M3$f3 == f, ], aes(set, v, group = f3), inherit.aes = FALSE,
                                       colour = F3_COL[[f]], linewidth = .9)) +
  geom_point(data = M3, aes(set, v, fill = f3), inherit.aes = FALSE, shape = 21, size = 2.0, stroke = .4, colour = "grey10") +
  geom_text(data = ann3, aes(x = 1.5, y = 129, label = lab), inherit.aes = FALSE, vjust = 1, size = ANN, colour = "grey20", parse = TRUE) +
  facet_wrap(~f3, nrow = 1, labeller = as_labeller(F3_LAB)) +
  scale_fill_manual(values = F3_COL, guide = "none") +
  labs(x = "Depth (m)", y = "Detection frequency (%)", title = "d") + d_common

LS <- long_sp(SPD); LS$shell <- factor(LS$shell, levels = SH_LEV)
MSH <- aggregate(v ~ set + shell + grp, LS, mean)
annS <- do.call(rbind, lapply(SH_LEV, function(s) data.frame(shell = factor(s, levels = SH_LEV),
  lab = sprintf("atop('36–40 µm: %d', 'Other: %d')", sum(SPD$shell == s & SPD$modal), sum(SPD$shell == s & !SPD$modal)))))
annG <- data.frame(shell = factor("Agglutinated", levels = SH_LEV),
  lab = sprintf("atop('Type×depth', italic(P) == '%.3f')", ctr$p))
p7d2 <- ggplot(LS, aes(set, v, group = species)) +
  geom_line(aes(colour = grp, linewidth = grp), alpha = .85) +
  lapply(SH_LEV, function(h) list(
    geom_line(data = MSH[MSH$shell == h, ], aes(set, v, group = grp, linetype = grp), inherit.aes = FALSE,
              colour = SHELL_COL[[h]], linewidth = .9),
    geom_point(data = MSH[MSH$shell == h, ], aes(set, v, shape = grp), inherit.aes = FALSE, fill = SHELL_COL[[h]],
               colour = "grey10", size = 2.0, stroke = .4))) +
  geom_text(data = annS, aes(x = 1.5, y = 129, label = lab), inherit.aes = FALSE, vjust = 1, size = ANN, colour = "grey20", parse = TRUE) +
  geom_text(data = annG, aes(x = 1.5, y = 104, label = lab), inherit.aes = FALSE, vjust = 1, size = ANN, colour = "grey20", parse = TRUE) +
  facet_wrap(~shell, nrow = 1) +
  scale_linetype_manual(values = c(`36–40 µm` = "solid", `Other LOD-SC` = "22"), guide = "none") +
  scale_shape_manual(values = c(`36–40 µm` = 21, `Other LOD-SC` = 24), guide = "none") +
  labs(x = NULL, y = NULL) + d_common +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
p7d <- (p7d1 | p7d2) + plot_layout(widths = c(3, 2), guides = "collect") & theme(legend.position = "bottom")

# ---- text only: ESD against the number of depth zones where a species is detected; Levins' B ----
rel <- comm / rowSums(comm)
zm  <- sapply(ZONE_CODES, function(z) colMeans(rel[dat$zone5 == z, , drop = FALSE]))   # species x zone
pz  <- zm / rowSums(zm)
LB  <- data.frame(species = colnames(comm), B = 1 / rowSums(pz^2), n_zones = rowSums(zm > 0),
                  ESD = tr$ESD_um, group = ifelse(tr$morphotype == "loricate", "Tintinnid", "Aloricate"))
r_BE <- sp_cor(LB$B, LB$ESD)                       # Levins' B ~ ESD, reported in the text
LBp <- LB[is.finite(LB$ESD), ]; LBp$nz <- factor(LBp$n_zones, levels = 1:5)
kw_nz <- kruskal.test(ESD ~ nz, LBp)$p.value
nz_n <- data.frame(nz = factor(1:5), lab = sprintf("n = %d", as.integer(table(LBp$nz))))
GRP2_COL <- c(Aloricate = unname(GRP3_COL[["Aloricate"]]), Tintinnid = unname(GRP3_COL[["Hyaline"]]))
LBp$persist <- factor(ifelse(LBp$n_zones == 5, "In all 5 zones", "In 1–4 zones"), levels = c("In all 5 zones", "In 1–4 zones"))
wt_p <- wilcox.test(ESD ~ persist, LBp, exact = FALSE)$p.value     # species persistence vs ESD (text only)
# ---- assemble ------------------------------------------------------------------------------
FIG <- (p7a | p7b) / ((p7c | p7d) + plot_layout(widths = c(1, 2.3))) + plot_layout(heights = c(1, 1))
W <- 7.2; H <- 6.8
save_figure(FIG, "Fig7_tintinnid_lod", width = W, height = H, pdf = TRUE)   # PNG + PDF

# ---- numbers -------------------------------------------------------------------------------
LAYM <- do.call(rbind, lapply(c("SR", "SC", "R", "pctR"), function(v) data.frame(item = v,
  le200 = mean(SBd[[v]][le200]), gt200 = mean(SBd[[v]][!le200]),
  p = suppressWarnings(wilcox.test(SBd[[v]][le200], SBd[[v]][!le200])$p.value))))
cat(sprintf("c  per-sample %%R: mean %.1f; zone means %s\n", mean_pctR,
            paste(sprintf("%s %.0f", ZONE_CODES, tapply(SBd$pctR, SBd$zone, mean)), collapse = ", ")))
for (st in names(r_pctR)) cat(sprintf("c  %%R vs depth, %-7s rho = %+.3f (P = %.4f)\n", st, r_pctR[[st]]["rho"], r_pctR[[st]]["p"]))
cat(sprintf("c  %%R Kruskal-Wallis across zones P = %.4f\n", kw_pctR))
cat("c  per-sample means <=200 m vs >200 m (Wilcoxon):\n"); print(LAYM, digits = 3, row.names = FALSE)
cat(sprintf("a  per-sample share of species in 36-40: %s; <=200 vs >200 Wilcoxon P = %.3f; zones KW P = %.3f\n",
            paste(sprintf("%s %.2f", names(set_rows), sapply(set_rows, function(k) mean(share36[k]))), collapse = ", "), p_share_lay, p_share_zone))
cat("text  per-sample species per LOD-SC, <=200 m vs >200 m (Wilcoxon, BH):\n"); print(WB, digits = 3, row.names = FALSE)
cat("b  pooled R and %R by set:\n"); print(PR[, c("set", "SR", "SC", "R", "pctR")], digits = 3, row.names = FALSE)
cat("d-f  detection frequency per species (<=200 m, >200 m):\n"); print(SPD, digits = 2, row.names = FALSE)
cat(sprintf("d  paired Wilcoxon <=200 vs >200 m, intermediates: P = %.4f\n", pw(SPD$f3 == "intermediate")))
print(ZT, row.names = FALSE, digits = 3)
cat("text  mean LOD of detected species by zone (um):", sprintf("%s %.1f", ZONE_CODES, cwm_zone$cwm), "\n")
for (st in names(r_cwm)) cat(sprintf("text  CWM LOD vs depth, %-7s rho = %+.2f (P = %.3f)\n", st, r_cwm[[st]]["rho"], r_cwm[[st]]["p"]))
cat("text  per-sample occupancy (class x zone):\n"); print(HM[, c("cls", "zone", "occ", "n")], digits = 2)
print(r36, row.names = FALSE, digits = 3)
cat(sprintf("f  GLMM type x depth: estimate = %+.2f (P = %.3f)\n", ctr$est, ctr$p))
cat(sprintf("text  ESD ~ zones detected: Kruskal-Wallis P = %.4f; all 5 zones vs fewer: Wilcoxon P = %.4f\n", kw_nz, wt_p))
cat(sprintf("text  Levins' B ~ ESD: rho = %+.4f (P = %.4f, n = %d); species in all five zones: %d (tintinnid %d)\n",
            r_BE["rho"], r_BE["p"], r_BE["n"], sum(LB$n_zones == 5), sum(LB$n_zones == 5 & LB$group == "Tintinnid")))

# ---- table ---------------------------------------------------------------------------------
TAB_DIR <- here::here("figures", "tables"); dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
STAB <- rbind(
  data.frame(panel = "c", item = paste("%R rho with depth:", names(r_pctR)), est = sapply(r_pctR, `[`, "rho"),
             p = sapply(r_pctR, `[`, "p"), n = sapply(r_pctR, `[`, "n")),
  data.frame(panel = "c", item = "%R Kruskal-Wallis across zones", est = NA, p = kw_pctR, n = nrow(SBd)),
  data.frame(panel = "c", item = paste("Wilcoxon <=200 vs >200 m, per-sample", LAYM$item, "(est = >200 minus <=200 mean)"),
             est = LAYM$gt200 - LAYM$le200, p = LAYM$p, n = nrow(SBd)),
  data.frame(panel = "a", item = c("share of species in 36-40 Wilcoxon <=200 vs >200 m", "share of species in 36-40 Kruskal-Wallis across zones"),
             est = NA, p = c(p_share_lay, p_share_zone), n = nrow(SBd)),
  data.frame(panel = "text", item = paste("Wilcoxon <=200 vs >200 m, species per sample in LOD-SC", WB$cls, "(P BH-adjusted)"),
             est = NA, p = WB$p_BH, n = nrow(SBd)),
  data.frame(panel = "text", item = paste("CWM LOD rho with depth:", names(r_cwm)), est = sapply(r_cwm, `[`, "rho"),
             p = sapply(r_cwm, `[`, "p"), n = sapply(r_cwm, `[`, "n")),
  data.frame(panel = "text", item = paste("36-40 um richness rho with depth:", r36$group, r36$stratum), est = r36$rho, p = r36$p, n = r36$n),
  data.frame(panel = "f", item = "36-40 um GLMM type x depth estimate", est = ctr$est, p = ctr$p, n = nrow(long)),
  data.frame(panel = "d", item = "paired Wilcoxon detection frequency <=200 vs >200 m, intermediates", est = NA,
             p = pw(SPD$f3 == "intermediate"), n = sum(SPD$f3 == "intermediate")),
  data.frame(panel = "b", item = paste("pooled R (est) and %R:", PR$set), est = PR$R, p = NA, n = PR$SR),
  data.frame(panel = "text", item = "ESD Kruskal-Wallis across zones detected", est = NA, p = kw_nz, n = nrow(LBp)),
  data.frame(panel = "text", item = "ESD Wilcoxon all 5 zones vs 1-4 zones", est = NA, p = wt_p, n = nrow(LBp)),
  data.frame(panel = "text", item = "Levins' B rho with ESD", est = r_BE[["rho"]], p = r_BE[["p"]], n = r_BE[["n"]]))
write.csv(STAB, file.path(TAB_DIR, "Fig7_stats.csv"), row.names = FALSE)
