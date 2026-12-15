# =============================================================================
#  FigS4_community_esd.R -- the community ESD (cell size) spectrum across depth.
#  Fig. S4; its statistics are reported in Table S3
#  (the ESD of the species detected in each zone is Fig. 3e).
#
#  Self-contained: data/ -> statistics -> figure, no intermediate tables.
#  Depends only on functions.R (and lme4 for the GLMM).
#  Output: figures/FigS4_community_esd.{pdf,png}, figures/tables/FigS4_stats.csv
#
#  Run from anywhere inside the repository:
#    Rscript Code/FigS4_community_esd.R
#
#  Method
#    - ESD = ESD_um (59 species, those with a value enter the analyses); terciles (33rd / 66th percentile of the
#      species ESDs) define the ESD classes of the observed points in d.
#    - b  SES of the geometric-mean ESD of the species detected in a sample
#         (presence-absence), <= 200 m. Null: the same numbers of aloricate and
#         tintinnid species are drawn at random from the species of the same group
#         detected in <= 200 m (within-group null, stratum pool; NNULL draws,
#         seed 123), so that the aloricate / tintinnid composition is held fixed.
#         Spearman rho of SES with depth; line = lm on log10(depth + 1); point
#         colour = share of tintinnids among the detected species with an ESD.
#         Annotation: odds ratio of the ESD x depth term of the all-species GLMM (d).
#         #    - a  spectrum centre: geometric-mean ESD of the species detected in a
#         sample (presence-absence), all / aloricate / tintinnid; linear fits on
#         log10(depth + 1) within <= 200 m and > 200 m (dashed = n.s.).
#    - c  GLMM (<= 200 m): presence ~ scale(log10 ESD) * scale(log10(depth + 1))
#         + (1 | species), binomial (no station term); aloricate and tintinnid
#         separately; the all-species model also has group x depth
#         (y ~ zt * zd + group * zd + (1 | species)). Odds ratio of the
#         ESD x depth interaction (Wald 95% CI) and predicted detection probability
#         at the 10th / 50th / 90th ESD percentile of the group; points = observed
#         detection fraction of each ESD tercile per sample. A strict set (ESD of
#         the species itself only) is fitted for the table.
#    - Table: figures/tables/FigS4_stats.csv (panel column: a = spectrum centre, b = SES, c = GLMM).
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(lme4))
set.seed(123)

esd <- tr$ESD_um     # NA (no size record and no donor) = excluded from every ESD analysis below
stopifnot(all(is.finite(esd) | is.na(tr$ESD_basis)))
ESD_CUTS <- unname(quantile(esd, c(.33, .66), type = 7, na.rm = TRUE))
morph <- ifelse(tr$morphotype == "aloricate", "aloricate",
                ifelse(tr$lorica_type == "hyaline", "hyaline", "agglutinated"))
GRP3 <- factor(morph, levels = c("aloricate", "hyaline", "agglutinated"))
photic <- dat$depth <= 200
zone_n <- table(dat$zone5)[ZONE_CODES]
ZONE_LAB_N <- setNames(sprintf("%s\n(n=%d)", ZONE_LAB_SHORT[ZONE_CODES], as.integer(zone_n)), ZONE_CODES)

TREND_COL <- c(whole = "grey35", photic = "#B23A48", aphotic = "#2E5E8C")
GCOL <- c(all = "grey35", aloricate = unname(GRP3_COL[["Aloricate"]]), tintinnid = unname(GRP3_COL[["Hyaline"]]))
G3 <- c("all", "aloricate", "tintinnid")
G3_LAB <- c(all = "All species", aloricate = "Aloricate", tintinnid = "Tintinnid")
fmtp <- function(p) if (p < .001) "P<0.001" else sprintf("P=%.3f", p)
stat_annot <- function(x, vjust, label, colour, hjust = 0)
  annotate("label", x = x, y = Inf, label = label, parse = TRUE, hjust = hjust, vjust = vjust, size = 2.2,
           colour = colour, fill = "white", alpha = .85, linewidth = 0, label.padding = unit(0.10, "lines"))
sig_lty <- function(p) ifelse(p < 0.05, "solid", "22")
theme_fig <- theme(legend.title = element_text(size = 8), legend.text = element_text(size = 8),
                   legend.key.size = unit(10, "pt"), plot.title = element_text(face = "bold", size = 11))

# ---- shared inputs: presence-absence, groups, species sets --------------------------------
PA <- comm > 0
lesd <- log10(esd)
NNULL <- as.integer(Sys.getenv("NNULL", "9999"))
grp2 <- ifelse(morph == "aloricate", "aloricate", "tintinnid")
fin <- is.finite(esd)
SETS <- list(main = fin, strict = fin & tr$ESD_basis %in% "own species")   # strict: ESD of the species itself

# ---- GLMM of detection, ESD x depth, <= 200 m (feeds the annotation of b and panel c) ----
fit_glmm <- function(idx, form) {
  d <- data.frame(sample  = rep(rownames(PA), length(idx)),
                  species = rep(colnames(PA)[idx], each = nrow(PA)),
                  y       = as.vector(PA[, idx]))
  d$depth   <- dat$depth[match(d$sample, dat$sample)]
  d$ld      <- log10(d$depth + 1)
  d$ESD     <- esd[match(d$species, tr$species)]
  d$grp     <- factor(grp2[match(d$species, tr$species)])
  d <- d[d$depth <= 200 & is.finite(d$ESD), ]
  npres <- tapply(d$y, d$species, sum)
  d <- d[d$species %in% names(npres)[npres > 0], ]
  d$species <- factor(d$species)
  d$zt <- as.numeric(scale(log10(d$ESD))); d$zd <- as.numeric(scale(d$ld))
  # first optimizer that converges cleanly; otherwise the last successful fit
  m <- NULL
  for (o in c("bobyqa", "Nelder_Mead", "nlminbwrap")) {
    m0 <- tryCatch(suppressWarnings(glmer(form, d, family = binomial,
                   control = glmerControl(optimizer = o, optCtrl = list(maxfun = 2e5)))), error = function(e) NULL)
    if (is.null(m0)) next
    msg <- unlist(m0@optinfo$conv$lme4$messages)
    m <- m0
    if (!nzchar(paste(msg, collapse = "")) && m0@optinfo$conv$opt == 0) break
  }
  stopifnot(!is.null(m))
  list(d = d, model = m)
}
GL_FORM <- list(all       = y ~ zt * zd + grp * zd + (1 | species),   # group x depth term as well
                aloricate = y ~ zt * zd + (1 | species),
                tintinnid = y ~ zt * zd + (1 | species))
GL_COLS <- function(sel, g) which(sel & (g == "all" | grp2 == g))
gl_fits <- lapply(SETS, function(sel)
  lapply(setNames(names(GL_FORM), names(GL_FORM)), function(g) fit_glmm(GL_COLS(sel, g), GL_FORM[[g]])))

GLT <- do.call(rbind, lapply(names(gl_fits), function(sn) do.call(rbind, lapply(names(gl_fits[[sn]]), function(g) {
  m <- gl_fits[[sn]][[g]]$model
  co <- summary(m)$coefficients
  ci <- suppressMessages(confint(m, parm = "beta_", method = "Wald"))[rownames(co), , drop = FALSE]
  gz <- grep("^grp.*:zd$|^zd:grp", rownames(co), value = TRUE)
  data.frame(set = sn, subset = g, model = deparse1(GL_FORM[[g]]), n_species = nlevels(gl_fits[[sn]][[g]]$d$species),
             OR = exp(co["zt:zd", 1]), OR_lo = exp(ci["zt:zd", 1]), OR_hi = exp(ci["zt:zd", 2]), p = co["zt:zd", 4],
             grp_x_depth_est = if (length(gz)) co[gz, 1] else NA_real_,
             grp_x_depth_p   = if (length(gz)) co[gz, 4] else NA_real_,
             singular = isSingular(m))
}))))
U1 <- GLT[GLT$set == "main", ]

# ---- b: SES of the geometric-mean ESD, <= 200 m, within-group null ------------------------------
# For each sample: the observed mean log10 ESD of the detected species against random draws of the
# same numbers of aloricate and tintinnid species from the species of that group detected in the stratum.
ses_within <- function(cols, rows) {
  cols <- cols & colSums(PA[rows, , drop = FALSE]) > 0
  idx <- which(cols); L <- lesd[idx]; G <- grp2[idx]; N <- length(idx)
  La <- L[G == "aloricate"]; Lt <- L[G == "tintinnid"]
  out <- rep(NA_real_, nrow(PA))
  for (i in which(rows)) {
    r <- PA[i, idx]; k <- sum(r)
    if (k < 3 || k == N) next
    ka <- sum(r[G == "aloricate"]); kt <- k - ka
    nl <- replicate(NNULL, mean(c(La[sample.int(length(La), ka)], Lt[sample.int(length(Lt), kt)])))
    out[i] <- (mean(L[r]) - mean(nl)) / sd(nl)
  }
  out
}
ses_b <- cached("figS5_ses_within_v1", list(PA, esd, grp2, photic, tr$ESD_basis, NNULL), {
  set.seed(123); ses_m <- ses_within(fin, photic)
  set.seed(123); ses_s <- ses_within(fin & tr$ESD_basis %in% "own species", photic)
  list(main = ses_m, strict = ses_s)
})
SB <- do.call(rbind, lapply(names(ses_b), function(sn) {
  s <- sp_cor(ses_b[[sn]][photic], dat$depth[photic])
  data.frame(set = sn, rho = unname(s["rho"]), p = unname(s["p"]), n = unname(s["n"]))
}))

tshare <- rowSums(PA[, fin & grp2 == "tintinnid", drop = FALSE]) / rowSums(PA[, fin, drop = FALSE])
SBd <- data.frame(sample = dat$sample, depth = dat$depth, ld = log10(dat$depth + 1),
                  ses = ses_b$main, tshare = tshare)[photic, ]
SBd <- SBd[is.finite(SBd$ses), ]; SBd$x <- SBd$depth + 1
b_fit <- {
  m <- lm(ses ~ ld, SBd); gr <- data.frame(ld = seq(min(SBd$ld), max(SBd$ld), length.out = 60))
  pr <- predict(m, gr, se.fit = TRUE)
  data.frame(x = 10^gr$ld, fit = pr$fit, lo = pr$fit - 1.96 * pr$se.fit, hi = pr$fit + 1.96 * pr$se.fit)
}
b_lty <- sig_lty(SB$p[SB$set == "main"])
gl_all <- U1[U1$subset == "all", ]
b_glmm <- sprintf("'GLMM, ESD × depth: OR = %.2f [%.2f, %.2f],' ~ %s", gl_all$OR, gl_all$OR_lo, gl_all$OR_hi,
                  if (gl_all$p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%.3f'", gl_all$p))
p5b <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = .3) +
  geom_ribbon(data = b_fit, aes(x, ymin = lo, ymax = hi), fill = "grey50", alpha = .15) +
  geom_line(data = b_fit, aes(x, fit), colour = "grey25", linewidth = .75, linetype = b_lty) +
  geom_point(data = SBd, aes(x, ses, fill = tshare), shape = 21, size = 1.9, colour = "grey25", stroke = .3) +
  scale_fill_viridis_c(option = "D", begin = 0, end = .92, name = "Proportion of\ntintinnid species",
                      labels = scales::percent, limits = c(0, 1), breaks = c(0, .5, 1)) +
  scale_x_log10(breaks = c(1, 11, 51, 201), labels = c(0, 10, 50, 200), expand = expansion(mult = .05)) +
  scale_y_continuous(expand = expansion(mult = c(.05, .40))) +
  labs(x = "Depth (m)", y = "SES of ESD", title = "b") +
  stat_annot(1, 1.3, stat_expr_lab("SES, within-group null:", SB$rho[SB$set == "main"], SB$p[SB$set == "main"]), "grey20") +
  stat_annot(1, 2.6, b_glmm, "grey20") +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
  theme_ms + theme_fig + theme(legend.position = "bottom", legend.key.width = unit(1.1, "lines"))

# ---- a: geometric-mean ESD of detected species ------------------------------------------
U3 <- do.call(rbind, lapply(G3, function(g) {
  sel <- switch(g, all = rep(TRUE, ncol(PA)), aloricate = morph == "aloricate",
                tintinnid = morph != "aloricate")
  mlog <- apply(PA[, sel, drop = FALSE], 1, function(r) { r <- r & is.finite(lesd[sel]); if (any(r)) mean(lesd[sel][r]) else NA_real_ })
  data.frame(sample = dat$sample, station = dat$station, depth = dat$depth,
             log10_depth1 = log10(dat$depth + 1), group = g, meanESD_PA = 10^mlog)
}))
RT <- do.call(rbind, lapply(G3, function(g) do.call(rbind, lapply(c("whole", "photic", "aphotic"), function(st) {
  x <- U3[U3$group == g, ]
  k <- switch(st, whole = rep(TRUE, nrow(x)), photic = x$depth <= 200, aphotic = x$depth > 200)
  s <- sp_cor(x$meanESD_PA[k], x$depth[k])
  data.frame(group = g, stratum = st, rho_raw = unname(s["rho"]), p_raw = unname(s["p"]))
}))))
U3$group <- factor(U3$group, levels = G3)
U3$x <- U3$depth + 1
fit_seg <- function(d) {
  gr <- data.frame(log10_depth1 = seq(min(d$log10_depth1), max(d$log10_depth1), length.out = 60))
  m <- lm(meanESD_PA ~ log10_depth1, d); pr <- predict(m, gr, se.fit = TRUE)
  data.frame(x = 10^gr$log10_depth1, fit = pr$fit, lo = pr$fit - 1.96 * pr$se.fit, hi = pr$fit + 1.96 * pr$se.fit)
}
FITS <- do.call(rbind, lapply(G3, function(g) do.call(rbind, lapply(c("photic", "aphotic"), function(st) {
  d <- U3[U3$group == g & (if (st == "photic") U3$depth <= 200 else U3$depth > 200), ]
  f <- fit_seg(d); f$group <- g; f$seg <- st
  f$lty <- sig_lty(RT$p_raw[RT$group == g & RT$stratum == st]); f }))))
FITS$group <- factor(FITS$group, levels = G3); FITS$key <- interaction(FITS$group, FITS$seg)
c_lab <- function(g) { r <- RT[RT$group == g & RT$stratum == "photic", ]
  stat_expr_lab(sprintf("%s ≤200 m:", G3_LAB[g]), r$rho_raw, r$p_raw) }
p5c <- ggplot() +
  geom_vline(xintercept = 201, linetype = "22", colour = "grey40", linewidth = .4) +
  geom_ribbon(data = FITS, aes(x, ymin = lo, ymax = hi, fill = group, group = key), alpha = .13) +
  geom_line(data = FITS, aes(x, fit, colour = group, group = key, linetype = lty), linewidth = .75) +
  geom_point(data = U3, aes(x, meanESD_PA, colour = group), size = 1.2, alpha = .55, stroke = 0) +
  scale_linetype_identity() +
  scale_colour_manual(values = GCOL, labels = G3_LAB, name = NULL) +
  scale_fill_manual(values = GCOL, labels = G3_LAB, name = NULL) +
  scale_depth_x(sparse = TRUE) +
  scale_y_continuous(expand = expansion(mult = c(.05, .30))) +
  labs(x = "Depth (m)", y = "ESD (µm)", title = "a") +
  stat_annot(1, 1.3, c_lab("all"), GCOL[["all"]]) + stat_annot(1, 2.6, c_lab("aloricate"), GCOL[["aloricate"]]) +
  stat_annot(1, 3.9, c_lab("tintinnid"), GCOL[["tintinnid"]]) +
  theme_ms + theme_fig + theme(legend.position = "bottom")

# ---- c: GLMM of detection, ESD x depth, <= 200 m (main set; fitted above) -----------------------
u1_fits <- gl_fits$main[c("aloricate", "tintinnid")]   # predictions for the two groups

# predicted probability over a log-equidistant 0-200 m grid at the group's ESD P10/P50/P90
U1p <- do.call(rbind, lapply(names(u1_fits), function(sn) {
  m <- u1_fits[[sn]]$model; d <- u1_fits[[sn]]$d
  zt <- scale(log10(d$ESD)); zd <- scale(d$ld)
  qs_esd <- quantile(tapply(d$ESD, d$species, function(x) x[1]), c(.10, .50, .90), na.rm = TRUE)
  ld_grid <- seq(log10(0 + 1), log10(200 + 1), length.out = 10)
  beta <- summary(m)$coefficients[, 1]; V <- vcov(m)
  Xcols <- c("(Intercept)", "zt", "zd", "zt:zd")
  do.call(rbind, lapply(names(qs_esd), function(qn) do.call(rbind, lapply(ld_grid, function(l) {
    zt_val <- (log10(qs_esd[[qn]]) - attr(zt, "scaled:center")) / attr(zt, "scaled:scale")
    zd_val <- (l - attr(zd, "scaled:center")) / attr(zd, "scaled:scale")
    x <- setNames(c(1, zt_val, zd_val, zt_val * zd_val), Xcols)
    eta <- sum(x * beta[Xcols]); se <- sqrt(as.numeric(t(x) %*% V[Xcols, Xcols] %*% x))
    data.frame(subset = sn, ESD_level = qn, ESD_value = qs_esd[[qn]], depth = 10^l - 1,
               prob = plogis(eta), lo95 = plogis(eta - 1.96 * se), hi95 = plogis(eta + 1.96 * se))
  }))))
}))

dmin <- min(dat$depth[photic])
DG <- c(aloricate = "aloricate", tintinnid = "tintinnid")
U1p <- U1p[U1p$subset %in% names(DG) & U1p$depth >= dmin, ]
U1p$panel <- factor(G3_LAB[U1p$subset], levels = G3_LAB[names(DG)])
U1p$lvl <- factor(U1p$ESD_level, levels = c("10%", "50%", "90%"), labels = c("P10", "P50", "P90"))
LVL_COL <- c(P10 = "#E69F00", P50 = "#009E73", P90 = "#5D3A9B")
SUBSET_LTY <- c(aloricate = "solid", tintinnid = "solid")
U1p$key <- paste(U1p$subset, U1p$lvl)
tert <- cut(esd, c(-Inf, ESD_CUTS, Inf), right = FALSE, labels = c("P10", "P50", "P90"))
obs <- do.call(rbind, lapply(names(DG), function(g) do.call(rbind, lapply(levels(tert), function(t) {
  sel <- !is.na(tert) & tert == t & (if (g == "aloricate") morph == "aloricate" else morph != "aloricate")
  if (!sum(sel)) return(NULL)
  data.frame(subset = g, lvl = t, n_sp = sum(sel), x = dat$depth[photic] + 1,
             frac = rowMeans(comm[photic, sel, drop = FALSE] > 0)) }))))
obs$panel <- factor(G3_LAB[obs$subset], levels = levels(U1p$panel))
obs$lvl <- factor(obs$lvl, levels = c("P10", "P50", "P90"))
orl <- data.frame(panel = factor(G3_LAB[names(DG)], levels = levels(U1p$panel)),
  lab = sapply(names(DG), function(g) { r <- U1[U1$subset == g, ]
    sprintf("'OR = %.2f [%.2f, %.2f],' ~ %s", r$OR, r$OR_lo, r$OR_hi,
            if (r$p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%.3f'", r$p)) }))
p5d <- ggplot(U1p, aes(depth + 1, prob, colour = lvl)) +
  geom_point(data = obs, aes(x, frac, colour = lvl), size = 1.0, alpha = .40, stroke = 0, inherit.aes = FALSE) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = lvl, group = key), colour = NA, alpha = .10) +
  geom_line(aes(group = key, linetype = subset), linewidth = .8) +
  facet_wrap(~ panel) +
  geom_text(data = orl, aes(x = 1.6, y = 1.13, label = lab), inherit.aes = FALSE, hjust = 0, vjust = 1,
            size = 2.2, colour = "grey20", parse = TRUE) +
  scale_colour_manual(values = LVL_COL, name = "ESD percentile") +
  scale_fill_manual(values = LVL_COL, guide = "none") +
  scale_linetype_manual(values = SUBSET_LTY, guide = "none") +
  scale_x_log10(breaks = c(1, 11, 51, 201), labels = c(0, 10, 50, 200)) +
  scale_y_continuous(limits = c(0, 1.14), breaks = seq(0, 1, .25)) +
  labs(x = "Depth (m)", y = "Detection probability", title = "c") +
  theme_ms + theme_fig + theme(legend.position = "bottom")

# ---- assemble -------------------------------------------------------------------------------
# a spectrum centre (p5c), b SES (p5b), c GLMM (p5d)
FIG <- (p5c + p5b + plot_layout(widths = c(1.15, 1))) / p5d
save_figure(FIG, "FigS4_community_esd", width = 7.2, height = 6.4)

# ---- table ----------------------------------------------------------------------------------
TAB_DIR <- here::here("figures", "tables"); dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
TCOLS <- c("panel", "set", "subset", "model", "stratum", "rho", "OR", "OR_lo", "OR_hi", "p", "n", "n_species",
           "grp_x_depth_est", "grp_x_depth_p", "singular")
tfill <- function(d) { for (cn in setdiff(TCOLS, names(d))) d[[cn]] <- NA; d[, TCOLS] }
STAB <- rbind(
  tfill(data.frame(panel = "b", SB, subset = "all", model = "SES within-group null, stratum pool", stratum = "photic")),
  tfill(data.frame(panel = "c", GLT)),
  tfill(data.frame(panel = "a", set = "main", subset = RT$group, stratum = RT$stratum, rho = RT$rho_raw, p = RT$p_raw)))
write.csv(STAB, file.path(TAB_DIR, "FigS4_stats.csv"), row.names = FALSE)

# ---- numbers --------------------------------------------------------------------------------
cat(sprintf("ESD cuts (33rd / 66th percentile): %.2f / %.2f um\n", ESD_CUTS[1], ESD_CUTS[2]))
cat(sprintf("NNULL = %d\n", NNULL))
cat("b  SES (within-group null, stratum pool) vs depth, <= 200 m:\n"); print(SB, row.names = FALSE, digits = 3)
cat("c  geometric-mean ESD vs depth:\n"); print(RT, row.names = FALSE, digits = 3)
cat("d  GLMM (all sets):\n"); print(GLT, row.names = FALSE, digits = 3)
