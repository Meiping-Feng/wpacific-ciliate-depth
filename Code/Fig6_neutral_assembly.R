# =============================================================================
#  Fig6_neutral_assembly.R -- neutral community model (NCM) and normalized
#  stochasticity ratio (NST) for samples <= 200 m and > 200 m.
#
#  Panels a and b are computed here from data/; panels c and d read the NST
#  results in data/nst_group_x_zone.csv and data/nst_compare.csv.
#  Depends on functions.R, minpack.lm and NST. NCM bootstraps and NST are
#  cached in cache/fig6_ncm_nst.RData (a full run takes several minutes).
#  Output: figures/Fig6_neutral_assembly.{pdf,png}
#
#  Run from anywhere inside the repository:
#    Rscript Code/Fig6_neutral_assembly.R
#
#  Method (rarefied table, N = 12,493 reads per sample; seed 123)
#    - NCM (Sloan et al. 2006): detection frequency of each species ~ its mean
#      relative abundance within the layer, fitted for m by nlsLM; R2 = 1 -
#      SS_res / SS_tot; 95% CIs of m and R2 from 1,000 bootstrap resamples of
#      the samples; species above / within / below the Wilson 95% band.
#    - NST (NST::tNST): Jaccard, presence-absence, PF null model, 1,000
#      randomisations, 1,000 bootstraps (nst.boot), for all species,
#      aloricates and tintinnids, by depth zone and by layer (<= 200 m, > 200 m).
#    - a  NCM fits; b  species above / within / below the band by group
#      (aloricate, hyaline, agglutinated); c  NST by depth zone (observed,
#      bootstrap mean +- 1.96 SD); d  NST <= 200 m vs > 200 m with bootstrap P.
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
suppressPackageStartupMessages({ library(minpack.lm); library(NST) })
N    <- RARE_DEPTH
NB   <- as.integer(Sys.getenv("NB", "1000"))        # NCM bootstrap resamples
RAND <- as.integer(Sys.getenv("NRAND", "1000"))   # NST randomisations and bootstraps

grp   <- ifelse(tr$morphotype == "aloricate", "aloricate",
                ifelse(tr$lorica_type == "hyaline", "hyaline", "agglutinated"))
layer <- ifelse(dat$depth <= 200, "photic", "aphotic")

# Wilson score interval for a proportion p from n trials
wilson <- function(p, n, z = 1.96) {
  den <- 1 + z^2 / n; ctr <- (p + z^2 / (2 * n)) / den
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  cbind(lo = ctr - hw, hi = ctr + hw)
}
ncm_fit <- function(m) {
  m <- m[, colSums(m) > 0, drop = FALSE]
  p <- colMeans(m) / N; freq <- colMeans(m > 0)
  f <- function(p, m) pbeta(1 / N, N * m * p, N * m * (1 - p), lower.tail = FALSE)
  # warnings silenced: NaNs from pbeta at trial values of m during the search, and
  # an occasional iteration limit in bootstrap resamples (fits are kept as returned)
  fit <- tryCatch(suppressWarnings(nlsLM(freq ~ f(p, m), start = list(m = 0.1))), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  pred <- as.numeric(predict(fit))
  list(m = unname(coef(fit)), R2 = 1 - sum((freq - pred)^2) / sum((freq - mean(freq))^2),
       p = p, freq = freq, pred = pred, n = nrow(m))
}

res <- cached("fig6_ncm_nst", list(comm, layer, grp, NB, RAND), {
  set.seed(123)
  SM <- list(); SP <- list()
  for (z in c("photic", "aphotic")) {
    mz  <- comm[layer == z, , drop = FALSE]
    fit <- ncm_fit(mz)
    bs  <- t(replicate(NB, { b <- ncm_fit(mz[sample(nrow(mz), replace = TRUE), , drop = FALSE])
                             if (is.null(b)) c(NA, NA) else c(b$m, b$R2) }))
    qr  <- quantile(bs[, 2], c(.025, .975), na.rm = TRUE)
    SM[[z]] <- data.frame(layer = z, n_samples = fit$n, n_species = length(fit$p), m = fit$m,
                          R2 = fit$R2, R2_lo = qr[[1]], R2_hi = qr[[2]])
    ci  <- wilson(fit$pred, fit$n)
    SP[[z]] <- data.frame(layer = z, species = names(fit$p), group = grp[match(names(fit$p), tr$species)],
                          obs_freq = fit$freq, mean_relabund = fit$p,
                          position = ifelse(fit$freq > ci[, "hi"], "above",
                                            ifelse(fit$freq < ci[, "lo"], "below", "within")))
  }
  g   <- data.frame(grp = layer, row.names = rownames(comm))
  bin <- (comm[, colSums(comm) > 0] > 0) * 1
  invisible(capture.output({   # keep the console free of NST progress messages
    nst <- tNST(comm = bin, group = g, dist.method = "jaccard", abundance.weighted = FALSE, rand = RAND,
                nworker = 1, null.model = "PF", output.rand = TRUE, SES = FALSE, RC = FALSE)
    bt  <- nst.boot(nst.result = nst, group = g, rand = RAND, trace = FALSE, nworker = 1)
  }))
  list(SM = do.call(rbind, SM), SP = do.call(rbind, SP), NB = bt$summary, NC = bt$compare)
})
SM <- res$SM; SP <- res$SP
NB <- res$NB; NC <- res$NC

LAY <- c(photic = "≤200 m", aphotic = ">200 m")
GL  <- c("aloricate", "hyaline", "agglutinated")
GLAB <- c(aloricate = "Aloricate", hyaline = "Hyaline", agglutinated = "Agglutinated")
fill_v <- c(aloricate = unname(GRP3_COL[["Aloricate"]]), hyaline = unname(GRP3_COL[["Hyaline"]]), agglutinated = "white")
col_v  <- c(aloricate = "grey25", hyaline = "grey25", agglutinated = unname(GRP3_COL[["Agglutinated"]]))

# ---- a: NCM ---------------------------------------------------------------------------
SP$group <- factor(SP$group, GL); SP$layer <- factor(SP$layer, names(LAY))
SP$stk <- ifelse(SP$group == "agglutinated", .9, .3)
grid <- do.call(rbind, lapply(seq_len(nrow(SM)), function(i) {
  p <- 10^seq(-7, log10(.6), length.out = 300); m <- SM$m[i]
  f <- pbeta(1 / N, N * m * p, N * m * (1 - p), lower.tail = FALSE); w <- wilson(f, SM$n_samples[i])
  data.frame(layer = SM$layer[i], p = p, f = f, lo = w[, "lo"], hi = w[, "hi"]) }))
grid$layer <- factor(grid$layer, names(LAY))
ann <- data.frame(layer = factor(SM$layer, names(LAY)),
                  lab = sprintf("R² = %.2f [%.2f, %.2f]\nm = %.4f", SM$R2, SM$R2_lo, SM$R2_hi, SM$m))
p8a <- ggplot() +
  geom_ribbon(data = grid, aes(p, ymin = lo, ymax = hi), fill = "grey85", alpha = .7) +
  geom_line(data = grid, aes(p, f), colour = "grey30", linewidth = .6) +
  geom_point(data = SP, aes(mean_relabund, obs_freq, fill = group, colour = group, stroke = stk),
             shape = 21, size = 1.9, alpha = .9) +
  geom_text(data = ann, aes(x = 1e-7, y = 1.0, label = lab), hjust = 0, vjust = 1, size = 2.4, colour = "grey20") +
  facet_wrap(~ layer, nrow = 1, labeller = as_labeller(LAY)) +
  scale_fill_manual(values = fill_v, labels = GLAB, name = NULL) +
  scale_colour_manual(values = col_v, labels = GLAB, name = NULL) +
  scale_discrete_identity(aesthetics = "stroke") +
  guides(fill = guide_legend(override.aes = list(size = 2.4, stroke = c(.3, .3, .9), colour = unname(col_v)))) +
  scale_x_log10(breaks = 10^(-7:-1), labels = function(x) parse(text = paste0("10^", log10(x)))) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, .25)) +
  labs(x = "Mean relative abundance", y = "Detection frequency", title = "a") +
  theme_ms + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0))

# ---- c: NST by depth zone --------------------------------------------------------------
# NST per taxon group x depth zone and layer (Jaccard PA, PF null, 1,000 randomisations and bootstraps)
nst_dir <- here::here("data")
NZ  <- read.csv(file.path(nst_dir, "nst_group_x_zone.csv")); NC3 <- read.csv(file.path(nst_dir, "nst_compare.csv"))
NZ  <- NZ[NZ$grouping == "zone5", ]
NZ$zone <- factor(NZ$group, c("SRF", "EPI", "MESO", "BAT", "ABY"))
SUBL <- c(all = "All species (59)", aloricate = "Aloricate (40)", tintinnid = "Tintinnid (19)")
NZ$sub <- factor(NZ$sub, names(SUBL))
NC3 <- NC3[NC3$grouping == "layer2", ]
pn <- setNames(NC3$p.count, NC3$sub)
nst_col <- c(all = "grey30", aloricate = unname(GRP3_COL[["Aloricate"]]), tintinnid = unname(GRP3_COL[["Hyaline"]]))
p8nz <- ggplot(NZ, aes(zone, NST, colour = sub, group = sub)) +
  geom_hline(yintercept = .5, linetype = "22", colour = "grey35") +
  geom_errorbar(aes(ymin = boot_mean - 1.96 * boot_sd, ymax = boot_mean + 1.96 * boot_sd), width = .15) +
  geom_line(linewidth = .5) + geom_point(size = 2) +
  facet_wrap(~ sub, nrow = 1, labeller = as_labeller(SUBL)) +
  scale_colour_manual(values = nst_col, guide = "none") +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, .25)) +
  labs(x = NULL, y = "NST (Jaccard, PF null)", title = "c") +
  theme_ms + theme(axis.text.x = element_text(angle = 40, hjust = 1))

# ---- b: species above / within / below the neutral band --------------------------------
CNT <- do.call(rbind, lapply(names(LAY), function(z) {   # combinations present in each layer
  d <- SP[SP$layer == z, ]
  as.data.frame(table(layer = as.character(d$layer), group = as.character(d$group), position = d$position))
}))
CNT$group <- factor(CNT$group, GL); CNT$layer <- factor(CNT$layer, names(LAY))
CNT$position <- factor(CNT$position, c("above", "within", "below"))
tot <- aggregate(Freq ~ layer + group, CNT, sum)
CNT <- merge(CNT, tot, by = c("layer", "group"), suffixes = c("", "_tot"))
CNT$share <- CNT$Freq / CNT$Freq_tot
p8b <- ggplot(CNT, aes(group, share, fill = position)) +
  geom_col(width = .7, colour = "white", linewidth = .25, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(Freq > 0, Freq, "")), position = position_stack(vjust = .5, reverse = TRUE),
            size = 2, colour = "grey15") +
  facet_wrap(~ layer, nrow = 1, labeller = as_labeller(LAY)) +
  scale_fill_manual(values = c(above = "#E0A458", within = "#CFE3E0", below = "#6FA8A0"),
                    labels = c(above = "Above", within = "Within", below = "Below"), name = NULL) +
  scale_x_discrete(labels = GLAB) +
  scale_y_continuous(labels = scales::percent, breaks = c(0, .5, 1), expand = expansion(c(0, .02))) +
  labs(x = NULL, y = "Proportion of species", title = "b") +
  theme_ms + theme(legend.position = "bottom", legend.key.size = unit(.3, "cm"), legend.text = element_text(size = 6.5),
                   legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0),
                   axis.text = element_text(size = 6.5), axis.text.x = element_text(size = 6, angle = 40, hjust = 1), axis.title = element_text(size = 8),
                   strip.text = element_text(size = 7))

# ---- d: NST <=200 m vs >200 m per group --------------------------------------------------
NL <- read.csv(file.path(nst_dir, "nst_group_x_zone.csv")); NL <- NL[NL$grouping == "layer2", ]
NL$sub <- factor(NL$sub, names(SUBL)); NL$layer <- factor(NL$group, c("le200", "gt200"), c("≤200 m", ">200 m"))
nl_lab <- data.frame(sub = factor(names(SUBL), names(SUBL)), y = 1.08, lab = sprintf("P = %.3f", pn[names(SUBL)]))
p8d <- ggplot(NL, aes(sub, NST, colour = sub, shape = layer, group = sub)) +
  geom_hline(yintercept = .5, linetype = "22", colour = "grey35") +
  geom_errorbar(aes(ymin = boot_mean - 1.96 * boot_sd, ymax = boot_mean + 1.96 * boot_sd), width = .2,
                position = position_dodge(.5)) +
  geom_point(size = 2.2, fill = "white", stroke = .8, position = position_dodge(.5)) +
  geom_text(data = nl_lab, aes(sub, y, label = lab), inherit.aes = FALSE, size = 2.3, colour = "grey20") +
  scale_colour_manual(values = nst_col, guide = "none") +
  scale_shape_manual(values = c("≤200 m" = 16, ">200 m" = 21), name = NULL) +
  scale_x_discrete(labels = c(all = "All", aloricate = "Aloricate", tintinnid = "Tintinnid")) +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, .25)) +
  labs(x = NULL, y = "NST (Jaccard, PF null)", title = "d") +
  theme_ms + theme(legend.position = "bottom", axis.text.x = element_text(size = 7, angle = 40, hjust = 1),
                   legend.margin = margin(0, 0, 0, 0))

# ---- assemble ------------------------------------------------------------------------------
FIG <- ((p8a | p8b) + plot_layout(widths = c(2.5, 1))) / ((p8nz | p8d) + plot_layout(widths = c(3, 1))) + plot_layout(heights = c(1.15, 1))
save_figure(FIG, "Fig6_neutral_assembly", width = FIG_W, height = 6.0)

# ---- numbers -------------------------------------------------------------------------------
print(SM, row.names = FALSE, digits = 3)
print(NZ[, c("sub", "group", "NST", "boot_mean", "boot_sd")], row.names = FALSE, digits = 3)
cat("NST <=200 m vs >200 m, bootstrap P:", paste(names(pn), round(pn, 4), collapse = "; "), "\n")
print(xtabs(Freq ~ layer + position, CNT))
