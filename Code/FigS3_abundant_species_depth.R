# =============================================================================
#  FigS3_abundant_species_depth.R -- the twelve species with the highest mean
#  relative abundance and their depth trends. Fig. S3; its statistics are
#  reported in Table S1.
#
#  Self-contained: data/ -> statistics -> figure. Depends only on functions.R.
#  Output: figures/FigS3_abundant_species_depth.{pdf,png}
#
#  Run from anywhere inside the repository:
#    Rscript Code/FigS3_abundant_species_depth.R
#
#  Method
#    - Species ranked by mean relative abundance (rarefied table; within-sample share of reads, mean
#      over the 53 samples); the twelve species with a mean relative abundance >= 1 % are shown.
#    - Numbers 1-6 mark the core species (occupancy >= 90 %), numbered by mean relative abundance as in
#      Fig. 3a (key: figures/tables/Fig3_core_species_key.csv); unnumbered species are intermediate.
#    - Left: mean relative abundance (bar colour = lorica type). Right: Spearman rho of the species'
#      relative abundance with log10(depth + 1) (Fisher-z 95 % CI, SE = sqrt(1.06 / (n - 3))) for all depths, <= 200 m and > 200 m;
#      filled = significant after Benjamini-Hochberg correction over all 59 species within each sample set.
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(ggpattern))
set.seed(123)

ABU_PCT <- 1      # mean relative abundance (%) of a species shown in the figure
OCC_CORE <- 0.90  # occupancy >= : core

dat$zone5 <- zf(dat$zone5)
ld  <- log10(dat$depth + 1)
rel <- comm / rowSums(comm)
share <- 100 * colMeans(rel)
occ   <- colMeans(comm > 0)
sp_ord <- colnames(comm)[order(-share)]
abu <- sp_ord[share[sp_ord] >= ABU_PCT]
stopifnot(length(abu) == 12)
core_sp <- colnames(comm)[occ >= OCC_CORE]; core_sp <- core_sp[order(-share[core_sp])]
stopifnot(length(core_sp) == 6)
core_num <- setNames(seq_along(core_sp), core_sp)

italic_sp_list <- function(x) {
  genus <- sub("^(\\S+).*", "\\1", x)
  is_indet <- grepl("^\\S+\\s+sp\\.", x)
  seen <- character(0); out <- character(length(x))
  for (i in seq_along(x)) {
    out[i] <- if (!is_indet[i] && genus[i] %in% seen)
      sprintf("italic('%s. %s')", substr(genus[i], 1, 1), sub("^\\S+\\s+", "", x[i]))
    else sprintf("italic('%s')", x[i])
    seen <- c(seen, genus[i])
  }
  out
}
# a bold number in front of the core species; the others get a blank of the same width
num_prefix <- ifelse(abu %in% core_sp, sprintf("bold('%d')~~", core_num[abu]), "phantom(bold('0'))~~")

d_rows <- c(abu, "Other")
ypos_of <- function(sp) as.numeric(factor(sp, levels = rev(d_rows)))
d_lab <- setNames(c(paste0(num_prefix, italic_sp_list(abu)), "'Other'"), d_rows)
row_sep <- seq(1.5, length(d_rows) - 0.5, by = 1)
Y_LIM <- c(0.45, length(d_rows) + 0.55)

grp3_of <- function(sp) {
  i <- match(sp, colnames(comm)); lt <- tr$lorica_type[i]
  ifelse(tr$morphotype[i] != "loricate", "Aloricate",
         ifelse(lt %in% c("partially agglutinated", "totally agglutinated"), "Agglutinated",
                ifelse(lt == "hyaline", "Hyaline", "Aloricate")))
}
GRP3_BAR_COL  <- GRP3_COL[c("Aloricate", "Hyaline", "Agglutinated")]
GRP3_BAR_PATT <- c(Aloricate = "none", Hyaline = "none", Agglutinated = "stripe")
share_df <- data.frame(sp = abu, ypos = ypos_of(abu), share = share[abu],
                       grp3 = factor(grp3_of(abu), levels = names(GRP3_BAR_COL)))
share_df$patt <- GRP3_BAR_PATT[as.character(share_df$grp3)]
oth <- data.frame(ypos = ypos_of("Other"), share = 100 - sum(share[abu]))

SETS <- list(`All depths` = rep(TRUE, nrow(dat)), `≤200 m` = dat$depth <= 200, `>200 m` = dat$depth > 200)
raw_ci <- function(rho, n) { z <- atanh(rho); se <- sqrt(1.06 / (n - 3)); c(tanh(z - 1.96 * se), tanh(z + 1.96 * se)) }
trend <- do.call(rbind, lapply(names(SETS), function(nm) {
  ix <- SETS[[nm]]
  r  <- t(vapply(colnames(comm), function(s) sp_cor(rel[ix, s], ld[ix]), numeric(3)))
  bh <- p.adjust(r[, "p"], "BH")
  d  <- data.frame(set = nm, sp = abu, n = r[abu, "n"], rho = r[abu, "rho"], p = r[abu, "p"], BH = bh[abu])
  cc <- t(mapply(raw_ci, d$rho, d$n)); d$lo <- cc[, 1]; d$hi <- cc[, 2]
  d$ypos <- ypos_of(abu); d$sig <- d$BH < 0.05; d
}))
trend$set <- factor(trend$set, levels = names(SETS))
set_n <- vapply(SETS, sum, 0)
set_title <- setNames(sprintf("%s (n=%d)", names(SETS), set_n), names(SETS))

ts <- theme_ms + theme(legend.title = element_text(size = 8), legend.text = element_text(size = 8),
                       legend.key.size = unit(10, "pt"), legend.position = "bottom")
p_share <- ggplot(share_df, aes(y = ypos, x = share, fill = grp3, pattern = patt)) +
  geom_hline(yintercept = row_sep, linewidth = .25, colour = "grey88", linetype = "22") +
  geom_col_pattern(orientation = "y", width = .68, colour = "grey25", linewidth = .25,
                   pattern_fill = "white", pattern_colour = NA, pattern_density = 0.32,
                   pattern_spacing = 0.03, pattern_angle = 45, pattern_key_scale_factor = 0.5) +
  geom_col(data = oth, aes(y = ypos, x = share), inherit.aes = FALSE, orientation = "y",
           width = .68, fill = "grey85", colour = "grey25", linewidth = .25) +
  geom_text(data = rbind(data.frame(ypos = share_df$ypos, share = share_df$share), oth),
            aes(y = ypos, x = share, label = sprintf("%.1f", share)), inherit.aes = FALSE,
            hjust = -0.25, size = 2.2, colour = "grey20") +
  scale_fill_manual(values = GRP3_BAR_COL, name = "Group", drop = FALSE,
                    guide = guide_legend(nrow = 1, override.aes = list(
                      pattern = unname(GRP3_BAR_PATT[names(GRP3_BAR_COL)])))) +
  scale_pattern_manual(values = c(stripe = "stripe", none = "none"), guide = "none") +
  scale_x_continuous(limits = c(0, 46), breaks = c(0, 10, 20, 30, 40), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(breaks = seq_along(d_rows), labels = function(z) parse(text = d_lab[rev(d_rows)][z]),
                     limits = Y_LIM, expand = expansion(add = 0)) +
  labs(x = "Mean relative abundance (%)", y = NULL, title = "") +
  ts + theme(axis.text.y = element_text(size = 7.4), panel.grid.major = element_blank(), axis.ticks.y = element_blank())

rho_panel <- function(nm, ttl) {
  d <- subset(trend, set == nm)
  ggplot(d, aes(rho, ypos)) +
    geom_hline(yintercept = row_sep, linewidth = .25, colour = "grey88", linetype = "22") +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "grey55") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = .35, colour = "grey40") +
    geom_point(aes(fill = sig), shape = 21, size = 2.0, colour = "grey20", stroke = .3) +
    geom_text(data = subset(d, sig), aes(x = hi, label = "*"), hjust = -0.35, vjust = 0.78, size = 3.3, colour = "grey15") +
    scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "white"), guide = "none") +
    scale_x_continuous(limits = c(-0.9, 0.9), breaks = c(-0.5, 0, 0.5)) +
    scale_y_continuous(breaks = seq_along(d_rows), labels = NULL, limits = Y_LIM, expand = expansion(add = 0)) +
    labs(x = expression("Spearman "*rho), y = NULL, title = ttl) +
    ts + theme(axis.ticks.y = element_blank(), panel.grid.major.y = element_blank(),
               plot.title = element_text(face = "plain", size = 7.4, hjust = .5))
}
p_r1 <- rho_panel("All depths", set_title[["All depths"]])
p_r2 <- rho_panel("≤200 m", set_title[["≤200 m"]])
p_r3 <- rho_panel(">200 m", set_title[[">200 m"]])

fig <- (p_share + p_r1 + p_r2 + p_r3 + guide_area()) +
  plot_layout(design = "ABCD
EEEE", widths = c(1.7, 1, 1, 1), heights = c(1, .07), guides = "collect") &
  theme(legend.position = "bottom", legend.justification = "center", legend.text = element_text(size = 8))
save_figure(fig, "FigS3_abundant_species_depth", width = 7.2, height = 4.4)

dir.create(file.path(FIG_DIR, "tables"), showWarnings = FALSE)
write.csv(transform(trend[, c("set", "sp", "n", "rho", "lo", "hi", "p", "BH", "sig")], core_number = core_num[sp]),
          file.path(FIG_DIR, "tables", "FigS3_abundant_species_depth_stats.csv"), row.names = FALSE)
cat(sprintf("shown: %d species, %.2f%% of reads; core numbers: %s\n", length(abu), sum(share[abu]),
            paste(sprintf("%d %s", core_num, names(core_num)), collapse = "; ")))
cat("core species not among the twelve:", setdiff(core_sp, abu), "\n")
print(transform(trend[, c("set", "sp", "n", "rho", "lo", "hi", "BH", "sig")],
                rho = round(rho, 3), lo = round(lo, 3), hi = round(hi, 3), BH = signif(BH, 3)), row.names = FALSE)
