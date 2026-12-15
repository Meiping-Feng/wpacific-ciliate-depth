# =============================================================================
#  FigS1_rarefaction.R -- Fig. S1: species rarefaction curves of the 53 samples.
#
#  Self-contained: data/ -> curves -> figure. Depends only on functions.R.
#  Output: figures/FigS1_rarefaction.png
#
#  Run from anywhere inside the repository:
#    Rscript Code/FigS1_rarefaction.R
#
#  Method
#    - Raw (unrarefied) read table, all 61 species; expected species richness
#      at increasing read depths by vegan::rarefy (steps of 500 reads, plus the
#      rarefaction depth and the library size of each sample).
#    - One curve per sample, coloured by depth zone; dashed line = rarefaction
#      depth (12,493 reads, the smallest library).
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")

S    <- round(comm_raw)
Nsp  <- rowSums(S)
STEP <- 500
cur <- do.call(rbind, lapply(seq_len(nrow(S)), function(i) {
  ss <- sort(unique(c(seq(1, Nsp[i], by = STEP), RARE_DEPTH, Nsp[i])))
  data.frame(sample = rownames(S)[i], zone = dat$zone5[i], size = ss,
             rich = as.numeric(vegan::rarefy(S[i, ], sample = ss)))
}))

p <- ggplot(cur, aes(size, rich, group = sample, colour = zf(zone))) +
  geom_line(linewidth = .45, alpha = .9) +
  geom_vline(xintercept = RARE_DEPTH, linetype = "dashed", colour = "grey30") +
  annotate("text", x = RARE_DEPTH, y = Inf, label = "12,493 reads (rarefaction depth)",
           hjust = -.03, vjust = 1.5, size = 2.6, colour = "grey25") +
  scale_colour_manual(values = ZONE_COL, labels = ZONE_LAB_SHORT, name = ZONE_LEG_TITLE, drop = FALSE) +
  scale_x_continuous(labels = scales::comma) +
  labs(x = "Sequencing depth (ciliate reads)", y = "Expected species richness") +
  guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 1.2))) +
  theme_ms + theme(legend.position = "bottom")
save_figure(p, "FigS1_rarefaction", width = 6.2, height = 4.4, dpi = 300, pdf = FALSE)

# ---- numbers -------------------------------------------------------------------------------
at <- cur[cur$size == RARE_DEPTH, ]
cat(sprintf("Library size: %s-%s reads; expected richness at %s reads: %.1f-%.1f (median %.1f)\n",
            format(min(Nsp), big.mark = ","), format(max(Nsp), big.mark = ","),
            format(RARE_DEPTH, big.mark = ","), min(at$rich), max(at$rich), median(at$rich)))
