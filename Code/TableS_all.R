# =============================================================================
#  TableS_all.R -- supplementary tables S1-S4 and Fig. 7 additional statistics (CSV).
#
#  Self-contained: data/ and the statistics tables written by the figure scripts
#  -> figures/tables/TableS*.csv. Run it AFTER the figure scripts (run_all.R does).
#  Depends on functions.R, betapart and ape.
#
#  Input : data/*.csv (through functions.R);
#          figures/tables/{Fig2_stats_depth_rho, Fig3_core_species_key, Fig3_stats,
#          Fig4_alpha_depth_ranges, Fig4_alpha_zone_KW, Fig4_pairwise_PERMANOVA, Fig5_stats,
#          Fig7_stats, FigS4_stats, FigS5_sizediv_null, FigS3_abundant_species_depth_stats}.csv
#  Output: figures/tables/TableS1.csv ... TableS4.csv, TableS1_references.csv, Fig7_additional_stats.csv.
#  Cache : slow permutation tests in cache/ (cached(), see functions.R).
#
#  Run from anywhere inside the repository:
#    Rscript Code/TableS_all.R
#
#  Tables
#    S1  the 59 species: group, occupancy class (as Fig. 3), occupancy and mean relative
#        abundance, sizes (traits.csv as given), depth correlations of the 12 most abundant
#        species. TableS1_references.csv = the references cited in traits.csv.
#    S2  PERMANOVA / PERMDISP / Mantel results (long table; block A-D, see below).
#    S3  size-structure tests: SES (null model), GLMM odds ratios and Rao Q null models.
#    S4  other tests reported in the main text: exact P values that are given neither in
#        Tables S2-S3 nor on a figure (collected from the tables above, nothing recomputed).
#    Fig7_additional_stats  Fig. 7 statistics and extra per-sample tests.
#
#  Conventions: rarefied table, presence-absence, square-root Jaccard (sqrt.dist /
#  betadisper on sqrt(D) around the spatial median, vegan default, as Fig. 4a), no station term, set.seed(123) before every test,
#  9,999 permutations. Mantel P values are one-sided (vegan default, positive association).
#  S2 blocks: A zone PERMANOVA + PERMDISP (Fig. 4a); B pairwise PERMANOVA (Fig. 4);
#  C depth PERMANOVA from Fig5_stats.csv (whole = zone5, le200 = log10(depth+1));
#  C': > 200 m PERMANOVA and whole-water-column PERMDISP of the Fig. 5 distances;
#  D Mantel / partial Mantel (controlling geographic distance) of the dissimilarity
#  against vertical distance (log10(depth+1)).
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
source(here::here("Code", "functions.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(betapart))
if (!requireNamespace("ape", quietly = TRUE)) stop("Package 'ape' is required.")
SEED  <- 123
NPERM <- as.integer(Sys.getenv("NPERM", "9999"))
TAB_DIR <- here::here("figures", "tables")
dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
need <- c("Fig2_stats_depth_rho", "Fig3_core_species_key", "Fig3_stats", "Fig4_alpha_depth_ranges",
          "Fig4_alpha_zone_KW", "Fig4_pairwise_PERMANOVA", "Fig5_stats", "Fig7_stats", "FigS4_stats",
          "FigS5_sizediv_null", "FigS3_abundant_species_depth_stats")
miss <- need[!file.exists(file.path(TAB_DIR, paste0(need, ".csv")))]
if (length(miss)) stop("Run the figure scripts first; missing in figures/tables: ", paste(miss, collapse = ", "))
rd <- function(f) read.csv(file.path(TAB_DIR, paste0(f, ".csv")), check.names = FALSE,
                           stringsAsFactors = FALSE, fileEncoding = "UTF-8")
# write a table; doubles to 8 significant digits (sig = FALSE keeps all digits)
wr <- function(x, f, sig = TRUE) {
  if (sig) x[] <- lapply(x, function(v) if (is.double(v)) signif(v, 8) else v)
  write.csv(x, file.path(TAB_DIR, paste0(f, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  message(sprintf("  %s: %d rows x %d cols", f, nrow(x), ncol(x)))
  invisible(x)
}
LE <- "\u2264200 m"; GT <- ">200 m"            # labels used by FigS3_abundant_species_depth_stats.csv

# ---- shared objects ---------------------------------------------------------------------
z5  <- zf(dat$zone5)
dep <- dat$depth
ld  <- log10(dep + 1)
le200 <- dep <= 200
STRATA <- list(whole = rep(TRUE, nrow(dat)), le200 = le200, gt200 = !le200)
pa  <- 1 * (comm > 0)
GROUPS <- list(all       = rep(TRUE, ncol(pa)),
               aloricate = tr$morphotype == "aloricate",
               tintinnid = tr$morphotype == "loricate",
               hyaline   = tr$lorica_type == "hyaline")
esd_sp <- setNames(tr$ESD_um, tr$species)
stopifnot(identical(rownames(comm), env$OTU_ID), identical(colnames(comm), tr$species))

# =============================================================================
#  S1: species (occupancy classes as in Fig3_composition.R)
# =============================================================================
PA  <- comm > 0
rel <- comm / rowSums(comm)
occ <- colMeans(PA); mean_rel <- colMeans(rel)
cls <- ifelse(occ >= 0.90, "core", ifelse(occ > 0.10, "intermediate", "satellite"))
core_no <- rep(NA_integer_, ncol(comm))
ci <- which(cls == "core"); ci <- ci[order(-mean_rel[ci])]      # core species by mean relative abundance
core_no[ci] <- seq_along(ci)
key <- rd("Fig3_core_species_key")
if (!identical(colnames(comm)[ci], key$species) || !identical(seq_along(ci), as.integer(key$number)))
  stop("core species / numbering differ from Fig3_core_species_key.csv")

ab <- rd("FigS3_abundant_species_depth_stats")
ab$stratum <- ifelse(ab$set == "All depths", "all", ifelse(startsWith(ab$set, ">"), "gt200", "le200"))
abv <- function(st, col) ab[[col]][ab$stratum == st][match(tr$species, ab$sp[ab$stratum == st])]
S1 <- data.frame(species = tr$species,
                 group = ifelse(tr$morphotype == "aloricate", "aloricate", "tintinnid"),
                 lorica_type = tr$lorica_type,
                 occupancy_pct = 100 * occ, occupancy_class = cls, core_no = core_no,
                 occ_le200_pct = 100 * colMeans(PA[le200, , drop = FALSE]),
                 occ_gt200_pct = 100 * colMeans(PA[!le200, , drop = FALSE]),
                 mean_RA_pct = 100 * mean_rel, raw_reads = colSums(comm_raw)[tr$species],
                 tr[c("LOD_um", "LOD_size_class", "lorica_length_um", "cell_L_um", "cell_W_um", "ESD_um",
                      "ESD_basis", "ESD_formula", "ESD_donors", "size_method", "ref_id")],
                 rho_all = abv("all", "rho"), q_all = abv("all", "BH"),
                 rho_le200 = abv("le200", "rho"), q_le200 = abv("le200", "BH"),
                 rho_gt200 = abv("gt200", "rho"), q_gt200 = abv("gt200", "BH"),
                 stringsAsFactors = FALSE, row.names = NULL)
S1 <- S1[order(S1$group, tolower(S1$species), method = "radix"), ]
S1 <- cbind(no = seq_len(nrow(S1)), S1[c("species", "group", "lorica_type", "occupancy_pct", "occupancy_class", "core_no")],
            S1[setdiff(names(S1), c("species", "group", "lorica_type", "occupancy_pct", "occupancy_class", "core_no"))])
rownames(S1) <- NULL
stopifnot(nrow(S1) == 59, sum(!is.na(S1$rho_all)) == nrow(ab) / 3)
wr(S1, "TableS1")
refs <- read.csv(file.path(DATA_DIR, "traits_references.csv"), check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
wr(refs[c("ref_id", "citation", "DOI")], "TableS1_references", sig = FALSE)

# =============================================================================
#  S2: PERMANOVA / PERMDISP / Mantel
# =============================================================================
S2_COLS <- c("block", "distance", "group", "component", "stratum", "test", "term", "n", "R2", "F", "P",
             "P_holm", "rho", "rho_partial", "P_partial")
mk3 <- function(...) {
  x <- data.frame(..., stringsAsFactors = FALSE)
  for (v in setdiff(S2_COLS, names(x))) x[[v]] <- NA
  x[S2_COLS]
}

# ---- A: zone PERMANOVA and PERMDISP, square-root Jaccard, all species (Fig. 4a) -------------
D_all <- sqrt(vegan::vegdist(pa, method = "jaccard", binary = TRUE))
set.seed(SEED); pmA <- adonis2(D_all ~ z5, permutations = NPERM)
bdA <- betadisper(D_all, z5, type = "median"); set.seed(SEED); pdA <- permutest(bdA, permutations = NPERM)
S2A <- mk3(block = "A", distance = "tax", group = "all", component = "jac", stratum = "whole",
           test = c("PERMANOVA", "PERMDISP"), term = "zone5 (alone)", n = nrow(dat),
           R2 = c(pmA$R2[1], NA), F = c(pmA$F[1], pdA$tab$F[1]), P = c(pmA$`Pr(>F)`[1], pdA$tab$`Pr(>F)`[1]))

# ---- B: pairwise PERMANOVA between zones (Fig. 4) ------------------------------------------
pw <- rd("Fig4_pairwise_PERMANOVA")
S2B <- mk3(block = "B", distance = "tax", group = "all", component = "jac", stratum = "whole",
           test = "pairwise PERMANOVA", term = paste(pw$zone1, "vs", pw$zone2), n = pw$n,
           R2 = pw$R2, F = pw$F, P = pw$P, P_holm = pw$P_holm)

# ---- C: depth PERMANOVA of the Fig. 5 distances (Fig5_stats.csv) ----------------------------
f5 <- rd("Fig5_stats")
f5 <- f5[f5$layer %in% c("tax", "esd_tree"), ]
S2C <- mk3(block = "C", distance = f5$layer, group = f5$group, component = f5$component,
           stratum = ifelse(f5$scope == "zone", "whole", f5$scope), test = "PERMANOVA",
           term = f5$term, n = f5$n_samples, R2 = f5$R2, P = f5$P)
S2C <- S2C[order(S2C$distance != "tax"), ]; rownames(S2C) <- NULL

# ---- C': > 200 m PERMANOVA and whole-water-column PERMDISP (same distances as Fig. 5) --------
# distance layers: tax = Jaccard; esd_tree = phylogenetic Jaccard on an UPGMA tree of log10 ESD of
# the species with an ESD value (as in Fig5_beta.R)
beta_layer <- function(sm, g, layer) {
  PA0 <- pa[sm, GROUPS[[g]], drop = FALSE]; PA0 <- PA0[, colSums(PA0) > 0, drop = FALSE]
  sp <- colnames(PA0)
  if (layer != "tax") sp <- sp[is.finite(esd_sp[sp])]
  PA_l <- PA0[, sp, drop = FALSE]; keep <- rowSums(PA_l) > 0
  if (!(length(sp) >= 2 && sum(keep) >= 3 && (layer == "tax" || length(unique(esd_sp[sp])) >= 2)))
    return(list(ok = FALSE, keep = keep))
  PA_l <- PA_l[keep, , drop = FALSE]
  if (layer == "tax") {
    list(ok = TRUE, keep = keep, pre = "beta.", bpl = betapart::beta.pair(PA_l, index.family = "jaccard"))
  } else {
    tree <- ape::as.phylo(hclust(dist(log10(esd_sp[sp])), method = "average"))
    list(ok = TRUE, keep = keep, pre = "phylo.beta.", bpl = betapart::phylo.beta.pair(PA_l, tree, index.family = "jaccard"))
  }
}
NA3 <- c(R2 = NA_real_, F = NA_real_, P = NA_real_)
perm_test <- function(D, x) {            # one term alone, square-root distances (as Fig5_beta.R depth_test)
  if (all(as.matrix(D)[lower.tri(as.matrix(D))] == 0) || length(unique(x)) < 2) return(NA3)
  set.seed(SEED); a <- adonis2(D ~ x, permutations = NPERM, sqrt.dist = TRUE)
  c(R2 = a$R2[1], F = a$F[1], P = a$`Pr(>F)`[1])
}
disp_test <- function(D, g) {            # PERMDISP of zone, square-root distances
  g <- droplevels(g)
  if (nlevels(g) < 2 || all(as.matrix(D)[lower.tri(as.matrix(D))] == 0)) return(NA3)
  b <- betadisper(sqrt(D), g, type = "median"); set.seed(SEED); p <- permutest(b, permutations = NPERM)
  c(R2 = NA_real_, F = p$tab$F[1], P = p$tab$`Pr(>F)`[1])
}
S2Cp <- cached("tableS3_Cprime_v1", list(pa, dep, z5, GROUPS, esd_sp, NPERM, SEED), {
  rows <- list()
  for (layer in c("tax", "esd_tree")) for (g in names(GROUPS)) {
    bl_gt <- beta_layer(!le200, g, layer); bl_all <- beta_layer(STRATA$whole, g, layer)
    for (comp in c("jac", "jtu", "jne")) {
      nm <- function(b) paste0(b$pre, comp)
      r1 <- if (bl_gt$ok) perm_test(bl_gt$bpl[[nm(bl_gt)]], ld[!le200][bl_gt$keep]) else NA3
      r2 <- if (bl_all$ok) disp_test(bl_all$bpl[[nm(bl_all)]], z5[bl_all$keep]) else NA3
      rows[[length(rows) + 1]] <- mk3(block = "C'", distance = layer, group = g, component = comp, stratum = "gt200",
        test = "PERMANOVA", term = "log10(depth+1) (alone), >200 m", n = sum(bl_gt$keep) * bl_gt$ok, R2 = r1[["R2"]], F = r1[["F"]], P = r1[["P"]])
      rows[[length(rows) + 1]] <- mk3(block = "C'", distance = layer, group = g, component = comp, stratum = "whole",
        test = "PERMDISP", term = "zone5", n = sum(bl_all$keep) * bl_all$ok, F = r2[["F"]], P = r2[["P"]])
    }
  }
  do.call(rbind, rows)
})
S2Cp$n[S2Cp$n == 0] <- NA

# ---- D: vertical distance decay (Mantel, partial Mantel controlling geographic distance) ----
haversine_km <- function(lon, lat, R = 6371) {
  rad <- pi / 180; lon <- lon * rad; lat <- lat * rad
  a <- sin(outer(lat, lat, "-") / 2)^2 + outer(cos(lat), cos(lat)) * sin(outer(lon, lon, "-") / 2)^2
  a[] <- 2 * R * asin(pmin(1, sqrt(a))); a
}
geo_km <- haversine_km(env$E, env$N)
bp_all <- betapart::beta.pair(pa, index.family = "jaccard")
S2D <- cached("tableS3_D_mantel_v1", list(pa, dep, geo_km, NPERM, SEED), {
  rows <- list()
  for (st in names(STRATA)) for (comp in c("jac", "jtu", "jne")) {
    k <- STRATA[[st]]
    subm <- function(M) as.dist(as.matrix(M)[k, k])
    Dc <- subm(sqrt(bp_all[[paste0("beta.", comp)]])); Dv <- dist(ld[k]); Dg <- as.dist(geo_km[k, k])
    set.seed(SEED); m  <- vegan::mantel(Dc, Dv, method = "spearman", permutations = NPERM)
    set.seed(SEED); mp <- vegan::mantel.partial(Dc, Dv, Dg, method = "spearman", permutations = NPERM)
    rows[[length(rows) + 1]] <- mk3(block = "D", distance = "tax", group = "all", component = comp, stratum = st,
      test = "Mantel (Spearman)", term = "sqrt(D) vs vertical distance, log10(depth+1); partial: given geographic distance (km)",
      n = sum(k), rho = m$statistic, P = m$signif, rho_partial = mp$statistic, P_partial = mp$signif)
  }
  do.call(rbind, rows)
})

S2 <- rbind(S2A, S2B, S2C, S2Cp, S2D); rownames(S2) <- NULL
wr(S2, "TableS2")

# =============================================================================
#  S3: size-structure tests (FigS4_stats.csv, FigS5_sizediv_null.csv)
# =============================================================================
s5 <- rd("FigS4_stats"); s5 <- s5[s5$set == "main" & s5$panel %in% c("b", "c"), ]
S3a <- data.frame(test = paste0("panel ", s5$panel, ": ", s5$model), group = s5$subset,
                  stratum = ifelse(is.na(s5$stratum) | s5$stratum == "photic", "le200", s5$stratum),   # GLMM: <= 200 m
                  n = ifelse(is.na(s5$n), sum(le200), s5$n),   # panel c: GLMM on the <= 200 m samples
                  n_species = s5$n_species,
                  rho = s5$rho, OR = s5$OR, OR_lo = s5$OR_lo, OR_hi = s5$OR_hi, P = s5$p, stringsAsFactors = FALSE)
sdn <- rd("FigS5_sizediv_null"); sdn <- sdn[sdn$metric %in% c("obs", "ses") & sdn$range %in% c("all", "le200"), ]
S3b <- data.frame(test = paste("Spearman rho with depth, Rao Q of ESD,", ifelse(sdn$metric == "obs", "observed", "SES (null model)")),
                  group = c(ALL = "all", aloricate = "aloricate", loricate = "tintinnid", hyaline = "hyaline")[sdn$group],
                  stratum = ifelse(sdn$range == "all", "whole", sdn$range), n = sdn$n_used, n_species = NA, rho = sdn$est,
                  OR = NA_real_, OR_lo = NA_real_, OR_hi = NA_real_, P = sdn$p, stringsAsFactors = FALSE)
S3 <- rbind(S3a, S3b); rownames(S3) <- NULL
wr(S3, "TableS3")

# =============================================================================
#  Fig. 7 additional sample-level statistics (not a supplementary table)
# =============================================================================
lodsp <- which(tr$morphotype == "loricate" & !is.na(tr$LOD_size_class) & tr$LOD_size_class != "")
stopifnot(length(lodsp) == 19)
lod_um <- as.numeric(tr$LOD_um[lodsp]); lod_cls <- tr$LOD_size_class[lodsp]
Rlod <- comm[, lodsp, drop = FALSE]; Plod <- (Rlod > 0) * 1
npres <- rowSums(Plod); stopifnot(all(npres > 0))             # no SR = 0 sample, as in Fig7_tintinnid_lod.R
SB <- data.frame(SR = npres, SC = apply(Plod, 1, function(p) length(unique(lod_cls[p > 0]))))
SB$R <- SB$SR - SB$SC
share36 <- rowSums(Rlod[, lod_cls == "36-40", drop = FALSE]) / rowSums(comm[, tr$morphotype == "loricate", drop = FALSE])
maxLOD <- apply(Plod, 1, function(p) max(lod_um[p > 0])); minLOD <- apply(Plod, 1, function(p) min(lod_um[p > 0]))

mk_f7 <- function(block, item, stratum = NA, n = NA, estimate = NA, P = NA)
  data.frame(block = block, item = item, stratum = stratum, n = n, estimate = estimate, P = P, stringsAsFactors = FALSE)
rows <- list()
add <- function(...) rows[[length(rows) + 1]] <<- mk_f7(...)

# Fig. 7 statistics as written by Fig7_tintinnid_lod.R (panel b pooled-R counts left out)
f7 <- rd("Fig7_stats"); f7 <- f7[f7$panel != "b" & !grepl("Levins", f7$item), ]   # Levins' B is not reported
st_word <- sub("^.*[: ](whole|photic|aphotic)$", "\\1", f7$item); has_st <- st_word %in% c("whole", "photic", "aphotic")
f7$stratum <- ifelse(has_st, c(whole = "whole", photic = "le200", aphotic = "gt200")[st_word], NA)
f7$item <- ifelse(has_st, sub("[: ]+(whole|photic|aphotic)$", "", f7$item), f7$item)
f7$item <- sub(":\\s*$", "", f7$item)
F7a <- mk_f7(paste("Fig7 panel", f7$panel), f7$item, f7$stratum, f7$n, f7$est, f7$p)

# 1. Spearman correlation of SR, SC, R with log10(depth+1)
for (v in c("SR", "SC", "R")) for (st in names(STRATA)) {
  k <- STRATA[[st]]; r <- sp_cor(SB[[v]][k], ld[k])
  add("SR/SC/R vs depth", paste("Spearman rho with log10(depth+1):", v), st, r[["n"]], r[["rho"]], r[["p"]])
}
# 2. SC ~ SR regression, by stratum; interaction with layer
for (st in c("le200", "gt200")) {
  k <- STRATA[[st]]; m <- lm(SC ~ SR, SB[k, ]); sm <- summary(m)
  add("SC ~ SR regression", "lm(SC ~ SR) slope", st, sum(k), coef(m)[["SR"]], sm$coefficients["SR", 4])
  add("SC ~ SR regression", "lm(SC ~ SR) R2", st, sum(k), sm$r.squared)
}
layer <- factor(ifelse(le200, "le200", "gt200"), levels = c("le200", "gt200"))
add("SC ~ SR regression", "lm(SC ~ SR * layer) interaction, anova", "le200 vs gt200", nrow(SB), NA,
    anova(lm(SC ~ SR * layer, data = SB))[3, "Pr(>F)"])
# 3. quasi-Poisson, by stratum: y ~ log(SR) + log10(depth+1); deviance explained by log(SR) alone
for (y in c("SC", "R")) for (st in c("le200", "gt200")) {
  k <- STRATA[[st]]; d <- data.frame(y = SB[[y]][k], SR = SB$SR[k], ld = ld[k])
  m <- glm(y ~ log(SR) + ld, family = quasipoisson, data = d); m0 <- glm(y ~ log(SR), family = quasipoisson, data = d)
  add("quasi-Poisson", paste0("glm(", y, " ~ log(SR) + log10(depth+1)): depth coefficient"), st, sum(k),
      coef(m)[["ld"]], summary(m)$coefficients["ld", 4])
  add("quasi-Poisson", paste0("glm(", y, " ~ log(SR)): deviance explained by log(SR) alone"), st, sum(k), 1 - deviance(m0) / m0$null.deviance)
}
# 4., 5. 36-40 um reads share among tintinnid reads; largest and smallest LOD detected
for (st in names(STRATA)) {
  k <- STRATA[[st]]
  for (it in list(list("36-40 um share", "Spearman rho with log10(depth+1): share of 36-40 um reads in tintinnid reads", share36),
                  list("LOD extremes", "Spearman rho with log10(depth+1): largest LOD detected", maxLOD),
                  list("LOD extremes", "Spearman rho with log10(depth+1): smallest LOD detected", minLOD))) {
    r <- sp_cor(it[[3]][k], ld[k]); add(it[[1]], it[[2]], st, r[["n"]], r[["rho"]], r[["p"]])
  }
}
# 6. hyaline vs agglutinated over all 19 tintinnids
lt19 <- ifelse(tr$lorica_type[lodsp] == "hyaline", "hyaline", "agglutinated")
zone5 <- factor(dat$zone5, levels = ZONE_CODES)
sh <- rowSums(Plod[, lt19 == "hyaline", drop = FALSE]); sa <- rowSums(Plod[, lt19 == "agglutinated", drop = FALSE])
for (it in list(list("SR, hyaline", sh), list("SR, agglutinated", sa), list("agglutinated share of tintinnid SR", sa / (sa + sh)))) {
  for (st in names(STRATA)) { k <- STRATA[[st]]; r <- sp_cor(it[[2]][k], ld[k])
    add("Lorica type", paste("Spearman rho with log10(depth+1):", it[[1]]), st, r[["n"]], r[["rho"]], r[["p"]]) }
  add("Lorica type", paste("Kruskal-Wallis across depth zones:", it[[1]]), "whole", length(it[[2]]), NA, kruskal.test(it[[2]], zone5)$p.value)
  add("Lorica type", paste("Wilcoxon <=200 m vs >200 m:", it[[1]]), "le200 vs gt200", length(it[[2]]), NA,
      wilcox.test(it[[2]][le200], it[[2]][!le200], exact = FALSE)$p.value)
}
LT <- rbind(data.frame(type = "hyaline", count = sh, total = sum(lt19 == "hyaline"), sample = dat$sample),
            data.frame(type = "agglutinated", count = sa, total = sum(lt19 == "agglutinated"), sample = dat$sample))
LT$type <- factor(LT$type, c("hyaline", "agglutinated")); LT$zd <- as.numeric(scale(rep(ld, 2)))
mlt <- suppressWarnings(lme4::glmer(cbind(count, total - count) ~ type * zd + (1 | sample), LT, family = binomial,
                                    control = lme4::glmerControl(optimizer = "bobyqa")))
co <- summary(mlt)$coefficients["typeagglutinated:zd", ]
add("Lorica type", "binomial GLMM cbind(detected, undetected) ~ lorica type * z(log10(depth+1)) + (1 | sample): interaction",
    "whole", nrow(LT), co[[1]], co[[4]])

F7extra <- rbind(F7a, do.call(rbind, rows)); rownames(F7extra) <- NULL
wr(F7extra, "Fig7_additional_stats")

# =============================================================================
#  S4: other tests reported in the main text (collected, not recomputed)
# =============================================================================
# one row per test; the source row must be unique
one <- function(d, k) { k <- which(k); if (length(k) != 1) stop("Table S4: source row not unique"); d[k, ] }
s4 <- list()
add4 <- function(section, test, response, group, stratum, n, estimate_type, estimate, P)
  s4[[length(s4) + 1]] <<- data.frame(section, test, response, group, stratum, n, estimate_type, estimate, P,
                                      stringsAsFactors = FALSE)
RHO <- "Spearman correlation with depth"; KW <- "Kruskal-Wallis among depth zones"
WX  <- "Wilcoxon, <=200 m vs >200 m"
SEC <- c("Species richness and relative abundance", "Size structure (ESD)", "Diversity", "Tintinnid LOD and redundancy")

# richness and relative abundance of the three groups, all depths
f2 <- rd("Fig2_stats_depth_rho")
for (m in c("Species richness", "Relative abundance")) for (g in c("Aloricate", "Hyaline", "Agglutinated")) {
  r <- one(f2, f2$metric == m & f2$group == g & f2$scope == "All depths")
  add4(SEC[1], RHO, tolower(m), tolower(g), "whole", r$n, "rho", r$rho, r$p)
}
# ESD across species and per sample
f3 <- rd("Fig3_stats")
g3 <- function(test, group) one(f3, f3$test == test & f3$group == group)
r <- g3("Kruskal species ESD ~ class", "species with ESD")
add4(SEC[2], "Kruskal-Wallis among occupancy classes", "species ESD", "all", "whole", r$n, NA, NA, r$P)
r <- g3("Spearman species ESD ~ occupancy", "species with ESD")
add4(SEC[2], "Spearman correlation with occupancy", "species ESD", "all", "whole", r$n, "rho", r$estimate, r$P)
r <- g3("Spearman species ESD ~ retention (occupancy >200 m / <=200 m)", "species with ESD")
add4(SEC[2], "Spearman correlation with depth retention ratio", "species ESD", "all", "whole", r$n, "rho", r$estimate, r$P)
for (v in c("gmean", "min", "max", "CV")) {
  r <- g3(sprintf("Spearman PA %s ESD of detected species ~ log10(depth+1)", v), "all depths")
  add4(SEC[2], RHO, paste(c(gmean = "geometric mean", min = "minimum", max = "maximum", CV = "CV of")[[v]], "ESD"),
       "all", "whole", r$n, "rho", r$estimate, r$P)
}
fs4 <- rd("FigS4_stats")
r <- one(fs4, fs4$panel == "a" & fs4$set == "main" & fs4$subset == "all" & fs4$stratum %in% "aphotic")
add4(SEC[2], RHO, "geometric mean ESD", "all", "gt200", sum(!le200), "rho", r$rho, r$p)
for (cl in c("intermediate", "satellite")) {
  r <- g3(sprintf("Spearman PA geometric-mean ESD of the %s species detected ~ log10(depth+1)", cl), "<=200 m")
  add4(SEC[2], RHO, "geometric mean ESD", cl, "le200", r$n, "rho", r$estimate, r$P)
}
r <- g3("Spearman core relative abundance ~ log10(depth+1)", "<=200 m")
add4(SEC[2], RHO, "relative abundance", "core", "le200", r$n, "rho", r$estimate, r$P)
r <- g3("Kruskal across zones, weighted geometric-mean ESD", "all")
add4(SEC[2], KW, "abundance-weighted geometric mean ESD", "all", "whole", r$n, NA, NA, r$P)
# Shannon diversity and Rao's Q
G4 <- c(ALL = "all", aloricate = "aloricate", loricate = "tintinnid", hyaline = "hyaline")
kw <- rd("Fig4_alpha_zone_KW"); ar <- rd("Fig4_alpha_depth_ranges")
for (i in list(c("aloricate", "shannon_H"), c("loricate", "shannon_H"), c("hyaline", "shannon_H"), c("aloricate", "RaoQ_ESD"))) {
  r <- one(kw, kw$group == i[1] & kw$metric == i[2])
  add4(SEC[3], KW, c(shannon_H = "Shannon diversity", RaoQ_ESD = "Rao's Q of log10 ESD")[[i[2]]], G4[[i[1]]], "whole",
       r$n_used, "chi2 (df = 4)", r$chi2, r$p)
}
for (st in c("all", "le200", "gt200")) for (g in names(G4)) {
  r <- one(ar, ar$range == st & ar$group == g & ar$metric == "shannon_H")
  add4(SEC[3], RHO, "Shannon diversity", G4[[g]], if (st == "all") "whole" else st, r$n_used, "rho", r$est, r$p)
}
# tintinnid LOD size-classes and redundancy (Fig7_additional_stats)
g7 <- function(item, stratum = NA) one(F7extra, F7extra$item == item & F7extra$stratum %in% stratum)
BOTH <- "le200 vs gt200"
r <- g7("share of species in 36-40 Wilcoxon <=200 vs >200 m")
add4(SEC[4], WX, "share of 36-40 um species in tintinnid richness", "tintinnid", BOTH, r$n, NA, NA, r$P)
r <- g7("CWM LOD rho with depth", "whole")
add4(SEC[4], RHO, "mean LOD of detected species", "tintinnid", "whole", r$n, "rho", r$estimate, r$P)
for (v in c("largest", "smallest")) {
  r <- g7(sprintf("Spearman rho with log10(depth+1): %s LOD detected", v), "le200")
  add4(SEC[4], RHO, paste(v, "LOD detected"), "tintinnid", "le200", r$n, "rho", r$estimate, r$P)
}
for (v in c("SR", "SC", "R", "pctR")) {
  r <- g7(sprintf("Wilcoxon <=200 vs >200 m, per-sample %s (est = >200 minus <=200 mean)", v))
  add4(SEC[4], WX, c(SR = "species richness (SR)", SC = "occupied LOD size-classes", R = "redundant species (R)",
                     pctR = "%R")[[v]], "tintinnid", BOTH, r$n, "difference of means (>200 m minus <=200 m)", r$estimate, r$P)
}
for (st in c("le200", "gt200")) {
  r <- g7("glm(SC ~ log(SR) + log10(depth+1)): depth coefficient", st)
  add4(SEC[4], "quasi-Poisson regression on log(SR) and log10(depth+1): depth term", "occupied LOD size-classes", "tintinnid", st,
       r$n, "coefficient", r$estimate, r$P)
}
r <- g7("Wilcoxon <=200 m vs >200 m: agglutinated share of tintinnid SR", BOTH)
add4(SEC[4], WX, "share of agglutinated species in tintinnid richness", "tintinnid", BOTH, r$n, NA, NA, r$P)
r <- one(F7extra, startsWith(F7extra$item, "binomial GLMM cbind(detected, undetected)"))
add4(SEC[4], "binomial GLMM: lorica type x depth (hyaline and agglutinated counts of 53 samples)", "species detected", "tintinnid",
     "whole", r$n, "coefficient", r$estimate, r$P)
for (g in c("agglutinated", "hyaline")) {
  r <- g7(paste("36-40 um richness rho with depth:", g), "whole")
  add4(SEC[4], RHO, "number of 36-40 um species", g, "whole", r$n, "rho", r$estimate, r$P)
}
S4 <- do.call(rbind, s4); rownames(S4) <- NULL
stopifnot(all(is.finite(S4$P)), !anyDuplicated(S4[c("test", "response", "group", "stratum")]))
wr(S4, "TableS4")
