# =============================================================================
#  functions.R -- shared engine for the tropical western Pacific ciliate depth-gradient study.
# -----------------------------------------------------------------------------
#  Sourced by every figure script (Code/Fig2_*.R ... Code/Fig7_*.R).
#  A single source() call:
#    - loads packages and resolves paths from the repository root (.here),
#    - reads the three data tables and aligns them to one analysis set
#      (53 samples; 61 species in the raw table, 59 after rarefaction),
#    - rarefies the read matrix once (12,493 reads per sample, seed 123), drops the
#      two species with no reads left (Oxytricha sp. Oc_L1, Schmidingerella sp.
#      LAK-2008) and checks the draw against the stored table
#      data/species_reads_rarefied.csv (59 species),
#    - derives the design variables (station, five depth zones) and the
#      sample-level frame `dat`,
#    - defines the correlation and trait helpers and the shared figure style.
#
#  Data (in data/):
#    species_reads_raw.csv        species x samples, raw reads (61 x 53)
#    species_reads_rarefied.csv   rarefied to 12,493 reads (reference copy), 59 x 53
#                                 (the 2 species with no reads after rarefaction removed)
#    traits.csv                   lorica and size records, ESD, how it was obtained
#                                 and its references, one row per analysed species (59),
#                                 matched to the read tables by name
#    traits_references.csv        references cited in traits.csv (ref_id), incl.
#                                 the gap-filling rule
#    environment.csv              sample metadata and environment (54 rows; one
#                                 sample has no ciliate reads and is not analysed)
#
#  Objects left in the calling environment:
#    comm_raw   matrix 53 x 61, raw reads (samples x species)
#    comm       matrix 53 x 59, rarefied reads; used by all analyses
#    tr         trait table (59 rows), ordered to colnames(comm)
#    env        environment table, rows ordered to rownames(comm)
#    dat        sample frame: sample, site, station, depth, zone5, total_reads,
#               sp_q0, sp_q1, sp_q2, rich_rare
#    ZONE_CODES, zone_of(), sp_cor(), raoQ()
#    figure style: theme_ms, ZONE_COL, ZONE_SHAPE, GRP3_COL, GRP3_PATT, zf(),
#                  scale_depth_x(), stat_expr(), stat_expr_lab(), save_figure()
#    cached()   reuse of slow results (permutations, NST) from cache/
# =============================================================================

# ===== 0. Configuration: paths / packages =====================================
if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
DATA_DIR <- here::here("data")
FIG_DIR  <- here::here("figures")
dir.create(FIG_DIR, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(vegan)
  library(ggplot2)
  library(patchwork)
})

RARE_DEPTH <- 12493   # minimum raw read depth across the 53 samples
RARE_SEED  <- 123

# ===== 1. Read and align the data tables ======================================
read_tab <- function(f)
  read.csv(file.path(DATA_DIR, f), check.names = FALSE, stringsAsFactors = FALSE)

env <- read_tab("environment.csv")
spp <- read_tab("species_reads_raw.csv")
tr  <- read_tab("traits.csv")
env$Depth_m <- as.numeric(env$Depth_m)

# The species table defines the analysis set; the environment table keeps one
# extra sample (too few reads) so that its hydrography can still be shown.
# Rows follow the order of the environment table.
samples <- intersect(env$OTU_ID, setdiff(names(spp), "species"))
env  <- env[match(samples, env$OTU_ID), , drop = FALSE]
rownames(env) <- NULL
comm_raw <- t(as.matrix(spp[, samples, drop = FALSE]))
colnames(comm_raw) <- spp$species
storage.mode(comm_raw) <- "double"

stopifnot(
  nrow(comm_raw) == 53, ncol(comm_raw) == 61,
  identical(rownames(comm_raw), env$OTU_ID),
  !anyNA(comm_raw), all(rowSums(comm_raw) > 0)
)

# Cell size: ESD_um is used as given in traits.csv. How each value was obtained
# (ESD_basis, ESD_formula, ESD_donors) and the gap-filling rule are documented in
# traits.csv and traits_references.csv; no value is computed or filled here.
# NA = no size record and no donor, excluded from every ESD analysis.
# traits.csv covers the 59 species of the analysis set (section 2).
stopifnot(!anyDuplicated(tr$species), all(tr$species %in% colnames(comm_raw)),
          all(is.finite(tr$ESD_um) | is.na(tr$ESD_basis)))

# ===== 2. Rarefaction ==========================================================
# One random subsample per sample to the smallest library size. The draw depends
# on the input order (samples in environment-table order, species in table
# order) and on the R / vegan versions; it is checked against the stored table,
# which is the reference if the two ever differ.
set.seed(RARE_SEED)
comm <- vegan::rrarefy(comm_raw, RARE_DEPTH)
storage.mode(comm) <- "double"
# Species with no read left after rarefaction are not part of the analysis set.
comm <- comm[, colSums(comm) > 0, drop = FALSE]
stopifnot(ncol(comm) == 59)

# A valid subsample of the raw reads: same samples, species matched by name (the
# rarefied table has the species without reads removed), non-negative whole
# counts, never above the raw count, RARE_DEPTH reads in every sample.
is_rarefied <- function(m, raw, depth) {
  raw <- raw[, colnames(m), drop = FALSE]
  identical(dimnames(m), dimnames(raw)) && !anyNA(m) && all(m >= 0) &&
  all(m == round(m)) && all(m <= raw) && all(rowSums(m) == depth)
}

rare_ref <- read_tab("species_reads_rarefied.csv")
stopifnot(all(rare_ref$species %in% colnames(comm_raw)),
          all(samples %in% names(rare_ref)))
rare_ref <- t(as.matrix(rare_ref[, samples, drop = FALSE]))
colnames(rare_ref) <- read_tab("species_reads_rarefied.csv")$species
storage.mode(rare_ref) <- "double"
stopifnot("stored table must hold 59 species" = ncol(rare_ref) == 59,
          "stored table is not a rarefaction of the raw reads" =
            is_rarefied(rare_ref, comm_raw, RARE_DEPTH))
# same species, same order as the freshly drawn matrix
rare_ref <- rare_ref[, colnames(comm), drop = FALSE]

if (!identical(comm, rare_ref)) {
  warning("rrarefy() draw differs from data/species_reads_rarefied.csv ",
          "(different R/vegan version?); using the stored table.")
  comm <- rare_ref
}
stopifnot(ncol(comm) == 59, is_rarefied(comm, comm_raw, RARE_DEPTH))
rm(rare_ref)

# Trait table for the 59 analysed species, rows ordered to colnames(comm).
tr <- tr[match(colnames(comm), tr$species), , drop = FALSE]
rownames(tr) <- NULL
stopifnot(!anyNA(tr$species), identical(colnames(comm), tr$species))

# ===== 3. Design variables =====================================================
# Station: APEI-3 and APEI-4 are two CTD casts at one station (2.2 km apart,
# shallow and deep cast). They are merged so that a station term does not
# absorb part of the depth signal. All station-level blocking uses `station`.
env$Station <- ifelse(env$Site %in% c("APEI-3", "APEI-4"), "APEI", env$Site)
stopifnot(length(unique(env$Station)) == 6)

# Depth zones, derived from Depth_m:
#   SRF  surface waters            [0, 10] m
#   EPI  subsurface epipelagic     (10, 200] m
#   MESO mesopelagic               (200, 1000] m
#   BAT  bathypelagic              (1000, 4000] m
#   ABY  abyssopelagic             (4000, 6000] m
ZONE_CODES <- c("SRF", "EPI", "MESO", "BAT", "ABY")
zone_of <- function(depth_m) {
  d <- as.numeric(depth_m)
  z <- rep(NA_character_, length(d))
  z[d >= 0    & d <= 10  ] <- "SRF"
  z[d >  10   & d <= 200 ] <- "EPI"
  z[d >  200  & d <= 1000] <- "MESO"
  z[d >  1000 & d <= 4000] <- "BAT"
  z[d >  4000 & d <= 6000] <- "ABY"
  factor(z, levels = ZONE_CODES)
}
zone5 <- as.character(zone_of(env$Depth_m))
stopifnot(!anyNA(zone5), identical(zone5, env$Depth_layer))

# ===== 4. Sample-level frame ===================================================
hill <- function(m) data.frame(
  q0 = rowSums(m > 0),
  q1 = exp(vegan::diversity(m, "shannon")),
  q2 = vegan::diversity(m, "invsimpson"))

div <- hill(comm)
dat <- data.frame(
  sample      = rownames(comm),
  site        = env$Site,                 # cast label (7 levels)
  station     = env$Station,              # station (6 levels)
  depth       = env$Depth_m,
  zone5       = zone5,
  total_reads = rowSums(comm_raw),        # raw sequencing depth
  sp_q0 = div$q0, sp_q1 = div$q1, sp_q2 = div$q2,
  rich_rare   = as.numeric(vegan::rarefy(round(comm), sample = RARE_DEPTH)),
  stringsAsFactors = FALSE)
rm(div, spp, samples)

# ===== 5. Correlation helpers ==================================================
# Spearman correlation of x and y; returns rho, P and n.
sp_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}

# ===== 6. Trait-based helpers ==================================================
# Rao's quadratic entropy for each row of a relative-abundance matrix w,
# given species distances D; 0 when fewer than two species are present.
raoQ <- function(w, D) {
  Dm <- as.matrix(D)
  apply(w, 1, function(p) {
    s <- p > 0
    if (sum(s) < 2) return(0)
    pp <- p[s] / sum(p[s])
    sum(outer(pp, pp) * Dm[s, s])
  })
}

# ===== 7. Figure style =========================================================
theme_ms <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = .25, colour = "grey90"),
        strip.background = element_rect(fill = "grey92", colour = NA),
        plot.title    = element_text(face = "bold", size = 10, hjust = 0),
        plot.subtitle = element_text(size = 8, colour = "grey30"),
        legend.key.size = unit(.9, "lines"))

# Depth zones: one colour and one fillable symbol per zone.
ZONE_COL   <- c(SRF = "#F2C14E", EPI = "#7FB069", MESO = "#3D9CB5",
                BAT = "#3B5C8F", ABY = "#2B2D42")
ZONE_SHAPE <- c(SRF = 21, EPI = 22, MESO = 24, BAT = 23, ABY = 25)
ZONE_LAB_SHORT <- setNames(ZONE_CODES, ZONE_CODES)
ZONE_LEG_TITLE <- "Depth"
zf <- function(x) factor(x, levels = ZONE_CODES)

# Groups: aloricate blue; tintinnids red-brown, agglutinated striped.
GRP3_COL  <- c(Aloricate = "#2E6B8C", Hyaline = "#8C3B2E",
               Agglutinated = "#8C3B2E", Other = "#D9D9D9")
GRP3_PATT <- c(Aloricate = "none", Hyaline = "none",
               Agglutinated = "stripe", Other = "none")

# Depth axis on log10(depth + 1) so that the 0 m sample is kept.
scale_depth_x <- function(name = "Depth (m)", sparse = FALSE, expand_mult = 0.05)
  scale_x_log10(name = name,
                breaks = if (sparse) c(1, 11, 101, 1001, 5001) else c(1, 11, 51, 101, 201, 501, 1001, 5001),
                labels = if (sparse) c(0, 10, 100, 1000, 5000) else c(0, 10, 50, 100, 200, 500, 1000, 5000),
                expand = expansion(mult = expand_mult))

# On-figure statistics (plotmath): rho to two decimals, P to three.
stat_expr <- function(rho, p) {
  pl <- if (p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%.3f'", p)
  sprintf("rho == '%+.2f' * ','  ~ %s", rho, pl)
}
stat_expr_lab <- function(label, rho, p) {
  pl <- if (p < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == '%.3f'", p)
  sprintf("'%s '*rho == '%+.2f' * ','  ~ %s", label, rho, pl)
}

# ===== 8. Cache for slow computations ==========================================
# cached("name", deps, expr) returns the value of expr, stored in cache/name.RData.
# The stored value is reused only while `deps` (inputs and settings) is identical;
# set the environment variable NO_CACHE=1 to recompute everything.
CACHE_DIR <- here::here("cache")
cached <- function(name, deps, expr) {
  f <- file.path(CACHE_DIR, paste0(name, ".RData"))
  if (!nzchar(Sys.getenv("NO_CACHE")) && file.exists(f)) {
    e <- new.env()
    load(f, envir = e)
    if (identical(e$deps, deps)) { message("  cache: ", name); return(e$value) }
  }
  value <- expr
  dir.create(CACHE_DIR, showWarnings = FALSE)
  save(deps, value, file = f)
  value
}

# Main-figure width in inches (7.2 in = 18.3 cm, full page width).
FIG_W <- 7.2

# Write a figure as PNG and PDF to figures/; width in inches.
save_figure <- function(plot, filename, width = FIG_W, height = 6.4, dpi = 400, pdf = TRUE) {
  ggsave(file.path(FIG_DIR, paste0(filename, ".png")), plot,
         width = width, height = height, dpi = dpi)
  if (pdf) ggsave(file.path(FIG_DIR, paste0(filename, ".pdf")), plot,
         device = grDevices::cairo_pdf, width = width, height = height)
  message("  figure: ", filename, sprintf(" (%.1f x %.1f in)", width, height))
  invisible(plot)
}
