# wpacific-ciliate-depth: ciliate assemblages from the surface to abyssal waters of the tropical western Pacific

Code and data for the manuscript *"Species loss with depth is random with respect to size
in ciliate assemblages from the surface to abyssal waters of the tropical western
Pacific"* (Feng et al.): main-text Figs. 2–7, Supplementary Figs. S1–S7 and
Supplementary Tables S1–S4. Additional Fig. 7 statistics are supplied as a repository CSV.

Ciliate 18S rRNA metabarcoding data from 53 water samples (2–5,373 m, six stations,
cruise DY47, 2017) are analysed through one shared engine (`Code/functions.R`).
Every figure is computed directly from the primary data in `data/`, except the
NST panels of Fig. 6, which read the NST results stored in `data/` (see below).

## Repository layout

```
Code/
  functions.R               Shared engine: reads and aligns the data, rarefies the
                            read table, derives station and depth zones, and holds
                            the helpers and figure style shared by all figures.
  Fig2_group_erosion.R      Fig. 2: composition and richness of aloricate, hyaline
                            and agglutinated ciliates across depth zones.
  Fig3_composition.R        Fig. 3: species occupancy classes (core / intermediate /
                            satellite) and size structure across depth.
  Fig4_ordination_alpha.R   Fig. 4: PCoA, PERMANOVA and PERMDISP; taxonomic (Shannon)
                            vs size diversity (Rao's Q of log10 ESD) by depth zone and
                            against depth.
  Fig5_beta.R               Fig. 5: turnover and nestedness of beta diversity with depth
                            (taxonomic vs ESD-tree beta; within-station partition).
  Fig6_neutral_assembly.R   Fig. 6: neutral community model and NST. Panels c-d read the
                            precomputed NST tables in data/ (see Data); the tNST
                            computation in the cached block is kept as a cross-check
                            and is not used for the figure.
  Fig7_tintinnid_lod.R      Fig. 7: tintinnid lorica oral diameter (LOD) classes,
                            within-class redundancy and species retention.
  FigS1_rarefaction.R       Fig. S1: species rarefaction curves.
  FigS2_environment.R       Fig. S2: temperature and salinity profiles of the stations.
  FigS3_abundant_species_depth.R
                            Fig. S3: depth trends of the twelve most abundant species;
                            statistics in figures/tables/TableS1.csv.
  FigS4_community_esd.R     Fig. S4: community ESD spectrum against depth, within-group
                            null model and GLMM; statistics in Table S3.
  FigS5_sizediv_null.R      Fig. S5: Rao's Q of ESD against depth, observed vs null-model
                            SES; statistics in Table S3.
  FigS6_permdisp_nestedness.R
                            Fig. S6: dispersion of nestedness among depth zones
                            (PERMDISP) and its sensitivity to single hyaline tintinnids.
  FigS7_lod_redundancy_depth.R
                            Fig. S7: tintinnid richness, occupied LOD size-classes and
                            redundancy against depth; detection frequency by depth zone.
  TableS_all.R              Supplementary Tables S1–S4 and Fig. 7 additional statistics (CSV in figures/tables/); reads
                            data/ and the tables written by the figure scripts, so it
                            runs after them.
  run_all.R                 Runs all figure scripts and then TableS_all.R in turn.
data/                       Data (see below).
figures/                    Figures (Figs. 2–7: PDF + PNG; Figs. S1–S7: PNG, S3 and S4
                            also PDF) and statistics tables (figures/tables/).
```

## Requirements

- **R >= 4.4** (developed with R 4.4.3).
- Paths are resolved with the **`here`** package relative to the repository root
  (the `.here` file), so the scripts run unchanged after cloning, from any working
  directory inside the repository.
- Packages (versions used): `here` 1.0.2, `vegan` 2.7.1, `ggplot2` 4.0.3,
  `patchwork` 1.3.2, `ggpattern` 1.3.1, `ggrepel` 0.9.6, `cowplot` 1.2.0,
  `scales` 1.4.0, `lme4` 1.1.37, `betapart` 1.6.1, `minpack.lm` 1.2.4,
  `NST` 3.1.10, `multcompView` 0.1.10, `ape` 5.8.1.

```r
install.packages(c("here", "vegan", "ggplot2", "patchwork", "ggpattern", "ggrepel", "cowplot",
                   "scales", "lme4", "betapart", "minpack.lm", "NST",
                   "multcompView", "ape"))
```

## Reproduce the figures and tables

Everything at once (each script runs in its own R process; logs go to
`figures/logs/`):

```
Rscript Code/run_all.R
```

Each figure script can also be run on its own, for example:

```
Rscript Code/Fig5_beta.R
```

Supplementary Tables S1–S4 and `Fig7_additional_stats.csv` are written to `figures/tables/` by `Code/TableS_all.R`
(run last by `run_all.R`; it needs the tables written by the figure scripts).
Statistics quoted in the text are printed to the console and saved in
`figures/tables/`. The additional Fig. 7 CSV includes the all-19-species
lorica type-by-depth GLMM and other sample-level LOD tests.
Fig. 1 (sampling map and hydrography) is a cartographic figure
and is not reproduced here.

A full run from a fresh clone takes about 7 minutes on a laptop (Fig. 5 about 1 min,
Fig. 6 about 1.5 min and `TableS_all.R` about 2.5 min, for the 9,999-permutation tests, the
NCM bootstrap and NST; every other script takes less than 30 s). The results of these
slow steps are cached in `cache/` (not tracked by git) and reused while their inputs
are unchanged, after which each script runs in less than 15 s; set the environment
variable `NO_CACHE=1` to recompute everything.

## Data

| File | Description |
| --- | --- |
| `species_reads_raw.csv` | Ciliate reads per species (rows, 61) and sample (columns, 53), after removal of non-target and misidentified taxa. |
| `species_reads_rarefied.csv` | Rarefied to 12,493 reads per sample; the two species with no reads left (*Oxytricha* sp. Oc_L1, *Schmidingerella* sp. LAK-2008) are removed, leaving the 59 species analysed (reference copy, see *Rarefaction*). |
| `traits.csv` | One row per analysed species (59): taxonomy, morphotype, lorica type, lorica oral diameter (LOD), cell size (ESD), the raw size records, how ESD was obtained and its references. |
| `traits_references.csv` | The references cited in `traits.csv`, including the gap-filling rule. |
| `nst_group_x_zone.csv` | Precomputed by the authors with the NST package and supplied with the repository (Fig. 6c, d read it directly; no script here writes it). NST (`NST::tNST`, Jaccard presence-absence, PF null model, 1,000 randomisations; `nst.boot`, 1,000 bootstraps) for all species, aloricates and tintinnids by depth zone (`zone5`) and by layer (`layer2`, ≤200 m / >200 m): observed NST, bootstrap mean and SD (Fig. 6c, d). |
| `nst_compare.csv` | Precomputed together with `nst_group_x_zone.csv` (`NST::nst.boot`, parameters as above) and supplied with the repository. Pairwise bootstrap comparisons of NST between zones and between layers from the same runs; `p.count` is the bootstrap P shown in Fig. 6d. |
| `environment.csv` | One row per sample: station, CTD cast, depth, position, temperature and salinity (54 samples; one has no ciliate data and is not analysed). |
| `sequences/` | OTU table as delivered by the sequencing provider, and the ciliate OTU table behind `species_reads_raw.csv` (see `sequences/README.md`). |

**`environment.csv`** — `OTU_ID` sample ID (matches the columns of the species
tables); `Site` station label (APEI-3 and APEI-4 are two casts at one station and
are merged in the analysis); `CTD` cast; `Depth_m` sampling depth (m);
`Depth_layer` depth zone (SRF 0–10 m, EPI >10–200 m, MESO >200–1,000 m,
BAT >1,000–4,000 m, ABY >4,000 m; the code re-derives it from `Depth_m`);
`E`, `N` longitude and latitude (decimal degrees);
`Temperature` (°C); `Salinity`. No other environmental variables are distributed.

**`traits.csv`** — the complete trait table and the single source of every size
value used in the analyses; the code reads it as given and computes or fills
nothing. `species` (the 59 analysed species, matched by name with the species tables); `morphotype` aloricate /
loricate (tintinnid); `lorica_type` aloricate / hyaline / partially or totally
agglutinated; `cell_L_um`, `cell_W_um` cell length and width (µm), aloricates;
`LOD_um` lorica oral diameter (µm) and `LOD_size_class` (4-µm classes);
`lorica_length_um` lorica length (µm); `lorica_volume_divisor` 4 (cylinder) or 12
(cone: *Metacylis angulata*, *Rhabdonella hebe*), tintinnids only;
`body_volume_um3` directly compiled cell volume (µm³; *Salpingella acuminata*,
*Steenstrupiella steenstrupii* only); `ESD_um` equivalent spherical diameter (µm),
2 decimals, NA = no size record and no donor (excluded from ESD analyses);
`ESD_basis` `own species` / `genus mean` / `family mean` / `genus value (external)`
(value of a congener outside this data set; *Anteholosticha* sp., from *A. warreni*) / `NA`; `ESD_formula` how
`ESD_um` follows from the other columns (below); `ESD_donors` the species whose
values were averaged (genus/family means, separated by "; "); `size_method` how
the cited dimensions were obtained (`protargol`, `in vivo`, `silver`, `compiled`
= taken from the compilation of Zhang et al. 2012, `not stated` = method not
given in the source, `NA` = gap-filled); `ref_id` the references (see
`traits_references.csv`, separated by "; "); `n_refs` their number.
All sizes are species-level literature values, not measurements of individuals in
these samples.

| `ESD_formula` | ESD |
| --- | --- |
| `cell L/W` | aloricates: (L · W²)^(1/3) |
| `lorica volume / 3` | tintinnids: (6 V / π)^(1/3) with V = lorica volume / 3 and lorica volume = π · LOD² · LL / divisor |
| `direct body volume` | tintinnids: (6 V / π)^(1/3) with V = `body_volume_um3` |
| `mean of donors` | mean `ESD_um` of the species in `ESD_donors` |

Missing sizes were filled with one rule (ref_id `Pata2025`, described in
`traits_references.csv`): own-species literature value (most recent publication; protargol;
largest population), else the mean of the congeners with a value in this data set, else the mean of the confamilial
species, else NA. Tintinnids identified to genus only carry the genus-mean LOD
and LL (`ESD_basis` = `genus mean`, `ESD_formula` = `lorica volume / 3`).
All species with an ESD value (57 of 59) enter the size analyses, including the
Rao Q (ESD) panel of Fig. 4.

**`traits_references.csv`** — `ref_id`; `citation`; `DOI`; `zotero_key`;
`value_location` the table/page the values were taken from (for `Pata2025`, the
gap-filling rule as applied); `size_method`; `species_covered`. The same
information is given per species in `figures/tables/TableS1.csv`, which also holds the
occupancy, relative abundance and depth trends of the species listed in Table S1 of the paper.

## Rarefaction

`functions.R` rarefies the raw table once to the smallest library size (12,493
reads) with `set.seed(123); vegan::rrarefy()` and checks the draw against
`species_reads_rarefied.csv`. The draw depends on the R and vegan versions; if a
different version produces a different draw, the code warns, checks that the stored
table is a valid rarefaction of the raw table, and uses the stored table, so the
published results are always reproduced.

## Notes

- All analyses use the rarefied table; presence-absence (Jaccard) is the main
  currency for beta diversity.
- Permutation tests use 9,999 permutations with `set.seed(123)` before each test;
  results are deterministic.
- Depth trends are tested with Spearman correlations with depth; depth zones are
  compared with PERMANOVA or Kruskal–Wallis tests.
