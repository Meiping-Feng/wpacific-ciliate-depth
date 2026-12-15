# Sequence data

The raw sequencing reads of this study are no longer available from the
sequencing provider. This folder therefore archives the processed data delivered
with the sequencing report: the OTU table and the OTU representative sequences,
together with the ciliate subset used in the analysis. Sample metadata are in
`../environment.csv` (matched by sample ID).

| File | Description |
| --- | --- |
| `otu_table_all_raw.tsv` | OTU table as delivered by the sequencing provider (tab-separated): 3,254 OTUs (rows) × 58 samples, raw (non-normalised) read counts, and the provider's taxonomy string (last column). |
| `otu_rep_seqs_all.fasta` | Representative sequence of each of the 3,254 OTUs, as delivered. |
| `ciliate_otu_reads.csv` | The 2,640 ciliate OTUs retained for analysis in the 53 analysed samples, with the curated class, order, family, genus and species assignment; `in_59_species_set` marks OTUs of the 59 species analysed after rarefaction. |
| `ciliate_otu_rep_seqs.fasta` | Representative sequences of these 2,640 ciliate OTUs; header = OTU ID followed by the assigned species. All 59 analysed species are represented. |

## From the provider's table to `species_reads_raw.csv`

1. Remove metazoan OTUs (Hydrozoa, Scyphozoa): 3,254 → 3,114 OTUs.
2. Keep the 53 analysed samples. Five samples in the provider's table are not
   analysed: 2A1-75, 2A1-200, 3A3-2, 40-2-100 and 5A2-2000.
3. Keep ciliate OTUs (Spirotrichea and Oligohymenophorea) and drop OTUs with no
   reads in the 53 samples.
4. Remove OTUs assigned to species judged to be misidentified (terrestrial or
   freshwater species) or non-planktonic (an obligate endosymbiont): 2,640 OTUs.
5. Sum OTUs by assigned species: 61 species × 53 samples. Summing
   `ciliate_otu_reads.csv` by `species` reproduces `../species_reads_raw.csv`
   exactly.
