#!/usr/bin/env Rscript
# Best BLAST hit(s) per ASV, then ASV counts -> species abundances through the model metadata.
# usage: format_blast.R <counts.csv> <blast.txt> <model_metadata> <sample_id> <prefix> [winner|distribute]
# winner (default): every ASV goes to ONE hit, so one species (see "best hit per ASV" below for the tie-breaking rules)
# distribute: every ASV goes to all of its highest-bitscore hits, and its count is split equally between their species
# writes <prefix>.blast_detailed.tsv and <prefix>.annotated_abundances.csv
suppressPackageStartupMessages(library(tidyverse))
args <- commandArgs(trailingOnly = TRUE)
counts_file <- args[1]; blast_file <- args[2]; metadata_file <- args[3]; sample <- args[4]; prefix <- args[5]
mode <- if (length(args) >= 6) args[6] else "winner"
if (!mode %in% c("winner", "distribute")) stop("the tie mode must be winner or distribute, not ", mode)

# counts and BLAST hits cover all samples: keep this sample's ASVs
counts <- read.csv(counts_file, colClasses = c(sample_id = "character", asv = "character")) %>%
  filter(sample_id == sample)

# the 12th column (mismatch) is optional: older BLAST output has 11 columns, and then mismatches + gaps (length - nident) are used
blast_names <- c("ASVId", "taxid", "accession", "title", "query_length", "align_length",
                 "nident", "pident", "bitscore", "evalue", "score", "mismatch")
blast_types <- c("character", "character", "character", "character", "integer", "integer", "integer",
                 "numeric", "numeric", "numeric", "numeric", "integer")
n_cols <- if (file.size(blast_file) == 0) length(blast_names) else max(count.fields(blast_file, sep = "\t", quote = "", comment.char = ""))
results <- if (file.size(blast_file) == 0) {
  read.csv(text = "", header = FALSE, col.names = blast_names, colClasses = blast_types)   # no hits at all
} else {
  read.csv(blast_file, sep = "\t", header = FALSE, col.names = blast_names[seq_len(n_cols)], colClasses = blast_types[seq_len(n_cols)])
}
if (!"mismatch" %in% names(results)) results$mismatch <- results$align_length - results$nident
results <- filter(results, ASVId %in% counts$asv)

# Genome_file -> accession: file extension, version and a trailing _genomic are ignored
# (GCF_000005845.2_genomic.fna.gz matches the BLAST accession GCF_000005845.2)
key <- read.delim(metadata_file, header = FALSE, stringsAsFactors = FALSE)
if (ncol(key) != 2) stop("model_metadata must have two tab-separated columns: Genome_file, clade_name")
key <- key %>%
  transmute(acc = sub("(\\.[0-9]+)?(_genomic)?$", "", sub("\\.(fna|fa|fasta|ffn)(\\.gz)?$", "", basename(V1))),
            species = sub(".*s__", "", V2),
            bacteria = startsWith(V2, "d__Bacteria")) %>%
  filter(bacteria) %>%
  distinct(acc, species)

if (mode == "winner") {
  # Best hit per ASV: exactly one hit, so exactly one species. A hit is better when, in this order,
  #  1. its identity is higher, among the hits whose alignment is at most MAX_SHORTER shorter than the longest alignment of the ASV
  #  2. its alignment is longer
  #  3. it has fewer mismatches
  #  4. it is a named species: not "sp.", "nov.", a bare "bacterium" or an accession (ERR123456, GCA_..., SRR...), and it has a model
  # Hits that still tie are ordered by species name and accession, so the result does not depend on the order of the BLAST file.
  MAX_SHORTER <- 0.10
  placeholder_name <- "(^|[ _])(sp|nov|bacterium|uncultured|unclassified|metagenome|genomosp)(\\.|[ _]|$)|[A-Z]{2,4}_?[0-9]{5,}"
  best <- results %>%
    mutate(acc = sub("\\.[0-9]+$", "", accession)) %>%   # BLAST's own species title is not used
    left_join(key, by = "acc", relationship = "many-to-many") %>%
    group_by(ASVId) %>%
    filter(align_length >= (1 - MAX_SHORTER) * suppressWarnings(max(align_length))) %>%   # (no hits at all: max() warns)
    arrange(desc(pident), desc(align_length), mismatch,
            desc(!is.na(species) & !grepl(placeholder_name, species)),
            desc(!is.na(species)), species, accession, .by_group = TRUE) %>%
    slice_head(n = 1) %>%
    ungroup()

  # one line per ASV: the chosen accession, its alignment length and identity
  best %>%
    mutate(name = paste(accession, align_length, pident, sep = ";")) %>%
    select(-acc) %>%
    write.table(paste0(prefix, ".blast_detailed.tsv"), sep = "\t", row.names = FALSE)

  # the ASV goes to the species of its best hit (none when that hit has no model)
  species_of_asv <- best %>% filter(!is.na(species)) %>% distinct(ASVId, species)
} else {
  # all hits with the highest bitscore of each ASV (ties stay)
  top <- results %>% group_by(ASVId) %>% slice_max(bitscore, n = 1, with_ties = TRUE) %>% ungroup()

  # one line per ASV: the tied accessions joined by ';', then the alignment length and identity
  top %>%
    group_by(ASVId) %>%
    arrange(accession) %>%
    mutate(name = paste(paste(unique(accession), collapse = ";"), align_length[1], pident[1], sep = ";")) %>%
    slice(1) %>%
    ungroup() %>%
    write.table(paste0(prefix, ".blast_detailed.tsv"), sep = "\t", row.names = FALSE)

  # the species of all best hits
  species_of_asv <- top %>%
    transmute(ASVId, acc = sub("\\.[0-9]+$", "", accession)) %>%   # BLAST's own species title is not used
    inner_join(key, by = "acc") %>%
    distinct(ASVId, species)
}

# each ASV count goes to the species of its hit(s), split equally when several species tie (only in distribute mode)
abundances <- counts %>%
  inner_join(species_of_asv, by = c("asv" = "ASVId")) %>%
  group_by(asv) %>% mutate(count = count / n()) %>% ungroup() %>%
  group_by(species) %>% summarize(abundance = sum(count), .groups = "drop")

message(sprintf("%.1f%% of the ASV counts could not be mapped to a species via the model metadata",
                100 * (1 - sum(abundances$abundance) / max(sum(counts$count), 1))))
abundances %>%
  mutate(abundance = abundance / sum(abundance), sample_id = sample, placeholder = "a") %>%
  select(placeholder, sample_id, species, abundance) %>%
  arrange(desc(abundance)) %>%
  write.table(paste0(prefix, ".annotated_abundances.csv"), row.names = FALSE, sep = ",", quote = FALSE)
