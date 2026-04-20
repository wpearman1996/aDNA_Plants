#!/usr/bin/env Rscript
# DADA2 Pipeline for DH8 Metabarcoding Data
# Author: William Pearman
# Date: 2026-04-10

# Load required libraries ----
library(dada2)
library(ShortRead)
library(Biostrings)
library(ggplot2)
library(dplyr)
library(phyloseq)
# Function to validate user-specified DADA2 trim lengths
# Checks if your chosen truncLen will give sufficient overlap

# Simple function to check if truncLen values give sufficient overlap
# Uses pairwiseAlignment to find overlap between F and RC(R)

library(ShortRead)
library(Biostrings)

# Set number of cores for parallel processing
# Adjust based on your system
n_cores <- 1  # Change this to match your available cores

# Set paths ----
path <- "."  # Directory containing demux files
metadata_file <- "ngsfile_DH8.csv"
output_dir <- "dada2_output"
filtered_dir <- file.path(output_dir, "filtered")

# Create output directories
dir.create(output_dir, showWarnings = FALSE)
dir.create(filtered_dir, showWarnings = FALSE)

# Read metadata ----
metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)
cat("Loaded metadata for", nrow(metadata), "samples\n")

# Get file paths ----
# List all fastq.gz files
all_files <- list.files(path, pattern = "\\.fastq\\.gz$", full.names = TRUE)

# Extract forward and reverse reads
fnFs <- sort(list.files(path, pattern = "_R1.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_R2.fastq.gz", full.names = TRUE))

cat("Found", length(fnFs), "forward read files\n")
cat("Found", length(fnRs), "reverse read files\n")

# Extract sample names from filenames
# Pattern: demux_SAMPLENAME_R1.fastq.gz
sample_names <- sapply(strsplit(basename(fnFs), "_"), function(x) x[2])

cat("\nSample names extracted:\n")
print(head(sample_names))

# Check that sample names match metadata
samples_in_metadata <- sample_names %in% metadata$sample
cat("\nSamples in metadata:", sum(samples_in_metadata), "/", length(sample_names), "\n")

if (any(!samples_in_metadata)) {
  cat("\nWARNING: The following samples are not in metadata:\n")
  print(sample_names[!samples_in_metadata])
}

# 1. INSPECT READ QUALITY ----
cat("\n===== STEP 1: Inspecting read quality =====\n")

# Plot quality profiles for a subset of samples

# Plot first 6 forward reads
plotQualityProfile(fnFs[1:6]) + ggtitle("Forward Read Quality - First 6 Samples")

# Plot first 6 reverse reads  
plotQualityProfile(fnRs[1:6]) + ggtitle("Reverse Read Quality - First 6 Samples")


cat("Quality profiles saved to:", file.path(output_dir, "quality_profiles.pdf"), "\n")

 truncLen_fwd <- 140
 truncLen_rev <- 130
 fwd <- readFastq(fnFs[1])
 fwd <- fwd[1:1]
 rev <- readFastq(fnRs[1])
 rev <- rev[1:1]
 fwd_seqs <- sread(fwd)
 rev_seqs_rc <- (sread(rev))
 
 fwd_seqs_trim <- subseq(fwd_seqs, start = 1, end = truncLen_fwd)
 rev_seqs_trim <- subseq(rev_seqs_rc, start = 1, end = truncLen_rev)
 f_seq <- as.character(fwd_seqs_trim)
 r_seq <- as.character(rev_seqs_trim)
 
 
 
 
# 3. FILTER AND TRIM ----
cat("\n===== STEP 3: Filtering and trimming reads =====\n")

# Set up filtered file paths
filtFs <- file.path(filtered_dir, paste0(sample_names, "_F_filt.fastq.gz"))
filtRs <- file.path(filtered_dir, paste0(sample_names, "_R_filt.fastq.gz"))

# Name the vectors
names(filtFs) <- sample_names
names(filtRs) <- sample_names

# Filter and trim
cat("Starting filterAndTrim...\n")
cat("Parameters:\n")
cat("  truncLen = c(", truncLen_fwd, ",", truncLen_rev, ")\n")
cat("  maxN = 0\n")
cat("  maxEE = c(2, 2)\n")
cat("  truncQ = 2\n")
cat("  Multithread =", n_cores, "\n\n")

out <- filterAndTrim(
  fwd = fnFs, filt = filtFs,
  rev = fnRs, filt.rev = filtRs,
  truncLen = c(truncLen_fwd, truncLen_rev),
  maxN = 0,
  maxEE = c(2, 2),
  truncQ = 2,
  rm.phix = TRUE,
  compress = TRUE,
  multithread = 1
)

# Save filtering stats
write.csv(out, file.path(output_dir, "filtering_stats.csv"), row.names = TRUE)

cat("\nFiltering complete. Summary:\n")
print(head(out))
cat("\nMean reads retained:", mean(out[,2]/out[,1])*100, "%\n")

# Remove samples with no reads after filtering
exists_after_filter <- file.exists(filtFs)
filtFs <- filtFs[exists_after_filter]
filtRs <- filtRs[exists_after_filter]
sample_names_filtered <- sample_names[exists_after_filter]

cat("\nSamples after filtering:", length(filtFs), "/", length(fnFs), "\n")

# 4. LEARN ERROR RATES ----
cat("\n===== STEP 4: Learning error rates =====\n")

cat("Learning forward read error rates...\n")
errF <- learnErrors(filtFs, multithread = n_cores, verbose = 1)

cat("\nLearning reverse read error rates...\n")
errR <- learnErrors(filtRs, multithread = n_cores, verbose = 1)

# Plot error rates
pdf(file.path(output_dir, "error_rates.pdf"), width = 10, height = 6)
plotErrors(errF, nominalQ = TRUE) + ggtitle("Forward Read Error Rates")
plotErrors(errR, nominalQ = TRUE) + ggtitle("Reverse Read Error Rates")
dev.off()

cat("Error rate plots saved to:", file.path(output_dir, "error_rates.pdf"), "\n")

# 5. DEREPLICATION ----
cat("\n===== STEP 5: Dereplicating sequences =====\n")

derepFs <- derepFastq(filtFs, verbose = TRUE)
derepRs <- derepFastq(filtRs, verbose = TRUE)

# Name the derep objects
names(derepFs) <- sample_names_filtered
names(derepRs) <- sample_names_filtered

# 6. SAMPLE INFERENCE ----
cat("\n===== STEP 6: Inferring ASVs with DADA2 =====\n")

cat("Running DADA2 on forward reads...\n")
dadaFs <- dada(derepFs, err = errF, multithread = n_cores, pool = FALSE)

cat("\nRunning DADA2 on reverse reads...\n")
dadaRs <- dada(derepRs, err = errR, multithread = n_cores, pool = FALSE)

cat("\nASV inference complete.\n")
cat("Example output for first sample:\n")
print(dadaFs[[1]])

# 7. MERGE PAIRED READS ----
cat("\n===== STEP 7: Merging paired-end reads =====\n")

mergers <- mergePairs(
  dadaF = dadaFs,
  derepF = derepFs,
  dadaR = dadaRs,
  derepR = derepRs,
  verbose = TRUE,
  minOverlap = 20,  # Minimum overlap (adjust if needed)
  maxMismatch = 0   # Maximum mismatches in overlap region
)

cat("\nMerging complete.\n")
cat("Example merged output for first sample:\n")
print(head(mergers[[1]]))

# 8. CONSTRUCT SEQUENCE TABLE ----
cat("\n===== STEP 8: Constructing sequence table =====\n")
write_rds(mergers,"mergers.RDS")
seqtab <- makeSequenceTable(mergers)

cat("Sequence table dimensions:\n")
cat("  Samples:", nrow(seqtab), "\n")
cat("  ASVs:", ncol(seqtab), "\n")

# Inspect distribution of sequence lengths
seq_length_dist <- table(nchar(getSequences(seqtab)))
cat("\nSequence length distribution:\n")
print(seq_length_dist)

# Plot sequence length distribution
pdf(file.path(output_dir, "sequence_length_distribution.pdf"), width = 10, height = 6)
barplot(seq_length_dist, 
        xlab = "Sequence Length (bp)", 
        ylab = "Number of ASVs",
        main = "Distribution of ASV Lengths")
dev.off()

# Filter by sequence length if needed
# Example: keep sequences between 200-260 bp
# seqtab <- seqtab[, nchar(colnames(seqtab)) %in% 200:260]

# 9. REMOVE CHIMERAS ----
cat("\n===== STEP 9: Removing chimeric sequences =====\n")

seqtab_nochim <- removeBimeraDenovo(
  seqtab,
  method = "consensus",
  multithread = n_cores,
  verbose = TRUE
)
saveRDS(seqtab_nochim, file.path(output_dir, "seqtab_nochim.rds"))

cat("\nChimera removal summary:\n")
cat("  ASVs before:", ncol(seqtab), "\n")
cat("  ASVs after:", ncol(seqtab_nochim), "\n")
cat("  Proportion retained:", round(ncol(seqtab_nochim)/ncol(seqtab)*100, 2), "%\n")
cat("  Reads retained:", sum(seqtab_nochim), "/", sum(seqtab), 
    "(", round(sum(seqtab_nochim)/sum(seqtab)*100, 2), "%)\n")

# 10. TRACK READS THROUGH PIPELINE ----
cat("\n===== STEP 10: Tracking reads through pipeline =====\n")

getN <- function(x) sum(getUniques(x))

track <- cbind(
  out[exists_after_filter, ],
  sapply(dadaFs, getN),
  sapply(dadaRs, getN),
  sapply(mergers, getN),
  rowSums(seqtab_nochim)
)

colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", 
                     "merged", "nonchim")
rownames(track) <- sample_names_filtered

cat("\nRead tracking through pipeline:\n")
print(head(track))

# Save tracking table
write.csv(track, file.path(output_dir, "read_tracking.csv"), row.names = TRUE)

# Plot read retention
pdf(file.path(output_dir, "read_retention.pdf"), width = 12, height = 6)

track_df <- as.data.frame(track)
track_df$sample <- rownames(track_df)
track_df$sample_num <- 1:nrow(track_df)

track_long <- track_df %>%
  tidyr::pivot_longer(
    cols = c(input, filtered, denoisedF, denoisedR, merged, nonchim),
    names_to = "step",
    values_to = "reads"
  ) %>%
  mutate(step = factor(step, levels = c("input", "filtered", "denoisedF", 
                                        "denoisedR", "merged", "nonchim")))

ggplot(track_long, aes(x = step, y = reads, group = sample_num)) +
  geom_line(alpha = 0.3) +
  geom_point(alpha = 0.3, size = 1) +
  scale_y_log10() +
  labs(
    title = "Read Retention Through DADA2 Pipeline",
    x = "Pipeline Step",
    y = "Number of Reads (log scale)"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()

# 11. ASSIGN TAXONOMY ----
cat("\n===== STEP 11: Assigning taxonomy =====\n")

# Example with SILVA (adjust path to your database)

# 12. SAVE OUTPUT FILES ----
cat("\n===== STEP 12: Saving output files =====\n")

# Save sequence table

# Save taxonomy (if assigned)
if (!is.null(taxa)) {
  saveRDS(taxa, file.path(output_dir, "taxonomy.rds"))
}

# Create ASV fasta file
asv_seqs <- colnames(seqtab_nochim)
asv_headers <- paste0("ASV", seq_along(asv_seqs))
asv_fasta <- c(rbind(paste0(">", asv_headers), asv_seqs))
write(asv_fasta, file.path(output_dir, "ASVs.fasta"))

cat("ASV sequences saved to:", file.path(output_dir, "ASVs.fasta"), "\n")

# Create ASV count table with short names
asv_tab <- t(seqtab_nochim)
rownames(asv_tab) <- asv_headers
write.csv(asv_tab, file.path(output_dir, "ASV_counts.csv"))

cat("ASV count table saved to:", file.path(output_dir, "ASV_counts.csv"), "\n")

# 13. CREATE PHYLOSEQ OBJECT ----
cat("\n===== STEP 13: Creating phyloseq object =====\n")

# Prepare sample data
sample_data_df <- metadata[metadata$sample %in% sample_names_filtered, ]
rownames(sample_data_df) <- sample_data_df$sample
sample_data_df <- sample_data_df[sample_names_filtered, ]  # Match order

# Create phyloseq object
ps <- phyloseq(
  otu_table(seqtab_nochim, taxa_are_rows = FALSE),
  sample_data(sample_data_df)
)

# Add taxonomy if available
if (!is.null(taxa)) {
  ps <- merge_phyloseq(ps, tax_table(taxa))
}

# Save phyloseq object
saveRDS(ps, file.path(output_dir, "phyloseq_object.rds"))

cat("Phyloseq object saved to:", file.path(output_dir, "phyloseq_object.rds"), "\n")

# Print summary
cat("\n===== PIPELINE SUMMARY =====\n")
cat("Total samples processed:", nrow(seqtab_nochim), "\n")
cat("Total ASVs identified:", ncol(seqtab_nochim), "\n")
cat("Total reads retained:", sum(seqtab_nochim), "\n")
cat("Mean reads per sample:", round(mean(rowSums(seqtab_nochim))), "\n")
cat("\nAll output files saved to:", output_dir, "\n")

cat("\n===== PIPELINE COMPLETE =====\n")
cat("Run time:", Sys.time(), "\n")