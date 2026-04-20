# ============================================================================
# CRABS ANI Analysis Pipeline
# ============================================================================

library(tidyverse)
library(ggplot2)
library(ggpubr)

# ============================================================================
# PART 1: Generate Bash Scripts for BLAST Analysis
# ============================================================================

#' Generate bash script for ANI analysis
#'
#' @param database_file Path to CRABS database file (dereplicated, filtered)
#' @param output_prefix Prefix for output files
#' @param output_dir Directory for outputs
#' @param blast_threads Number of threads for BLAST
#' @param account SLURM account (optional, for HPC)
#' @return Writes bash script to disk
generate_ani_bash_script <- function(database_file,
                                     output_prefix = "ani_analysis",
                                     output_dir = "./ANI_analysis",
                                     blast_threads = 8,
                                     account = NULL,
                                     use_slurm = FALSE) {
  
  # Create output directory if needed
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Determine database basename
  db_basename <- tools::file_path_sans_ext(basename(database_file))
  
  # Generate script content
  script_lines <- c(
    "#!/bin/bash",
    ""
  )
  
  # Add SLURM headers if requested
  if (use_slurm) {
    script_lines <- c(
      script_lines,
      paste0("#SBATCH --job-name=", output_prefix, "_ani"),
      paste0("#SBATCH --output=", output_dir, "/", output_prefix, "_ani_%j.out"),
      paste0("#SBATCH --error=", output_dir, "/", output_prefix, "_ani_%j.err"),
      "#SBATCH --time=04:00:00",
      "#SBATCH --mem=50G",
      paste0("#SBATCH --cpus-per-task=", blast_threads),
      if (!is.null(account)) paste0("#SBATCH --account=", account) else NULL,
      ""
    )
  }
  
  # Add module loads and main commands
  script_lines <- c(
    script_lines,
    "# Load required modules",
    "ml load BLAST/2.10.0-GCC-9.2.0 || module load BLAST",
    "",
    "# Set variables",
    paste0("DATABASE=", database_file),
    paste0("OUTPUT_DIR=", output_dir),
    paste0("PREFIX=", output_prefix),
    paste0("THREADS=", blast_threads),
    "",
    "echo \"Starting ANI analysis for: $DATABASE\"",
    "echo \"Output directory: $OUTPUT_DIR\"",
    "echo \"Start time: $(date)\"",
    "",
    "# Step 1: Convert CRABS database to FASTA format for BLAST",
    "echo \"Converting database to FASTA format...\"",
    "# Use only accession as sequence ID (BLAST has 50-char limit)",
    "# Taxonomy will be retrieved from database during analysis",
    "awk -F'\\t' '{printf \">%s\\n%s\\n\", $1, $11}' $DATABASE > ${OUTPUT_DIR}/${PREFIX}_ANI.fasta",
    "",
    "# Step 2: Create BLAST database from FASTA file",
    "echo \"Creating BLAST database...\"",
    "makeblastdb -in ${OUTPUT_DIR}/${PREFIX}_ANI.fasta -dbtype nucl -parse_seqids -out ${OUTPUT_DIR}/${PREFIX}",
    "",
    "# Step 3: Run all-vs-all BLAST",
    "echo \"Running all-vs-all BLAST analysis...\"",
    "blastn -task blastn \\",
    "  -query ${OUTPUT_DIR}/${PREFIX}_ANI.fasta \\",
    "  -db ${OUTPUT_DIR}/${PREFIX} \\",
    "  -evalue 1e-10 \\",
    "  -num_threads $THREADS \\",
    "  -out ${OUTPUT_DIR}/${PREFIX}_ANI_v2.blast \\",
    "  -outfmt \"6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen\" \\",
    "  -max_target_seqs 15",
    "",
    "echo \"End time: $(date)\"",
    "echo \"ANI analysis complete!\"",
    "echo \"BLAST results: ${OUTPUT_DIR}/${PREFIX}_ANI_v2.blast\"",
    ""
  )
  
  # Write script to file
  script_file <- file.path(output_dir, paste0(output_prefix, "_ani_analysis.sh"))
  writeLines(script_lines, script_file)
  
  # Make executable
  Sys.chmod(script_file, mode = "0755")
  
  cat("\n=== Bash script generated ===\n")
  cat("Script file:", script_file, "\n")
  cat("\nTo run:\n")
  if (use_slurm) {
    cat("  sbatch", script_file, "\n")
  } else {
    cat("  bash", script_file, "\n")
  }
  cat("\n")
  
  return(invisible(script_file))
}

# ============================================================================
# PART 2: Analyze BLAST Results
# ============================================================================

#' Parse BLAST output and generate ANI data with taxonomic comparisons
#'
#' @param blast_file Path to BLAST output file
#' @param database Path to original CRABS database file
#' @return Data frame with taxonomic comparisons and percent identity
generate_ani_data <- function(blast_file, database) {
  
  cat("Reading BLAST file:", blast_file, "\n")
  blast_file <- read.delim(blast_file, header = FALSE)
  
  cat("Reading database:", database, "\n")
  database <- read.delim(database, header = FALSE)
  
  # Name BLAST columns
  colnames(blast_file) <- c(
    "Query", "Subject", "PercentID", "alignment_length", "mismatches",
    "gap_openings", "query_start", "query_end", "subject_start", 
    "subject_end", "Evalue", "bitscore", "qlen"
  )
  
  # Extract accessions
  blast_file$SubjectAccession <- stringr::word(blast_file$Subject, 2, sep = "[|]")
  blast_file$QueryAccession <- stringr::word(blast_file$Query, 1, sep = "[|]")
  
  # Remove self-matches
  blast_file <- blast_file[!blast_file$QueryAccession == blast_file$SubjectAccession, ]
  blast_file <- blast_file[complete.cases(blast_file), ]
  
  # Name database columns
  colnames(database) <- c(
    "Accession", "Species_FromName", "Number", "Domain", "Phylum", 
    "Class", "Order", "Family", "Genus", "Species"
  )
  
  # Remove extra column if present
  if (ncol(database) > 10) database[, 11] <- NULL
  
  database <- as.data.frame(database)
  database <- database %>% distinct(Accession, .keep_all = TRUE)
  
  # Merge Query taxonomy
  colnames(database) <- paste0("Query", c(
    "Accession", "Species_FromName", "Number", "Domain", "Phylum",
    "Class", "Order", "Family", "Genus", "Species"
  ))
  
  merged_acc_blastdf <- dplyr::left_join(blast_file, database, by = "QueryAccession")
  
  # Merge Subject taxonomy
  colnames(database) <- paste0("Subject", c(
    "Accession", "Species_FromName", "Number", "Domain", "Phylum",
    "Class", "Order", "Family", "Genus", "Species"
  ))
  
  merged_acc_blastdf <- dplyr::left_join(merged_acc_blastdf, database, by = "SubjectAccession")
  
  # Calculate taxonomic level matches
  merged_acc_blastdf$GenusSame <- merged_acc_blastdf$QueryGenus == merged_acc_blastdf$SubjectGenus
  merged_acc_blastdf$FamilySame <- merged_acc_blastdf$QueryFamily == merged_acc_blastdf$SubjectFamily
  merged_acc_blastdf$ClassSame <- merged_acc_blastdf$QueryClass == merged_acc_blastdf$SubjectClass
  merged_acc_blastdf$OrderSame <- merged_acc_blastdf$QueryOrder == merged_acc_blastdf$SubjectOrder
  merged_acc_blastdf$SpeciesSame <- merged_acc_blastdf$QuerySpecies == merged_acc_blastdf$SubjectSpecies
  merged_acc_blastdf$PercentCoverage <- merged_acc_blastdf$alignment_length / merged_acc_blastdf$qlen
  
  cat("Processed", nrow(merged_acc_blastdf), "BLAST hits\n")
  
  return(merged_acc_blastdf)
}


#' Filter ANI data hierarchically for a specific taxonomic level
#'
#' @param ani_data Output from generate_ani_data()
#' @param target_classes Vector of target classes (e.g., c("Aves", "Mammalia"))
#' @param min_alignment Minimum alignment length (default: 60)
#' @param min_bitscore Minimum bitscore (default: 50)
#' @param min_coverage Minimum percent coverage (default: 0.8)
#' @return Filtered data frame ready for plotting
filter_ani_hierarchical <- function(ani_data,
                                    target_classes = NULL,
                                    min_alignment = 60,
                                    min_bitscore = 50,
                                    min_coverage = 0.8) {
  
  # Add row ID
  ani_data$RowID <- 1:nrow(ani_data)
  
  # Filter by class and quality metrics
  ani_filtered <- ani_data
  
  if (!is.null(target_classes)) {
    ani_filtered <- ani_filtered %>%
      filter(QueryClass %in% target_classes)
  }
  
  ani_filtered <- ani_filtered %>%
    filter(alignment_length > min_alignment, 
           bitscore > min_bitscore, 
           PercentCoverage > min_coverage)
  
  cat("After quality filtering:", nrow(ani_filtered), "records\n")
  
  # Reshape to long format
  ani_long <- ani_filtered %>%
    pivot_longer(
      cols = c(SpeciesSame, GenusSame, FamilySame, OrderSame, ClassSame),
      names_to = "TaxonomicLevel",
      values_to = "Same"
    ) %>%
    drop_na(QueryClass)
  
  # Join back the original comparison columns
  ani_long <- ani_long %>%
    left_join(
      ani_filtered %>% 
        select(RowID, SpeciesSame, GenusSame, FamilySame, OrderSame, ClassSame),
      by = "RowID"
    )
  
  # Hierarchical filtering function
  # Only keep comparisons at the appropriate level
  # E.g., for "GenusSame", only keep if NOT same species
  ani_hierarchical <- ani_long %>%
    mutate(
      Valid = case_when(
        TaxonomicLevel == "SpeciesSame" ~ TRUE,
        TaxonomicLevel == "GenusSame" & !SpeciesSame ~ TRUE,
        TaxonomicLevel == "FamilySame" & !GenusSame ~ TRUE,
        TaxonomicLevel == "OrderSame" & !FamilySame ~ TRUE,
        TaxonomicLevel == "ClassSame" & !OrderSame ~ TRUE,
        TRUE ~ FALSE
      )
    ) %>%
    filter(Valid, Same == TRUE) %>%
    select(-Valid)
  
  cat("After hierarchical filtering:", nrow(ani_hierarchical), "records\n")
  
  return(ani_hierarchical)
}


# ============================================================================
# PART 3: Generate Figures
# ============================================================================

#' Create ANI boxplot for a single primer/database
#'
#' @param ani_hierarchical Output from filter_ani_hierarchical()
#' @param title Plot title (optional)
#' @param fill_color Fill color for boxplots
#' @param y_limits Y-axis limits (default: c(80, 100))
#' @return ggplot object
plot_ani_boxplot <- function(ani_hierarchical,
                             title = NULL,
                             fill_color = "#D1E0EE",
                             y_limits = c(80, 100)) {
  
  # Reorder taxonomic levels from specific to general
  ani_hierarchical <- ani_hierarchical %>%
    mutate(TaxonomicLevel = factor(TaxonomicLevel, 
                                   levels = c("SpeciesSame", "GenusSame", 
                                              "FamilySame", "OrderSame", "ClassSame")))
  
  p <- ggplot(ani_hierarchical, aes(x = TaxonomicLevel, y = PercentID)) +
    geom_boxplot(fill = fill_color) +
    scale_x_discrete(
      labels = c(
        "SpeciesSame" = "Same Species",
        "GenusSame" = "Same Genus",
        "FamilySame" = "Same Family",
        "OrderSame" = "Same Order",
        "ClassSame" = "Same Class"
      )
    ) +
    ylim(y_limits) +
    labs(
      x = "Taxonomic Level",
      y = "Percent Identity (%)",
      title = title
    ) +
    theme_classic2() +
    theme(
      legend.position = "none",
      panel.grid.major.y = element_line(linetype = "28", colour = "grey"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  return(p)
}

#' Analyze multiple databases and create combined figure
#'
#' @param database_list Named list of database file paths
#' @param blast_dir Directory containing BLAST results
#' @param target_classes Classes to include in analysis
#' @param output_file Output file name for combined plot
#' @param ncol Number of columns in combined plot
#' @return List with individual plots and combined plot
analyze_multiple_databases <- function(database_list,
                                       blast_dir = "./ANI_analysis",
                                       target_classes = c("Actinopteri", "Aves", "Mammalia",
                                                          "Chondrichthyes", "Lepidosauria"),
                                       output_file = "ANI_combined_plots.pdf",
                                       ncol = 2) {
  
  plots <- list()
  
  for (db_name in names(database_list)) {
    cat("\n=== Processing:", db_name, "===\n")
    
    # Construct file paths
    db_file <- database_list[[db_name]]
    blast_file <- file.path(blast_dir, paste0(db_name, "_ANI_v2.blast"))
    
    # Check files exist
    if (!file.exists(db_file)) {
      warning("Database file not found: ", db_file)
      next
    }
    if (!file.exists(blast_file)) {
      warning("BLAST file not found: ", blast_file)
      next
    }
    
    # Generate ANI data
    ani_data <- generate_ani_data(blast_file, db_file)
    
    # Filter hierarchically
    ani_filtered <- filter_ani_hierarchical(ani_data, target_classes)
    
    # Create plot
    plots[[db_name]] <- plot_ani_boxplot(
      ani_filtered,
      title = db_name
    )
  }
  
  # Create combined plot
  if (length(plots) > 0) {
    combined_plot <- cowplot::plot_grid(
      plotlist = lapply(plots, function(p) p + theme(legend.position = "none")),
      ncol = ncol,
      labels = paste0("(", letters[1:length(plots)], ") ", names(plots)),
      label_size = 12,
      align = "hv",
      vjust = 1.1
    )
    
    # Save
    ggsave(
      output_file,
      combined_plot,
      width = 7 * ncol,
      height = 6 * ceiling(length(plots) / ncol)
    )
    
    cat("\n=== Saved combined plot to:", output_file, "===\n")
  }
  
  return(list(
    individual_plots = plots,
    combined_plot = if (length(plots) > 0) combined_plot else NULL
  ))
}


#' Generate summary statistics from ANI analysis
#'
#' @param ani_hierarchical Output from filter_ani_hierarchical()
#' @return Data frame with summary statistics
summarize_ani_statistics <- function(ani_hierarchical) {
  
  summary_stats <- ani_hierarchical %>%
    group_by(TaxonomicLevel) %>%
    summarise(
      n_comparisons = n(),
      mean_identity = mean(PercentID, na.rm = TRUE),
      median_identity = median(PercentID, na.rm = TRUE),
      sd_identity = sd(PercentID, na.rm = TRUE),
      min_identity = min(PercentID, na.rm = TRUE),
      max_identity = max(PercentID, na.rm = TRUE),
      q25_identity = quantile(PercentID, 0.25, na.rm = TRUE),
      q75_identity = quantile(PercentID, 0.75, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(desc(mean_identity))
  
  return(summary_stats)
}


# ============================================================================
# COMPLETE WORKFLOW WRAPPER
# ============================================================================

#' Run complete ANI analysis pipeline
#'
#' @param database_file Path to CRABS database
#' @param output_prefix Prefix for outputs
#' @param output_dir Output directory
#' @param blast_file Path to existing BLAST file (optional - if provided, skips bash script generation)
#' @param run_bash Whether to execute bash script (default: FALSE)
#' @param target_classes Classes to analyze
#' @param ... Additional arguments passed to generate_ani_bash_script
#' @return List with all results and plots
run_complete_ani_pipeline <- function(database_file,
                                      output_prefix = "ani_analysis",
                                      output_dir = "./ANI_analysis",
                                      blast_file = NULL,  # NEW PARAMETER
                                      run_bash = FALSE,
                                      target_classes = c("Actinopteri", "Aves", "Mammalia",
                                                         "Chondrichthyes", "Lepidosauria"),
                                      ...) {
  
  cat("\n=== CRABS ANI Analysis Pipeline ===\n\n")
  
  # Determine BLAST file path
  if (is.null(blast_file)) {
    # Use default naming convention
    blast_file <- file.path(output_dir, paste0(output_prefix, "_ANI_v2.blast"))
    generate_bash <- TRUE
  } else {
    # User provided explicit BLAST file path
    cat("Using provided BLAST file:", blast_file, "\n")
    generate_bash <- FALSE
  }
  
  # Step 1: Generate bash script (only if not using existing BLAST file)
  if (generate_bash) {
    cat("Step 1: Generating bash script...\n")
    bash_script <- generate_ani_bash_script(
      database_file = database_file,
      output_prefix = output_prefix,
      output_dir = output_dir,
      ...
    )
    
    # Step 2: Optionally run bash script
    if (run_bash) {
      cat("\nStep 2: Running BLAST analysis...\n")
      system(paste("bash", bash_script))
    } else {
      cat("\nStep 2: Skipping BLAST (run_bash = FALSE)\n")
      cat("To run BLAST, execute:\n  bash", bash_script, "\n")
    }
  } else {
    cat("\nStep 1-2: Skipping bash script generation (using existing BLAST file)\n")
    bash_script <- NULL
  }
  
  # Check if BLAST output exists
  if (!file.exists(blast_file)) {
    cat("\nBLAST output not found:", blast_file, "\n")
    if (generate_bash) {
      cat("Run the bash script first.\n")
    } else {
      cat("Check the blast_file path you provided.\n")
    }
    return(list(bash_script = bash_script, blast_file = blast_file))
  }
  
  # Step 3: Analyze results
  cat("\nStep 3: Analyzing BLAST results...\n")
  cat("BLAST file:", blast_file, "\n")
  cat("Database file:", database_file, "\n")
  ani_data <- generate_ani_data(blast_file, database_file)
  
  # Step 4: Filter hierarchically
  cat("\nStep 4: Applying hierarchical filtering...\n")
  ani_filtered <- filter_ani_hierarchical(ani_data, target_classes=target_classes)
  
  # Step 5: Generate statistics
  cat("\nStep 5: Generating summary statistics...\n")
  stats <- summarize_ani_statistics(ani_filtered)
  print(stats)
  
  # Step 6: Create plot
  cat("\nStep 6: Creating plots...\n")
  plot <- plot_ani_boxplot(ani_filtered, title = output_prefix)
  
  # Save plot
  plot_file <- file.path(output_dir, paste0(output_prefix, "_ANI_plot.pdf"))
  ggsave(plot_file, plot, width = 8, height = 6)
  cat("Saved plot to:", plot_file, "\n")
  
  # Save statistics
  stats_file <- file.path(output_dir, paste0(output_prefix, "_ANI_stats.csv"))
  write_csv(stats, stats_file)
  cat("Saved statistics to:", stats_file, "\n")
  
  cat("\n=== Pipeline complete! ===\n\n")
  
  return(list(
    bash_script = bash_script,
    blast_file = blast_file,
    ani_data = ani_data,
    ani_filtered = ani_filtered,
    statistics = stats,
    plot = plot
  ))
}

# ============================================================================
# PHYLOGENETIC TREE + HEATMAP VISUALIZATION FOR ANI ANALYSIS
# ============================================================================

library(ggtree)
library(ape)
library(patchwork)
library(ggnewscale)

#' Process all primer sets and calculate taxonomic level identities
#'
#' @param blast_files Named vector of BLAST file paths
#' @param database_files Named vector of database file paths (same names as blast_files)
#' @param primer_names Optional: custom names for primer sets (defaults to names from blast_files)
#' @return Combined data frame with all levels calculated
process_all_primer_sets <- function(blast_files, database_files, primer_names = NULL) {
  
  if (is.null(primer_names)) {
    primer_names <- names(blast_files)
  }
  
  if (length(blast_files) != length(database_files)) {
    stop("blast_files and database_files must have the same length")
  }
  
  cat("\n=== Processing", length(blast_files), "primer sets ===\n")
  
  all_data <- list()
  
  for (i in seq_along(blast_files)) {
    primer_name <- primer_names[i]
    cat("\nProcessing:", primer_name, "\n")
    
    # Generate ANI data
    ani_data <- generate_ani_data(blast_files[i], database_files[i])
    
    # Add primer set identifier
    ani_data$primer_set <- primer_name
    
    all_data[[primer_name]] <- ani_data
  }
  
  # Combine all datasets
  combined_ani <- bind_rows(all_data)
  
  cat("\n=== Combined", nrow(combined_ani), "total records ===\n")
  
  return(combined_ani)
}


#' Calculate identities at all taxonomic levels with barcoding gaps
#'
#' @param combined_data Output from process_all_primer_sets()
#' @param ncbi_taxonomy Optional: NCBI taxonomy data for counting species/genera
#' @return Data frame with within-level identities and gaps
calculate_all_levels <- function(combined_data, ncbi_taxonomy = NULL) {
  
  cat("\n=== Calculating taxonomic level identities ===\n")
  
  # WITHIN-SPECIES
  within_species <- combined_data %>%
    filter(SpeciesSame == TRUE) %>%
    filter(!is.na(QuerySpecies) & !is.na(QueryGenus)) %>%
    group_by(QueryGenus, QueryFamily, primer_set) %>%
    summarise(
      within_species_identity = mean(PercentID, na.rm = TRUE),
      n_species = n_distinct(QuerySpecies),
      n_comparisons_species = n(),
      .groups = 'drop'
    ) %>%
    filter(n_comparisons_species >= 1)
  
  # Count species per genus per primer set
  species_per_genus <- combined_data %>%
    filter(!is.na(QueryGenus) & !is.na(QuerySpecies)) %>%
    group_by(primer_set, QueryGenus) %>%
    summarise(n_species_in_genus = n_distinct(QuerySpecies), .groups = 'drop')
  
  # WITHIN-GENUS (between species) - only genera with ≥2 species
  genera_with_multiple_species <- species_per_genus %>%
    filter(n_species_in_genus >= 2)
  
  within_genus <- combined_data %>%
    filter(GenusSame == TRUE) %>%
    filter(SpeciesSame == FALSE) %>%
    filter(!is.na(QueryGenus)) %>%
    semi_join(genera_with_multiple_species, by = c("primer_set", "QueryGenus")) %>%
    group_by(QueryGenus, QueryFamily, primer_set) %>%
    summarise(
      within_genus_identity = mean(PercentID, na.rm = TRUE),
      n_comparisons_genus = n(),
      .groups = 'drop'
    ) %>%
    filter(n_comparisons_genus >= 1)
  
  # Count genera per family per primer set
  genera_per_family <- combined_data %>%
    filter(!is.na(QueryFamily) & !is.na(QueryGenus)) %>%
    group_by(primer_set, QueryFamily) %>%
    summarise(n_genera_in_family = n_distinct(QueryGenus), .groups = 'drop')
  
  # WITHIN-FAMILY (between genera) - only families with ≥2 genera
  families_with_multiple_genera <- genera_per_family %>%
    filter(n_genera_in_family >= 2)
  
  within_family <- combined_data %>%
    filter(FamilySame == TRUE) %>%
    filter(GenusSame == FALSE) %>%
    filter(!is.na(QueryGenus)) %>%
    semi_join(families_with_multiple_genera, by = c("primer_set", "QueryFamily")) %>%
    group_by(QueryGenus, QueryFamily, primer_set) %>%
    summarise(
      within_family_identity = mean(PercentID, na.rm = TRUE),
      n_comparisons_family = n(),
      .groups = 'drop'
    ) %>%
    filter(n_comparisons_family >= 1)
  
  # Combine all levels
  all_levels <- within_species %>%
    full_join(within_genus, by = c("QueryGenus", "QueryFamily", "primer_set")) %>%
    full_join(within_family, by = c("QueryGenus", "QueryFamily", "primer_set")) %>%
    left_join(species_per_genus, by = c("primer_set", "QueryGenus")) %>%
    left_join(genera_per_family, by = c("primer_set", "QueryFamily"))
  
  # Calculate gaps (barcoding gaps) and mark single representatives
  all_levels <- all_levels %>%
    mutate(
      # Species-genus gap: NA if only 1 species in genus, otherwise calculate
      species_genus_gap = if_else(n_species_in_genus == 1, NA_real_, 
                                  within_species_identity - within_genus_identity),
      species_genus_single_rep = n_species_in_genus == 1,
      
      # Genus-family gap: NA if only 1 genus in family, otherwise calculate  
      genus_family_gap = if_else(n_genera_in_family == 1, NA_real_,
                                 within_genus_identity - within_family_identity),
      genus_family_single_rep = n_genera_in_family == 1
    )
  
  cat("Calculated identities for", n_distinct(all_levels$QueryGenus), "genera\n")
  
  return(all_levels)
}


#' Create a taxonomic tree from taxonomy data
#'
#' @param taxonomy_data Data frame with parvorder, family, QueryGenus columns
#' @return List with tree object and taxa order
create_taxonomy_tree <- function(taxonomy_data) {
  
  # Get unique taxa ordered by taxonomy
  unique_taxa <- taxonomy_data %>%
    select(QueryFamily, QueryGenus) %>%
    distinct() %>%
    arrange(QueryFamily, QueryGenus)
  
  # Group by family
  family_groups <- split(unique_taxa, unique_taxa$QueryFamily)
  
  # Build Newick string for each family
  family_strings <- sapply(names(family_groups), function(fam) {
    fam_data <- family_groups[[fam]]
    genera <- paste0(fam_data$QueryGenus, ":1", collapse = ",")
    paste0("(", genera, ")", fam, ":1")
  })
  
  # Combine into full tree
  newick <- paste0("(", paste(family_strings, collapse = ","), ");")
  tree <- read.tree(text = newick)
  
  return(list(tree = tree, taxa_order = unique_taxa))
}


#' Create tree heatmap visualization with identity and gap columns
#'
#' @param blast_files Named vector of BLAST file paths
#' @param database_files Named vector of database file paths
#' @param level Taxonomic level: "species", "genus", or "family"
#' @param taxonomy_csv Path to taxonomy resolution table (optional)
#' @param identity_threshold Identity threshold for gradient (auto-set if NULL)
#' @param gap_threshold Gap threshold for color midpoint (default: 1)
#' @param highlight_single_rep Whether to highlight single representatives in grey
#' @param output_file Output PDF file name (optional)
#' @return ggplot object
generate_ani_tree_heatmap <- function(blast_files,
                                      database_files,
                                      level = "species",
                                      taxonomy_csv = NULL,
                                      identity_threshold = NULL,
                                      gap_threshold = 1,
                                      highlight_single_rep = FALSE,
                                      output_file = NULL) {
  
  cat("\n=== Generating Tree Heatmap ===\n")
  cat("Level:", level, "\n")
  cat("Primers:", paste(names(blast_files), collapse = ", "), "\n\n")
  
  # Auto-set identity threshold based on level if not specified
  if (is.null(identity_threshold)) {
    identity_threshold <- if(level == "species") 97 else if(level == "genus") 95 else 90
  }
  
  cat("Identity threshold:", identity_threshold, "%\n")
  cat("Gap threshold:", gap_threshold, "%\n")
  cat("Highlighting single representatives:", highlight_single_rep, "\n\n")
  
  # Process all primer sets
  combined_ani <- process_all_primer_sets(blast_files, database_files)
  
  # Calculate all levels
  all_levels <- calculate_all_levels(combined_ani)
  
  # Select relevant columns based on level
  if (level == "species") {
    plot_data <- all_levels %>%
      select(QueryGenus, QueryFamily, primer_set,
             identity = within_species_identity,
             gap = species_genus_gap,
             single_rep = species_genus_single_rep,
             n_species, n_comparisons_species, n_species_in_genus) %>%
      filter(!is.na(identity))
    
    title_text <- "Within-Species Identity vs Species-Genus Gap"
    asterisk_label <- "Identity columns: # sequences in database | Gap columns: # species in genus"
    
  } else if (level == "genus") {
    plot_data <- all_levels %>%
      select(QueryGenus, QueryFamily, primer_set,
             identity = within_genus_identity,
             gap = genus_family_gap,
             single_rep = genus_family_single_rep,
             n_comparisons_genus, n_genera_in_family) %>%
      filter(!is.na(identity))
    
    title_text <- "Within-Genus Identity vs Genus-Family Gap"
    asterisk_label <- "Identity columns: # sequences in database | Gap columns: # genera in family"
    
  } else if (level == "family") {
    plot_data <- all_levels %>%
      select(QueryGenus, QueryFamily, primer_set,
             identity = within_family_identity,
             n_comparisons_family) %>%
      filter(!is.na(identity)) %>%
      mutate(gap = NA_real_, single_rep = FALSE)
    
    title_text <- "Within-Family Identity"
    asterisk_label <- "Identity columns: # sequences in database"
  }
  
  # Get taxonomy and create tree
  taxa_order <- plot_data %>%
    select(QueryFamily, QueryGenus) %>%
    distinct() %>%
    arrange(QueryFamily, QueryGenus)
  
  tree_info <- create_taxonomy_tree(taxa_order)
  tree <- tree_info$tree
  tip_order <- tree$tip.label
  
  # Create tree plot
  p_tree <- ggtree(tree, ladderize = FALSE) + 
    geom_tiplab(size = 3, fontface = "italic", align = TRUE) +
    theme_tree2() +
    xlim(0, max(node.depth.edgelength(tree)) * 1.3) +
    theme(
      plot.margin = margin(5, 0, 5, 5),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank()
    )
  
  # Count sequences per genus per primer set from the database
  sequences_per_genus <- combined_ani %>%
    filter(!is.na(QueryGenus) & !is.na(QueryAccession)) %>%
    group_by(primer_set, QueryGenus) %>%
    summarise(n_sequences = n_distinct(QueryAccession), .groups = 'drop')
  
  # Prepare identity data with counts
  if (level == "species") {
    identity_data <- plot_data %>%
      select(QueryGenus, QueryFamily, primer_set, value = identity, single_rep, 
             n_species, n_comparisons = n_comparisons_species) %>%
      left_join(sequences_per_genus, by = c("QueryGenus", "primer_set")) %>%
      mutate(metric = "Identity", count_label = n_sequences)
  } else if (level == "genus") {
    identity_data <- plot_data %>%
      select(QueryGenus, QueryFamily, primer_set, value = identity, single_rep,
             n_comparisons = n_comparisons_genus) %>%
      left_join(sequences_per_genus, by = c("QueryGenus", "primer_set")) %>%
      mutate(metric = "Identity", count_label = n_sequences)
  } else {
    identity_data <- plot_data %>%
      select(QueryGenus, QueryFamily, primer_set, value = identity, single_rep,
             n_comparisons = n_comparisons_family) %>%
      left_join(sequences_per_genus, by = c("QueryGenus", "primer_set")) %>%
      mutate(metric = "Identity", count_label = n_sequences)
  }
  
  # Load taxonomy CSV if provided, otherwise use database counts
  if (!is.null(taxonomy_csv) && file.exists(taxonomy_csv)) {
    cat("Loading taxonomy resolution table from:", taxonomy_csv, "\n")
    taxonomy_table <- read.csv(taxonomy_csv)
    
    # Get species per genus from CSV
    csv_species_per_genus <- taxonomy_table %>%
      select(QueryGenus, primer_set, numberofspecies) %>%
      distinct() %>%
      rename(n_species_in_genus_csv = numberofspecies) %>%
      mutate(single_rep = n_species_in_genus_csv == 1)
    
    # Get genera per family from CSV
    csv_genera_per_family <- taxonomy_table %>%
      filter(!is.na(family)) %>%
      group_by(primer_set, family) %>%
      summarise(n_genera_in_family_csv = n_distinct(QueryGenus), .groups = 'drop') %>%
      mutate(single_rep_family = n_genera_in_family_csv == 1)
    
    # Choose which counts to use based on level
    if (level == "species") {
      gap_data <- plot_data %>%
        select(QueryGenus, QueryFamily, primer_set, value = gap) %>%
        mutate(metric = "Gap") %>%
        left_join(csv_species_per_genus %>% select(QueryGenus, primer_set, n_species_in_genus_csv, single_rep), 
                  by = c("QueryGenus", "primer_set")) %>%
        rename(count_label = n_species_in_genus_csv)
      
    } else if (level == "genus") {
      gap_data <- plot_data %>%
        select(QueryGenus, QueryFamily, primer_set, value = gap) %>%
        mutate(metric = "Gap") %>%
        left_join(csv_genera_per_family %>% 
                    select(family, primer_set, n_genera_in_family_csv, single_rep = single_rep_family), 
                  by = c("QueryFamily" = "family", "primer_set")) %>%
        rename(count_label = n_genera_in_family_csv)
      
    } else {
      gap_data <- plot_data %>%
        select(QueryGenus, QueryFamily, primer_set, value = gap) %>%
        mutate(metric = "Gap", single_rep = FALSE, count_label = NA_integer_)
    }
  } else {
    # Use database counts
    if (level == "species") {
      gap_data <- plot_data %>%
        select(QueryGenus, QueryFamily, primer_set, value = gap, n_species_in_genus, single_rep) %>%
        mutate(metric = "Gap", count_label = n_species_in_genus)
    } else if (level == "genus") {
      gap_data <- plot_data %>%
        select(QueryGenus, QueryFamily, primer_set, value = gap, n_genera_in_family, single_rep) %>%
        mutate(metric = "Gap", count_label = n_genera_in_family)
    } else {
      gap_data <- plot_data %>%
        select(QueryGenus, QueryFamily, primer_set, value = gap) %>%
        mutate(metric = "Gap", single_rep = FALSE, count_label = NA_integer_)
    }
  }
  
  # Get all primer set names
  primer_sets <- sort(unique(plot_data$primer_set))
  
  # Create all combinations for complete heatmap
  all_combinations_identity <- expand_grid(
    QueryGenus = tip_order,
    primer_set = primer_sets,
    metric = "Identity"
  ) %>%
    left_join(taxa_order, by = "QueryGenus") %>%
    left_join(identity_data %>% select(-n_sequences), by = c("QueryGenus", "primer_set", "metric")) %>%
    left_join(sequences_per_genus, by = c("QueryGenus", "primer_set")) %>%
    mutate(count_label = if_else(is.na(count_label), coalesce(n_sequences, 0L), count_label))
  
  all_combinations_gap <- expand_grid(
    QueryGenus = tip_order,
    primer_set = primer_sets,
    metric = "Gap"
  ) %>%
    left_join(taxa_order, by = "QueryGenus") %>%
    left_join(gap_data %>% select(QueryGenus, primer_set, value, count_label, single_rep), 
              by = c("QueryGenus", "primer_set"))
  
  # Set factor levels
  all_combinations_identity$QueryGenus <- factor(all_combinations_identity$QueryGenus, levels = tip_order)
  all_combinations_identity$primer_set <- factor(all_combinations_identity$primer_set, levels = primer_sets)
  
  all_combinations_gap$QueryGenus <- factor(all_combinations_gap$QueryGenus, levels = tip_order)
  all_combinations_gap$primer_set <- factor(all_combinations_gap$primer_set, levels = primer_sets)
  
  # Create color gradient for identity
  gradient_range <- 1.5
  data_min <- floor(min(all_combinations_identity$value, na.rm = TRUE))
  data_max <- ceiling(max(all_combinations_identity$value, na.rm = TRUE))
  
  color_positions <- c(
    data_min,
    identity_threshold,
    identity_threshold + (gradient_range / 2),
    identity_threshold + gradient_range,
    data_max
  )
  color_positions_norm <- (color_positions - data_min) / (data_max - data_min)
  
  # Create heatmap
  p_heatmap <- ggplot() +
    # Identity tiles
    geom_tile(data = all_combinations_identity,
              aes(x = interaction(primer_set, metric), y = QueryGenus, fill = value),
              color = "white", size = 0.3) +
    scale_fill_gradient(
      low = "#F0F921",      # Yellow
      high = "#0C0786",     # Purple
      name = "Identity (%)",
      na.value = "#D3D3D3"
    ) +
    new_scale_fill()
  
  # Add Gap tiles with optional single-rep highlighting
  if (highlight_single_rep) {
    gap_single_rep <- all_combinations_gap %>% filter(single_rep == TRUE)
    gap_multi_rep <- all_combinations_gap %>% filter(single_rep == FALSE | is.na(single_rep))
    
    p_heatmap <- p_heatmap +
      geom_tile(data = gap_multi_rep, 
                aes(x = interaction(primer_set, metric), y = QueryGenus, fill = value),
                color = "white", size = 0.3) +
      scale_fill_gradient2(
        low = "#3288BD",
        mid = "white",
        high = "#D53E4F",
        midpoint = gap_threshold,
        name = "Gap (%)",
        na.value = "#D3D3D3"
      ) +
      new_scale_fill() +
      geom_tile(data = gap_single_rep,
                aes(x = interaction(primer_set, metric), y = QueryGenus),
                fill = "#808080",
                color = "white", size = 0.3)
  } else {
    p_heatmap <- p_heatmap +
      geom_tile(data = all_combinations_gap, 
                aes(x = interaction(primer_set, metric), y = QueryGenus, fill = value),
                color = "white", size = 0.3) +
      scale_fill_gradient2(
        low = "#3288BD",
        mid = "white",
        high = "#D53E4F",
        midpoint = gap_threshold,
        name = "Gap (%)",
        na.value = "#D3D3D3"
      )
  }
  
  # Add text labels with conditional coloring
  p_heatmap <- p_heatmap +
    geom_text(
      data = all_combinations_identity %>%
        mutate(text_color = if_else(value >= 98, "white", "black", missing = "black")),
      aes(x = interaction(primer_set, metric), y = QueryGenus, 
          label = count_label, color = text_color),
      size = 2.5, fontface = "bold", show.legend = FALSE
    ) +
    scale_color_identity() +
    geom_text(
      data = all_combinations_gap %>% 
        filter(!is.na(count_label)) %>%
        mutate(text_color = if_else(single_rep == TRUE & highlight_single_rep, 
                                    "white", "black", missing = "black")),
      aes(x = interaction(primer_set, metric), y = QueryGenus, 
          label = count_label, color = text_color),
      size = 2.5, fontface = "bold", show.legend = FALSE
    ) +
    scale_color_identity() +
    scale_y_discrete(position = "right") +
    scale_x_discrete(labels = function(x) {
      parts <- strsplit(as.character(x), "\\.")
      sapply(parts, function(p) paste(p[1], p[2], sep = "\n"))
    }) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank(),
      legend.position = "right",
      plot.margin = margin(5, 5, 5, 0),
      plot.caption = element_text(hjust = 0, size = 9)
    ) +
    labs(
      title = title_text,
      caption = paste0(
        asterisk_label,
        if(highlight_single_rep) {
          "\nLight grey cells: Insufficient data (no gap calculated) | Dark grey cells: Single representative"
        } else {
          "\nLight grey cells: Insufficient data (no gap calculated)"
        }
      ),
      x = NULL
    )
  
  # Combine tree and heatmap
  combined_plot <- p_tree + p_heatmap + 
    plot_layout(widths = c(2, 4))
  
  # Save if output file specified
  if (!is.null(output_file)) {
    ggsave(output_file, combined_plot, width = 16, height = 8)
    cat("\nSaved plot to:", output_file, "\n")
  }
  
  return(combined_plot)
}


#' Generate all tree heatmap variants (species/genus/family, with/without highlighting)
#'
#' @param blast_files Named vector of BLAST file paths
#' @param database_files Named vector of database file paths
#' @param taxonomy_csv Path to taxonomy resolution table (optional)
#' @param output_dir Output directory for PDFs
#' @param prefix Prefix for output files
#' @return List of all plots
generate_all_tree_heatmaps <- function(blast_files,
                                       database_files,
                                       taxonomy_csv = NULL,
                                       output_dir = "./plots",
                                       prefix = "tree_heatmap") {
  
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  cat("\n=== Generating All Tree Heatmap Variants ===\n\n")
  
  plots <- list()
  
  # Species level - no highlighting
  cat("Generating species-level (no highlighting)...\n")
  plots$species_A <- generate_ani_tree_heatmap(
    blast_files = blast_files,
    database_files = database_files,
    level = "species",
    taxonomy_csv = taxonomy_csv,
    identity_threshold = 97,
    gap_threshold = 1,
    highlight_single_rep = FALSE,
    output_file = file.path(output_dir, paste0(prefix, "_SPECIES_A_no_highlight.pdf"))
  )
  
  # Species level - with highlighting
  cat("Generating species-level (with highlighting)...\n")
  plots$species_B <- generate_ani_tree_heatmap(
    blast_files = blast_files,
    database_files = database_files,
    level = "species",
    taxonomy_csv = taxonomy_csv,
    identity_threshold = 97,
    gap_threshold = 1,
    highlight_single_rep = TRUE,
    output_file = file.path(output_dir, paste0(prefix, "_SPECIES_B_with_highlight.pdf"))
  )
  
  # Genus level - no highlighting
  cat("Generating genus-level (no highlighting)...\n")
  plots$genus_A <- generate_ani_tree_heatmap(
    blast_files = blast_files,
    database_files = database_files,
    level = "genus",
    taxonomy_csv = taxonomy_csv,
    identity_threshold = 95,
    gap_threshold = 1,
    highlight_single_rep = FALSE,
    output_file = file.path(output_dir, paste0(prefix, "_GENUS_A_no_highlight.pdf"))
  )
  
  # Genus level - with highlighting
  cat("Generating genus-level (with highlighting)...\n")
  plots$genus_B <- generate_ani_tree_heatmap(
    blast_files = blast_files,
    database_files = database_files,
    level = "genus",
    taxonomy_csv = taxonomy_csv,
    identity_threshold = 95,
    gap_threshold = 1,
    highlight_single_rep = TRUE,
    output_file = file.path(output_dir, paste0(prefix, "_GENUS_B_with_highlight.pdf"))
  )
  
  # Family level
  cat("Generating family-level...\n")
  plots$family <- generate_ani_tree_heatmap(
    blast_files = blast_files,
    database_files = database_files,
    level = "family",
    taxonomy_csv = taxonomy_csv,
    identity_threshold = 90,
    gap_threshold = 1,
    highlight_single_rep = FALSE,
    output_file = file.path(output_dir, paste0(prefix, "_FAMILY.pdf"))
  )
  
  cat("\n=== All plots generated! ===\n")
  
  return(plots)
}


# ============================================================================
# EXAMPLE USAGE
# ============================================================================

# Example 1: Single tree heatmap for cetacean data
if (FALSE) {
  blast_files <- c(
    "CetSet0" = "./set0_cetacea_classification.blast",
    "CetSet1" = "./set1_cetacea_classification.blast",
    "CetSet2" = "./set2_cetacea_classification.blast",
    "CetSet3" = "./set3_cetacea_classification.blast"
  )
  
  database_files <- c(
    "CetSet0" = "./Set0_DB_derep_filt.txt",
    "CetSet1" = "./Set1_DB_derep_filt.txt",
    "CetSet2" = "./Set2_DB_derep_filt.txt",
    "CetSet3" = "./Set3_DB_derep_filt.txt"
  )
  
  # Generate species-level tree heatmap
  plot <- generate_ani_tree_heatmap(
    blast_files = blast_files,
    database_files = database_files,
    level = "species",
    taxonomy_csv = "./insilico_taxonomy_resolution_table.csv",
    identity_threshold = 97,
    gap_threshold = 1,
    highlight_single_rep = TRUE,
    output_file = "cetacean_species_tree_heatmap.pdf"
  )
  
  print(plot)
}

# Example 2: Generate all variants
if (FALSE) {
  all_plots <- generate_all_tree_heatmaps(
    blast_files = blast_files,
    database_files = database_files,
    taxonomy_csv = "./insilico_taxonomy_resolution_table.csv",
    output_dir = "./tree_heatmaps",
    prefix = "cetacean"
  )
  
  # View individual plots
  print(all_plots$species_B)
  print(all_plots$genus_B)
}

# Example 3: Integrate with ANI pipeline
if (FALSE) {
  # First run the ANI analysis for each primer set
  primers <- c("CetSet0", "CetSet1", "CetSet2", "CetSet3")
  
  blast_files <- setNames(
    paste0("./", tolower(primers), "_cetacea_classification.blast"),
    primers
  )
  
  database_files <- setNames(
    paste0("./", primers, "_DB_derep_filt.txt"),
    primers
  )
  
  # Generate comprehensive tree heatmaps
  all_plots <- generate_all_tree_heatmaps(
    blast_files = blast_files,
    database_files = database_files,
    taxonomy_csv = "./insilico_taxonomy_resolution_table.csv",
    output_dir = "./publication_figures",
    prefix = "cetacean_ani"
  )
}

# ============================================================================
# UPDATED: Robust processing and simple species list handling
# ============================================================================

#' Process all primer sets and calculate taxonomic level identities
#'
#' @param blast_files Named vector of BLAST file paths (or unnamed - will auto-name)
#' @param database_files Named vector of database file paths (same names as blast_files)
#' @param primer_names Optional: custom names for primer sets (defaults to names from blast_files)
#' @return Combined data frame with all levels calculated
process_all_primer_sets <- function(blast_files, database_files, primer_names = NULL) {
  
  # Ensure we have primer names
  if (is.null(primer_names)) {
    primer_names <- names(blast_files)
  }
  
  # If still NULL or empty, generate default names
  if (is.null(primer_names) || length(primer_names) == 0 || any(is.na(primer_names)) || any(primer_names == "")) {
    primer_names <- paste0("Primer", seq_along(blast_files))
    cat("No primer names provided, using:", paste(primer_names, collapse = ", "), "\n")
  }
  
  if (length(blast_files) != length(database_files)) {
    stop("blast_files and database_files must have the same length")
  }
  
  cat("\n=== Processing", length(blast_files), "primer sets ===\n")
  
  all_data <- list()
  
  for (i in seq_along(blast_files)) {
    primer_name <- primer_names[i]
    cat("\nProcessing:", primer_name, "\n")
    
    # Generate ANI data
    ani_data <- generate_ani_data(blast_files[i], database_files[i])
    
    # Add primer set identifier
    ani_data$primer_set <- primer_name
    
    all_data[[primer_name]] <- ani_data
  }
  
  # Combine all datasets
  combined_ani <- bind_rows(all_data)
  
  cat("\n=== Combined", nrow(combined_ani), "total records ===\n")
  
  return(combined_ani)
}


#' Parse simple species list and extract taxonomy from database
#'
#' @param species_list_file Path to text file with one species per line (e.g., "Balaenoptera musculus")
#' @param species_vector Alternatively, a character vector of species names
#' @param database_file Database file to use for taxonomy lookup
#' @return Data frame with Species, Genus, and Family columns
parse_species_list <- function(species_list_file = NULL,
                               species_vector = NULL,
                               database_file) {
  
  # Load species list
  if (!is.null(species_list_file)) {
    cat("Loading species list from:", species_list_file, "\n")
    species_vector <- readLines(species_list_file)
  }
  
  if (is.null(species_vector)) {
    stop("Must provide either species_list_file or species_vector")
  }
  
  # Clean up species names
  species_vector <- trimws(species_vector)
  species_vector <- species_vector[species_vector != ""]  # Remove empty lines
  
  cat("Found", length(species_vector), "species in list\n")
  
  # Extract genus (first word)
  genera <- sapply(strsplit(species_vector, " "), `[`, 1)
  
  # Load database to get family info
  cat("Loading database:", database_file, "\n")
  db <- read.delim(database_file, header = FALSE)
  colnames(db) <- c("Accession", "Species_FromName", "Number", "Domain", "Phylum", 
                    "Class", "Order", "Family", "Genus", "Species")
  if (ncol(db) > 10) db[, 11] <- NULL
  
  # Clean database taxonomy
  db <- db %>%
    mutate(
      Genus = trimws(gsub('[[:punct:] ]+', ' ', as.character(Genus))),
      Species = trimws(gsub('[[:punct:] ]+', ' ', as.character(Species))),
      Family = trimws(gsub('[[:punct:] ]+', ' ', as.character(Family)))
    ) %>%
    select(Genus, Species, Family) %>%
    distinct()
  
  # Create target taxa data frame
  target_taxa <- data.frame(
    Species = species_vector,
    Genus = genera,
    stringsAsFactors = FALSE
  )
  
  # Look up families from database
  target_taxa <- target_taxa %>%
    left_join(
      db %>% select(Genus, Family) %>% distinct(),
      by = "Genus"
    )
  
  # Report matches
  n_matched_genus <- sum(!is.na(target_taxa$Family))
  n_unmatched_genus <- sum(is.na(target_taxa$Family))
  
  cat("\nTaxonomy lookup results:\n")
  cat("  Matched genera:", n_matched_genus, "\n")
  cat("  Unmatched genera:", n_unmatched_genus, "\n")
  
  if (n_unmatched_genus > 0) {
    cat("\nUnmatched genera:\n")
    print(unique(target_taxa$Genus[is.na(target_taxa$Family)]))
  }
  
  cat("\nFound families:\n")
  print(sort(unique(target_taxa$Family[!is.na(target_taxa$Family)])))
  
  return(target_taxa)
}


#' Calculate overlap between target taxa and databases
#'
#' @param database_files Named vector of database file paths
#' @param species_list_file Path to text file with one species per line
#' @param species_vector Alternatively, character vector of species names
#' @param target_taxa_file Path to CSV with target taxa (legacy)
#' @param target_taxa Data frame with Genus/Species columns (legacy)
#' @return Data frame with overlap statistics per database
calculate_database_overlap <- function(database_files, 
                                       species_list_file = NULL,
                                       species_vector = NULL,
                                       target_taxa_file = NULL,
                                       target_taxa = NULL) {
  
  # Handle simple species list
  if (!is.null(species_list_file) || !is.null(species_vector)) {
    cat("Processing simple species list...\n")
    target_taxa <- parse_species_list(
      species_list_file = species_list_file,
      species_vector = species_vector,
      database_file = database_files[1]
    )
  }
  
  # Load target taxa from CSV (legacy)
  if (!is.null(target_taxa_file)) {
    cat("Loading target taxa from CSV:", target_taxa_file, "\n")
    target_taxa <- read.csv(target_taxa_file)
  }
  
  if (is.null(target_taxa)) {
    stop("Must provide species_list_file, species_vector, target_taxa_file, or target_taxa")
  }
  
  # Ensure we have Genus column
  if (!"Genus" %in% colnames(target_taxa)) {
    if ("Species" %in% colnames(target_taxa)) {
      target_taxa$Genus <- sapply(strsplit(as.character(target_taxa$Species), " "), `[`, 1)
    } else {
      stop("target_taxa must have either 'Genus' or 'Species' column")
    }
  }
  
  # Process target taxa
  target_taxa_clean <- target_taxa %>%
    mutate(
      Genus = trimws(as.character(Genus)),
      Species = if("Species" %in% colnames(.)) trimws(as.character(Species)) else NA_character_
    ) %>%
    distinct()
  
  cat("\nTarget taxa summary:\n")
  cat("  Unique genera:", n_distinct(target_taxa_clean$Genus), "\n")
  if ("Species" %in% colnames(target_taxa_clean)) {
    cat("  Unique species:", n_distinct(target_taxa_clean$Species[!is.na(target_taxa_clean$Species)]), "\n")
  }
  if ("Family" %in% colnames(target_taxa_clean)) {
    cat("  Unique families:", n_distinct(target_taxa_clean$Family[!is.na(target_taxa_clean$Family)]), "\n")
  }
  
  # Analyze each database
  all_results <- data.frame()
  
  for (db_name in 1:length(database_files)) {
    cat("\n=== Analyzing:", db_name, "===\n")
    
    db_file <- database_files[[db_name]]
    
    # Read database
    db <- read.delim(db_file, header = FALSE)
    colnames(db) <- c("Accession", "Species_FromName", "Number", "Domain", "Phylum", 
                      "Class", "Order", "Family", "Genus", "Species")
    if (ncol(db) > 10) db[, 11] <- NULL
    
    # Clean taxonomy
    db <- db %>%
      mutate(
        Genus = trimws(gsub('[[:punct:] ]+', ' ', as.character(Genus))),
        Species = trimws(gsub('[[:punct:] ]+', ' ', as.character(Species))),
        Family = trimws(gsub('[[:punct:] ]+', ' ', as.character(Family)))
      )
    
    # Calculate genus overlap
    genus_overlap <- length(intersect(target_taxa_clean$Genus, db$Genus)) / 
      length(unique(target_taxa_clean$Genus))
    genus_matches <- length(intersect(target_taxa_clean$Genus, db$Genus))
    
    # Calculate species overlap if species data available
    if ("Species" %in% colnames(target_taxa_clean)) {
      target_species <- target_taxa_clean$Species[!is.na(target_taxa_clean$Species)]
      species_overlap <- length(intersect(target_species, db$Species)) / 
        length(unique(target_species))
      species_matches <- length(intersect(target_species, db$Species))
    } else {
      species_overlap <- NA
      species_matches <- NA
    }
    
    # Calculate family overlap if family data available
    if ("Family" %in% colnames(target_taxa_clean)) {
      target_families <- target_taxa_clean$Family[!is.na(target_taxa_clean$Family)]
      family_overlap <- length(intersect(target_families, db$Family)) / 
        length(unique(target_families))
      family_matches <- length(intersect(target_families, db$Family))
    } else {
      family_overlap <- NA
      family_matches <- NA
    }
    
    # Store results
    all_results <- rbind(all_results, data.frame(
      Database = db_name,
      Genus_Overlap = genus_overlap,
      Species_Overlap = species_overlap,
      Family_Overlap = family_overlap,
      Total_Records = nrow(db),
      Genus_Matches = genus_matches,
      Species_Matches = species_matches,
      Family_Matches = family_matches,
      stringsAsFactors = FALSE
    ))
    
    cat("  Genus overlap:", round(genus_overlap * 100, 1), "%\n")
    if (!is.na(species_overlap)) {
      cat("  Species overlap:", round(species_overlap * 100, 1), "%\n")
    }
    if (!is.na(family_overlap)) {
      cat("  Family overlap:", round(family_overlap * 100, 1), "%\n")
    }
  }
  
  return(all_results)
}


#' Get families from target taxa list
#'
#' @param species_list_file Path to text file with one species per line
#' @param species_vector Alternatively, character vector of species names
#' @param target_taxa_file Path to CSV with target taxa (legacy)
#' @param target_taxa Data frame with Genus column (legacy)
#' @param database_file Database to use for taxonomy lookup
#' @return Vector of unique families
get_target_families <- function(species_list_file = NULL,
                                species_vector = NULL,
                                target_taxa_file = NULL,
                                target_taxa = NULL,
                                database_file) {
  
  # Handle simple species list
  if (!is.null(species_list_file) || !is.null(species_vector)) {
    target_taxa <- parse_species_list(
      species_list_file = species_list_file,
      species_vector = species_vector,
      database_file = database_file
    )
  }
  
  # Load target taxa from CSV (legacy)
  if (!is.null(target_taxa_file)) {
    target_taxa <- read.csv(target_taxa_file)
  }
  
  if (is.null(target_taxa)) {
    stop("Must provide species_list_file, species_vector, target_taxa_file, or target_taxa")
  }
  
  # If we already have Family column, use it
  if ("Family" %in% colnames(target_taxa)) {
    families <- unique(target_taxa$Family[!is.na(target_taxa$Family)])
  } else {
    # Load database and look up families
    db <- read.delim(database_file, header = FALSE)
    colnames(db) <- c("Accession", "Species_FromName", "Number", "Domain", "Phylum", 
                      "Class", "Order", "Family", "Genus", "Species")
    if (ncol(db) > 10) db[, 11] <- NULL
    
    # Get genera from target taxa
    if (!"Genus" %in% colnames(target_taxa)) {
      if ("Species" %in% colnames(target_taxa)) {
        target_taxa$Genus <- sapply(strsplit(as.character(target_taxa$Species), " "), `[`, 1)
      } else {
        stop("Cannot extract genus from target_taxa")
      }
    }
    
    target_genera <- unique(trimws(as.character(target_taxa$Genus)))
    
    # Find families for these genera
    families <- db %>%
      filter(Genus %in% target_genera) %>%
      pull(Family) %>%
      unique()
  }
  
  families <- sort(families)
  
  cat("Found", length(families), "families:\n")
  cat(paste(families, collapse = ", "), "\n")
  
  return(families)
}




#' Updated tree heatmap with simple species list support
#'
#' @param blast_files Named vector of BLAST file paths (or unnamed - will auto-name)
#' @param database_files Named vector of database file paths
#' @param level Taxonomic level: "species", "genus", or "family"
#' @param target_families Vector of family names to include (filters tree to these families)
#' @param species_list_file Path to text file with one species per line (simple format)
#' @param species_vector Alternatively, character vector of species names
#' @param target_taxa_file Path to CSV file with target taxa (legacy - for backward compatibility)
#' @param identity_threshold Identity threshold for gradient (auto-set if NULL)
#' @param gap_threshold Gap threshold for color midpoint (default: 1)
#' @param highlight_single_rep Whether to highlight single representatives in grey
#' @param output_file Output PDF file name (optional)
#' @return ggplot object
generate_ani_tree_heatmap <- function(blast_files,
                                      database_files,
                                      level = "species",
                                      target_families = NULL,
                                      species_list_file = NULL,
                                      species_vector = NULL,
                                      target_taxa_file = NULL,
                                      identity_threshold = NULL,
                                      gap_threshold = 1,
                                      highlight_single_rep = FALSE,
                                      output_file = NULL) {
  
  cat("\n=== Generating Tree Heatmap ===\n")
  cat("Level:", level, "\n")
  
  # Handle unnamed blast_files
  if (is.null(names(blast_files)) || any(names(blast_files) == "")) {
    primer_names <- paste0("Primer", seq_along(blast_files))
    names(blast_files) <- primer_names
    names(database_files) <- primer_names
    cat("Auto-named primers:", paste(primer_names, collapse = ", "), "\n")
  } else {
    cat("Primers:", paste(names(blast_files), collapse = ", "), "\n")
  }
  
  # Auto-detect families from simple species list
  if ((is.null(target_families)) && (!is.null(species_list_file) || !is.null(species_vector))) {
    cat("\nAuto-detecting families from species list...\n")
    target_families <- get_target_families(
      species_list_file = species_list_file,
      species_vector = species_vector,
      database_file = database_files[1]
    )
  }
  
  # Auto-detect families from CSV (legacy)
  if (is.null(target_families) && !is.null(target_taxa_file)) {
    cat("\nAuto-detecting families from target taxa file...\n")
    target_families <- get_target_families(
      target_taxa_file = target_taxa_file,
      database_file = database_files[1]
    )
  }
  
  # Auto-set identity threshold based on level if not specified
  if (is.null(identity_threshold)) {
    identity_threshold <- if(level == "species") 97 else if(level == "genus") 95 else 90
  }
  
  cat("\nIdentity threshold:", identity_threshold, "%\n")
  cat("Gap threshold:", gap_threshold, "%\n")
  cat("Highlighting single representatives:", highlight_single_rep, "\n")
  if (!is.null(target_families)) {
    cat("Filtering to", length(target_families), "target families\n")
  }
  cat("\n")
  
  # Process all primer sets
  combined_ani <- process_all_primer_sets(blast_files, database_files)
  
  # Filter to target families if specified
  if (!is.null(target_families)) {
    cat("Filtering data to target families...\n")
    combined_ani <- combined_ani %>%
      filter(QueryFamily %in% target_families)
    cat("Retained", nrow(combined_ani), "records in target families\n")
  }
  
  # Calculate all levels
  all_levels <- calculate_all_levels(combined_ani)
  
  # Extract taxonomy counts from database (for gap column labels)
  db_species_per_genus <- combined_ani %>%
    filter(!is.na(QueryGenus) & !is.na(QuerySpecies)) %>%
    group_by(primer_set, QueryGenus) %>%
    summarise(
      n_species_in_genus_db = n_distinct(QuerySpecies),
      .groups = 'drop'
    ) %>%
    mutate(single_rep = n_species_in_genus_db == 1)
  
  db_genera_per_family <- combined_ani %>%
    filter(!is.na(QueryFamily) & !is.na(QueryGenus)) %>%
    group_by(primer_set, QueryFamily) %>%
    summarise(
      n_genera_in_family_db = n_distinct(QueryGenus),
      .groups = 'drop'
    ) %>%
    mutate(single_rep_family = n_genera_in_family_db == 1)
  
  # Select relevant columns based on level
  if (level == "species") {
    plot_data <- all_levels %>%
      select(QueryGenus, QueryFamily, primer_set,
             identity = within_species_identity,
             gap = species_genus_gap,
             single_rep = species_genus_single_rep,
             n_species, n_comparisons_species, n_species_in_genus) %>%
      filter(!is.na(identity))
    
    title_text <- "Within-Species Identity vs Species-Genus Gap"
    asterisk_label <- "Identity columns: # sequences in database | Gap columns: # species in genus"
    
  } else if (level == "genus") {
    plot_data <- all_levels %>%
      select(QueryGenus, QueryFamily, primer_set,
             identity = within_genus_identity,
             gap = genus_family_gap,
             single_rep = genus_family_single_rep,
             n_comparisons_genus, n_genera_in_family) %>%
      filter(!is.na(identity))
    
    title_text <- "Within-Genus Identity vs Genus-Family Gap"
    asterisk_label <- "Identity columns: # sequences in database | Gap columns: # genera in family"
    
  } else if (level == "family") {
    plot_data <- all_levels %>%
      select(QueryGenus, QueryFamily, primer_set,
             identity = within_family_identity,
             n_comparisons_family) %>%
      filter(!is.na(identity)) %>%
      mutate(gap = NA_real_, single_rep = FALSE)
    
    title_text <- "Within-Family Identity"
    asterisk_label <- "Identity columns: # sequences in database"
  }
  
  # Add subtitle if filtering
  if (!is.null(target_families)) {
    title_text <- paste0(title_text, "\n(Filtered to target families)")
  }
  
  # Get taxonomy and create tree
  taxa_order <- plot_data %>%
    select(QueryFamily, QueryGenus) %>%
    distinct() %>%
    arrange(QueryFamily, QueryGenus)
  
  tree_info <- create_taxonomy_tree(taxa_order)
  tree <- tree_info$tree
  tip_order <- tree$tip.label
  
  # Create tree plot
  p_tree <- ggtree(tree, ladderize = FALSE) + 
    geom_tiplab(size = 3, fontface = "italic", align = TRUE) +
    theme_tree2() +
    xlim(0, max(node.depth.edgelength(tree)) * 1.3) +
    theme(
      plot.margin = margin(5, 0, 5, 5),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank()
    )
  
  # Count sequences per genus per primer set
  sequences_per_genus <- combined_ani %>%
    filter(!is.na(QueryGenus) & !is.na(QueryAccession)) %>%
    group_by(primer_set, QueryGenus) %>%
    summarise(n_sequences = n_distinct(QueryAccession), .groups = 'drop')
  
  # Prepare identity data with counts
  if (level == "species") {
    identity_data <- plot_data %>%
      select(QueryGenus, QueryFamily, primer_set, value = identity, single_rep, 
             n_species, n_comparisons = n_comparisons_species) %>%
      left_join(sequences_per_genus, by = c("QueryGenus", "primer_set")) %>%
      mutate(metric = "Identity", count_label = n_sequences)
  } else if (level == "genus") {
    identity_data <- plot_data %>%
      select(QueryGenus, QueryFamily, primer_set, value = identity, single_rep,
             n_comparisons = n_comparisons_genus) %>%
      left_join(sequences_per_genus, by = c("QueryGenus", "primer_set")) %>%
      mutate(metric = "Identity", count_label = n_sequences)
  } else {
    identity_data <- plot_data %>%
      select(QueryGenus, QueryFamily, primer_set, value = identity, single_rep,
             n_comparisons = n_comparisons_family) %>%
      left_join(sequences_per_genus, by = c("QueryGenus", "primer_set")) %>%
      mutate(metric = "Identity", count_label = n_sequences)
  }
  
  # Prepare gap data using database-derived counts
  if (level == "species") {
    gap_data <- plot_data %>%
      select(QueryGenus, QueryFamily, primer_set, value = gap) %>%
      mutate(metric = "Gap") %>%
      left_join(
        db_species_per_genus %>% select(QueryGenus, primer_set, n_species_in_genus_db, single_rep),
        by = c("QueryGenus", "primer_set")
      ) %>%
      rename(count_label = n_species_in_genus_db)
    
  } else if (level == "genus") {
    gap_data <- plot_data %>%
      select(QueryGenus, QueryFamily, primer_set, value = gap) %>%
      mutate(metric = "Gap") %>%
      left_join(
        db_genera_per_family %>% 
          select(QueryFamily, primer_set, n_genera_in_family_db, single_rep = single_rep_family),
        by = c("QueryFamily", "primer_set")
      ) %>%
      rename(count_label = n_genera_in_family_db)
    
  } else {
    gap_data <- plot_data %>%
      select(QueryGenus, QueryFamily, primer_set, value = gap) %>%
      mutate(metric = "Gap", single_rep = FALSE, count_label = NA_integer_)
  }
  
  # Get all primer set names
  primer_sets <- sort(unique(plot_data$primer_set))
  
  # Create all combinations for complete heatmap
  all_combinations_identity <- expand_grid(
    QueryGenus = tip_order,
    primer_set = primer_sets,
    metric = "Identity"
  ) %>%
    left_join(taxa_order, by = "QueryGenus") %>%
    left_join(identity_data %>% select(-n_sequences), by = c("QueryGenus", "primer_set", "metric")) %>%
    left_join(sequences_per_genus, by = c("QueryGenus", "primer_set")) %>%
    mutate(count_label = if_else(is.na(count_label), coalesce(n_sequences, 0L), count_label))
  
  all_combinations_gap <- expand_grid(
    QueryGenus = tip_order,
    primer_set = primer_sets,
    metric = "Gap"
  ) %>%
    left_join(taxa_order, by = "QueryGenus") %>%
    left_join(gap_data %>% select(QueryGenus, primer_set, value, count_label, single_rep), 
              by = c("QueryGenus", "primer_set"))
  
  # Set factor levels
  all_combinations_identity$QueryGenus <- factor(all_combinations_identity$QueryGenus, levels = tip_order)
  all_combinations_identity$primer_set <- factor(all_combinations_identity$primer_set, levels = primer_sets)
  
  all_combinations_gap$QueryGenus <- factor(all_combinations_gap$QueryGenus, levels = tip_order)
  all_combinations_gap$primer_set <- factor(all_combinations_gap$primer_set, levels = primer_sets)
  
  # Create heatmap
  p_heatmap <- ggplot() +
    geom_tile(data = all_combinations_identity,
              aes(x = interaction(primer_set, metric), y = QueryGenus, fill = value),
              color = "white", size = 0.3) +
    scale_fill_gradient(
      low = "#F0F921",
      high = "#0C0786",
      name = "Identity (%)",
      na.value = "#D3D3D3"
    ) +
    new_scale_fill()
  
  if (highlight_single_rep) {
    gap_single_rep <- all_combinations_gap %>% filter(single_rep == TRUE)
    gap_multi_rep <- all_combinations_gap %>% filter(single_rep == FALSE | is.na(single_rep))
    
    p_heatmap <- p_heatmap +
      geom_tile(data = gap_multi_rep, 
                aes(x = interaction(primer_set, metric), y = QueryGenus, fill = value),
                color = "white", size = 0.3) +
      scale_fill_gradient2(
        low = "#3288BD",
        mid = "white",
        high = "#D53E4F",
        midpoint = gap_threshold,
        name = "Gap (%)",
        na.value = "#D3D3D3"
      ) +
      new_scale_fill() +
      geom_tile(data = gap_single_rep,
                aes(x = interaction(primer_set, metric), y = QueryGenus),
                fill = "#808080",
                color = "white", size = 0.3)
  } else {
    p_heatmap <- p_heatmap +
      geom_tile(data = all_combinations_gap, 
                aes(x = interaction(primer_set, metric), y = QueryGenus, fill = value),
                color = "white", size = 0.3) +
      scale_fill_gradient2(
        low = "#3288BD",
        mid = "white",
        high = "#D53E4F",
        midpoint = gap_threshold,
        name = "Gap (%)",
        na.value = "#D3D3D3"
      )
  }
  
  # Add text labels
  p_heatmap <- p_heatmap +
    geom_text(
      data = all_combinations_identity %>%
        mutate(text_color = if_else(value >= 98, "white", "black", missing = "black")),
      aes(x = interaction(primer_set, metric), y = QueryGenus, 
          label = count_label, color = text_color),
      size = 2.5, fontface = "bold", show.legend = FALSE
    ) +
    scale_color_identity() +
    geom_text(
      data = all_combinations_gap %>% 
        filter(!is.na(count_label)) %>%
        mutate(text_color = if_else(single_rep == TRUE & highlight_single_rep, 
                                    "white", "black", missing = "black")),
      aes(x = interaction(primer_set, metric), y = QueryGenus, 
          label = count_label, color = text_color),
      size = 2.5, fontface = "bold", show.legend = FALSE
    ) +
    scale_color_identity() +
    scale_y_discrete(position = "right") +
    scale_x_discrete(labels = function(x) {
      parts <- strsplit(as.character(x), "\\.")
      sapply(parts, function(p) paste(p[1], p[2], sep = "\n"))
    }) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank(),
      legend.position = "right",
      plot.margin = margin(5, 5, 5, 0),
      plot.caption = element_text(hjust = 0, size = 9)
    ) +
    labs(
      title = title_text,
      caption = paste0(
        asterisk_label,
        if(highlight_single_rep) {
          "\nLight grey cells: Insufficient data (no gap calculated) | Dark grey cells: Single representative"
        } else {
          "\nLight grey cells: Insufficient data (no gap calculated)"
        }
      ),
      x = NULL
    )
  
  # Combine tree and heatmap
  combined_plot <- p_tree + p_heatmap + 
    plot_layout(widths = c(2, 4))
  
  if (!is.null(output_file)) {
    ggsave(output_file, combined_plot, width = 16, height = 8)
    cat("\nSaved plot to:", output_file, "\n")
  }
  
  return(combined_plot)
}


# ============================================================================
# EXAMPLE USAGE
# ============================================================================
setwd("/nesi/nobackup/uoa04039/CRABS_Nina/crabs_nina//")
# Example 1: Single database analysis

results <- run_complete_ani_pipeline(
  database_file = "./crabs_combined_prefilt_derep.txt",
  blast_file = "./ANI_analysis_new/trnL_ANI_v2.blast",
  output_prefix = "trnL",
  output_dir = "./ANI_analysis_new",
  target_classes = NULL  # Don't filter by class - include everything
)

overlap_results <- calculate_database_overlap(
  database_files = "./crabs_combined_prefilt_derep.txt",species_list_file = "./paleo_list_species.csv"
)


overlap_results <- calculate_database_overlap(
  database_files = "./crabs_combined_prefilt_derep.txt",species_list_file =  "./modern_list_species.csv"  # CSV with Genus and Species columns
)

results <- run_complete_ani_pipeline(
  database_file = "./crabs_combined_prefilt_derep.txt",
  blast_file = "./ANI_analysis_new/trnL_ANI_v2.blast",
  output_prefix = "trnL",
  output_dir = "./ANI_analysis_new",
  target_classes = NULL  # Don't filter by class - include everything
)
blast_files <- c("trnL" = "./ANI_analysis_new/trnL_ANI_v2.blast")
database_files <- c("trnL" = "crabs_combined_prefilt_derep.txt")


filtered_heatmap <- generate_ani_tree_heatmap(
  blast_files = blast_files,
  database_files = database_files,
  level = "species",
  target_taxa_file = "./modern_list_species.csv",  # Automatically filters to these families
  identity_threshold = 97,
  gap_threshold = 1,
  highlight_single_rep = TRUE,
  output_file = "./filtered_species_heatmap.pdf"
)

