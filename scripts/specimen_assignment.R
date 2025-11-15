#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("adegenet", "spider", "BarcodingR")
installed_packages <- rownames(installed.packages())
sapply(packages, function(pkg) {
  if (!pkg %in% installed_packages) install.packages(pkg)
})

# Load the libraries
lapply(packages, library, character.only = TRUE)

#------------------------------------# SET WORKING DIRECTORY #------------------------------------#

# *CHANGE* Set this to your project root directory
setwd("/media/karla/stash/sharkray_lab/project/bash_rrr/test")
cat("Working directory set to:", getwd(), "\n\n")

#-----------------------------------------# IMPORT DATA #-----------------------------------------#

cat("=== Specimen Assignment Analysis ===\n")

# *CHANGE* Import fasta file - stored as matrix class DNAbin
# Use adegenet for aligned coding DNA barcodes (better for larger datasets than ape)
seq_file <- "data/Him_nd2_motus.fsname.fasta"
ref_file <- "data/Him_nd2_motu_ref.fasta"
hap_file <- "nd2/haplo_stats/Him_nd2_comb_haplotypes.fasta"

# Check that all required files exist
if (!file.exists(seq_file)) {
  stop("Sequence file not found: ", seq_file)
}
if (!file.exists(ref_file)) {
  stop("Reference file not found: ", ref_file,
       "\n  Create this file with one representative sequence per MOTU.")
}
if (!file.exists(hap_file)) {
  stop("Haplotype file not found: ", hap_file,
       "\n  Run haplotypes_stats.R first to generate haplotype sequences.")
}

cat("Reading data files...\n")
cat("  - Sequence data:", seq_file, "\n")
seq_data_motus <- adegenet::fasta2DNAbin(seq_file, quiet = TRUE)
cat("    Loaded", nrow(seq_data_motus), "sequences\n")

cat("  - Reference data:", ref_file, "\n")
ref_data <- adegenet::fasta2DNAbin(ref_file, quiet = TRUE)
cat("    Loaded", nrow(ref_data), "reference sequences\n")

cat("  - Haplotype data:", hap_file, "\n")
hap_data_motus <- adegenet::fasta2DNAbin(hap_file, quiet = TRUE)
cat("    Loaded", nrow(hap_data_motus), "haplotypes to assign\n") 

#----------------------------------------# BCMA ANALYSIS #----------------------------------------#

cat("\n--- BCMA (Best Close Match Analysis) ---\n")

# Calculate distance matrix using Kimura-2-parameter (K2P) model
cat("Calculating genetic distance matrix (K2P)...\n")
pGen_dist <- ape::dist.dna(seq_data_motus, pairwise.deletion = TRUE, as.matrix = TRUE)

# Extract specimen and MOTU names
specimens_motus <- rownames(seq_data_motus)
species_motus <- sub(".*_(MOTU[0-9]{2})$", "\\1", specimens_motus)

# Validate that MOTU names were extracted correctly
unique_motus <- unique(species_motus)
cat("  - Unique MOTUs in dataset:", length(unique_motus), "\n")
cat("  - MOTU labels:", paste(sort(unique_motus), collapse = ", "), "\n")

if (any(species_motus == specimens_motus)) {
  warning("Some MOTU names could not be extracted. Check sequence naming convention.")
}

# Determine the optimum threshold
cat("\nDetermining optimal threshold...\n")
spider::threshOpt(pGen_dist, species_motus, threshold = 0.011)
opt_thresh <- spider::localMinima(pGen_dist)
cat("  - Local minima threshold:", round(opt_thresh, 4), "\n")

# Test a range of thresholds to evaluate sensitivity and specificity
cat("Testing range of thresholds for optimization...\n")
thresh_val <- seq(0.001, 0.05, by = 0.001)
sens <- lapply(thresh_val, function(x) threshOpt(pGen_dist, species_motus, threshold = x))
sens_mat <- do.call(rbind, sens)

# Extract sensitivity and specificity data
thresholds <- sens_mat[, 1]  # The first column is the thresholds
sensitivity <- sens_mat[, 4]  # Column 4 is sensitivity
specificity <- sens_mat[, 5]  # Column 5 is specificity

# Create a plot for Sensitivity and Specificity vs Threshold
cat("  - Creating sensitivity/specificity plot...\n")
plot(thresholds, sensitivity, type = "l", col = "#0072B2", lwd = 2,
     ylim = c(0, 1), xlab = "Threshold", ylab = "Sensitivity",
     main = "Sensitivity and Specificity vs Threshold")

# Add a secondary Y-axis for Specificity
par(new = TRUE)
plot(thresholds, specificity, type = "l", col = "#D55E00", lwd = 2,
     ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
axis(4)
mtext("Specificity", side = 4, line = 3)

# Add a legend to differentiate the lines
legend("bottomright", legend = c("Sensitivity", "Specificity"),
       col = c("#0072B2", "#D55E00"), lty = 1, lwd = 2)

# Run BCMA with optimal threshold
cat("\nRunning BCMA with threshold = 0.011...\n")
bcma_results <- spider::bestCloseMatch(pGen_dist, species_motus,
                                       threshold = 0.011, names = TRUE)

# *CHANGE* Output directory
output_dir <- "nd2/spec_assign"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat("Created output directory:", output_dir, "\n")
}

# Output CSV file with the results
bcma_file <- file.path(output_dir, "bcma_results.csv")
write.csv(bcma_results, bcma_file)
cat("  - Saved BCMA results:", bcma_file, "\n")

#------------------------------------# SPECIMEN ASSIGNMENTS #-----------------------------------#

# Methods based on Delrieu-Trottin et al. 2020:
# Multiple assignment methods are used to assign specimens/haplotypes to MOTUs.
# - BP (Bayesian Posterior): Assigns bp.probabilities (0-1 range)
# - FZ (Fuzzy Identification): Assigns FMF values (0-1 range)
# - FZKMER (Fuzzy K-mer): Similar to FZ but uses k-mer matching
# A consensus approach is recommended when methods produce conflicting results.

cat("\n--- BP (Bayesian Posterior) Method ---\n")
cat("Training model with reference sequences...\n")
bp_results <- BarcodingR::barcoding.spe.identify(ref_data, hap_data_motus,
                                                  method = "bpNewTrainingOnly")

cat("Running assignments against trained model...\n")
bp_results <- BarcodingR::barcoding.spe.identify(ref_data, hap_data_motus,
                                                  method = "bpUseTrained")

# Output CSV file with the results
bp_results_df <- bp_results$output_identified
bp_file <- file.path(output_dir, "bp_results.csv")
write.csv(bp_results_df, bp_file)
cat("  - Saved BP results:", bp_file, "\n")

cat("\n--- FZ (Fuzzy Identification) Method ---\n")
cat("Running fuzzy identification...\n")
fz_results <- BarcodingR::barcoding.spe.identify(ref_data, hap_data_motus,
                                                  method = "fuzzyId")

# Output CSV file with the results
fz_results_df <- fz_results$output_identified
fz_file <- file.path(output_dir, "fz_results.csv")
write.csv(fz_results_df, fz_file)
cat("  - Saved FZ results:", fz_file, "\n")

cat("\n--- FZKMER (Fuzzy K-mer) Method ---\n")
cat("Running k-mer based identification (k=5)...\n")
fzkmer_results <- BarcodingR::barcoding.spe.identify2(ref_data, hap_data_motus,
                                                       kmer = 5, optimization = TRUE)

# Output CSV file with the results
fzkmer_results_df <- fzkmer_results$output_identified
fzkmer_file <- file.path(output_dir, "fzkmer_results.csv")
write.csv(fzkmer_results_df, fzkmer_file)
cat("  - Saved FZKMER results:", fzkmer_file, "\n")

cat("\n=== Specimen assignment analysis complete ===\n")
cat("All assignment results saved to:", output_dir, "\n")
cat("\nNext steps:\n")
cat("  - Compare results from different methods\n")
cat("  - Establish consensus assignments (2+ methods converging)\n")
cat("  - Validate assignments by checking genetic distances\n")

#---------------------------------------------# END #---------------------------------------------#