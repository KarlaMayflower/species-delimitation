#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("haplotypes", "pegas", "ape", "dplyr", "stringr", "phangorn")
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

cat("=== Haplotype Analysis ===\n")

# *CHANGE* Import fasta file while converting it from dnabin to dna object
input_file <- "data/Him_nd2_out.fsname.fasta"

if (!file.exists(input_file)) {
  stop("Input FASTA file not found: ", input_file)
}

cat("Reading sequence data from:", input_file, "\n")
seq_dnabin <- read.dna(input_file, format = "fasta")
cat("  - Sequences loaded:", nrow(seq_dnabin), "\n")

seq_dna <- as.dna(seq_dnabin)

#-------------------------------------# GENERATE HAPLOTYPES #-------------------------------------#

cat("\nGenerating haplotypes...\n")
# Generate haplotype data
# "sic" - treat gaps as missing characters and coding them separately
# following the simple indel coding method.
haplo_result <- haplotypes::haplotype(seq_dna, indels = "sic")

# Give one sequence for each haplotype - the full sequence - no constants removed
haplo_list_seq <- as.list(as.dna(haplo_result))   # convert to list

# *CHANGE* Give haplotype sequences names (e.g., "H3" for Himantura dataset 3)
haplotype_prefix <- "H3"
names(haplo_list_seq) <- paste0(haplotype_prefix, ".",
                                sprintf("%03d", seq_along(haplo_list_seq)))

cat("  - Number of haplotypes identified:", length(haplo_list_seq), "\n")

haplo_dna <- as.DNAbin(haplo_list_seq) # convert list to dna

#---------------------------------------# CALCULATE STATS #---------------------------------------#

cat("\nCalculating diversity statistics...\n")

## TOTAL
# Calculate and tabulate
stats_table_total <- data.frame(
  N = nrow(seq_dna),      # Number of sequences
  H = haplo_result@nhap, # Number of haplotypes
  hd = hap.div(seq_dnabin),  # Haplotype diversity
  pi = nuc.div(seq_dnabin)   # Nucleotide diversity
)

# Output the stats table
cat("\nDiversity Statistics:\n")
cat("  - Number of sequences (N):", stats_table_total$N, "\n")
cat("  - Number of haplotypes (H):", stats_table_total$H, "\n")
cat("  - Haplotype diversity (hd):", round(stats_table_total$hd, 4), "\n")
cat("  - Nucleotide diversity (pi):", round(stats_table_total$pi, 5), "\n")

#------------------------------------------# WRITE DATA #------------------------------------------#

cat("\nSaving results...\n")

# *CHANGE* Specify output directory and file prefix
output_dir <- "nd2/haplo_stats"
output_prefix <- "Him_nd2_out"

# Check that output directory exists
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat("Created output directory:", output_dir, "\n")
}

# Save haplotype assignments to CSV file
haplo_list <- as.list(haplo_result)
haplo_csv <- file.path(output_dir, paste0(output_prefix, "_haplotypes.csv"))

# Create a properly formatted data frame for haplotype assignments
haplo_assignment_df <- data.frame(
  haplotype = rep(names(haplo_list_seq), sapply(haplo_list$haplist, length)),
  sequence = unlist(haplo_list$haplist)
)
write.csv(haplo_assignment_df, file = haplo_csv, row.names = FALSE)
cat("  - Saved haplotype assignments:", haplo_csv, "\n")

# Save diversity statistics as a CSV file
stats_csv <- file.path(output_dir, paste0(output_prefix, "_stats_total.csv"))
write.csv(stats_table_total, file = stats_csv, row.names = FALSE)
cat("  - Saved diversity statistics:", stats_csv, "\n")

# Export DNAbin to FASTA file
haplo_fasta <- file.path(output_dir, paste0(output_prefix, "_haplotypes.fasta"))
write.dna(haplo_dna, file = haplo_fasta, format = "fasta")
cat("  - Saved haplotype sequences:", haplo_fasta, "\n")

# OPTIONAL: Write the NEXUS file
# Uncomment to export haplotypes in NEXUS format
# haplo_nexus <- file.path(output_dir, paste0(output_prefix, "_haplotypes.nex"))
# write.nexus.data(haplo_dna, file = haplo_nexus, datablock = FALSE,
#                  interleaved = FALSE)
# cat("  - Saved NEXUS file:", haplo_nexus, "\n")

# OPTIONAL: Write haplotypes to PHYLIP file
# Uncomment to export haplotypes in PHYLIP format
# haplo_phylip <- file.path(output_dir, paste0(output_prefix, "_haplotypes.phy"))
# write.phyDat(haplo_dna, file = haplo_phylip, format = "phylip")
# cat("  - Saved PHYLIP file:", haplo_phylip, "\n")

cat("\n=== Haplotype analysis complete ===\n")

#---------------------------------------------# END #---------------------------------------------#


