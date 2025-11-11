#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("BiocManager", "adegenet", "spider", "BarcodingR")
installed_packages <- rownames(installed.packages())
sapply(packages, function(pkg) {
  if (!pkg %in% installed_packages) install.packages(pkg)
})

# Load the libraries
lapply(packages[-1], library, character.only = TRUE)

#------------------------------------# SET WORKING DIRECTORY #------------------------------------#

setwd("/media/karla/stash/sharkray_lab/project/bash_rrr/test") # *CHANGE*
getwd() # check wd

#-----------------------------------------# IMPORT DATA #-----------------------------------------#

# import fasta file - stored as matrix class DNAbin (default - can change by adding as.character parameter)
# use adegenet for this - better for aligned coding DNA barcodes whereas ape is used for unaligned ones
# also better at reading larger datasets compared to ape
seq_data_motus <- adegenet::fasta2DNAbin("data/Him_nd2_motus.fsname.fasta", quiet = TRUE)

# reference dataset with the representative haplotype sequences for the different MOTUs
ref_data <- adegenet::fasta2DNAbin("data/Him_nd2_motu_ref.fasta", quiet = TRUE)

# import haplotype sequences to be queried
hap_data_motus <- adegenet::fasta2DNAbin("nd2/haplo_stats/Him_nd2_comb_haplotypes.fasta", quiet = TRUE) 

#----------------------------------------# BCMA ANALYSIS #----------------------------------------#

# distance matrix - K2P
pGen_dist <- ape::dist.dna(seq_data_motus, pairwise.deletion = TRUE, as.matrix = TRUE)

# extract names
specimens_motus <- rownames(seq_data_motus)
species_motus <- sub(".*_(MOTU[0-9]{2})$", "\\1", specimens_motus)

# run determine the optimum threshold - test different thresholds
spider::threshOpt(pGen_dist, species_motus, threshold = 0.011)
opt_thresh <- spider::localMinima(pGen_dist)

# create a range of thresholds to test
thresh_val <- seq(0.001, 0.05, by = 0.001)
sens <- lapply(thresh_val, function(x) threshOpt(pGen_dist, species_motus, threshold = x))
sens_mat <- do.call(rbind, sens)

# Assuming you have sensitivity and specificity in your matrix `sens_mat`
# sens_mat contains sensitivity in column 4 and specificity in column 5
thresholds <- sens_mat[, 1]  # The first column is the thresholds
sensitivity <- sens_mat[, 4]  # Column 4 is sensitivity
specificity <- sens_mat[, 5]  # Column 5 is specificity

# Create a plot for Sensitivity (Primary axis)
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

# run bcma
bcma_results <- spider::bestCloseMatch(pGen_dist, species_motus, threshold = 0.011, names = TRUE)

# output csv file with the results *CHANGE*
write.csv(bcma_results, "nd2/spec_assign/bcma_results.csv")

#------------------------------------# SPECIMEN ASSIGNMENTS #-----------------------------------#

##from Delrieu‐Trottin et al. 2020
# We used the barcoding.spe.identify function specifying
# “bpNewTrainingOnly” in the first run and “bpUseTrained” in the second
# run of the function to perform BP. We used the barcoding.spe.identify
# function with the option “fuzzyId” to perform FZ and the barcoding.
# spe.identify2 function specifying a search for a kmer length up to 5
# to perform the FZKMER method. Both FZ and FZKMER methods
# assign to each potential identification an “FMF value” in the range
# of 0–1, indicating likelihood of the assignment (Zhang, Feng, et al.,
# 2012), while BP assigns to each identification a “bp.probilities” also in
# a range of 0–1. For the sake of clarity, we will refer hereafter to both
# the bp.probabilities and the FMF values as “probabilities.” As the dif-
# ferent methods can lead to conflicting results, a consensus has been
# established for the multiple methods using the consensus.identify
# function of the barcodingR package. We considered that a consensus
# emerged if at least two methods were converging. Finally, we com-
# puted the ratio of the intraspecific K2P genetic distance of a selected
# OTU to the nearest neighbor K2P genetic distance for each method
# to test whether the selected OTU was the least distant possible and
# spot potential false positives (i.e., specimens incorrectly assigned).

# BP method - using barcoding.spe.identify - first train the model
bp_results <- BarcodingR::barcoding.spe.identify(ref_data, hap_data_motus, method = "bpNewTrainingOnly")

# then run data against model
bp_results <- BarcodingR::barcoding.spe.identify(ref_data, hap_data_motus, method = "bpUseTrained")

# output csv file with the results *CHANGE*
bp_results_df <- bp_results$output_identified
write.csv(bp_results_df, "nd2/spec_assign/bp_results.csv")

## FZ method - also using the same function but just different method
fz_results <- BarcodingR::barcoding.spe.identify(ref_data, hap_data_motus, method = "fuzzyId")

# output csv file with the results *CHANGE*
fz_results_df <- fz_results$output_identified
write.csv(fz_results_df, "nd2/spec_assign/fz_results.csv")

## FZKMER method - using barcoding.spe.identify2
fzkmer_results <- BarcodingR::barcoding.spe.identify2(ref_data, hap_data_motus, kmer = 5, optimization = TRUE)

#output csv file with the results *CHANGE*
fzkmer_results_df <- fzkmer_results$output_identified
write.csv(fzkmer_results_df, "nd2/spec_assign/fzkmer_results.csv")

#---------------------------------------------# END #---------------------------------------------#