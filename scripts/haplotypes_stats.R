#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("BiocManager", "haplotypes", "pegas", "ape", "dplyr", "stringr", "phangorn")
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

# Import fasta file while converting it from dnabin to dna object *CHANGE*
seq_dnabin <- read.dna("data/Him_nd2_out.fsname.fasta", format = "fasta")
seq_dna <- as.dna(seq_dnabin)

#-------------------------------------# GENERATE HAPLOTYPES #-------------------------------------#

# generate haplotype data
# "sic" - treat gaps as missing characters and coding them separately following the simple indel coding method.
haplo_result <- haplotypes::haplotype(seq_dna, indels = "sic")

# give one sequence for each haplotype - the full sequence - no contants removed
haplo_list_seq <- as.list(as.dna(haplo_result))   # convert to list
class(haplo_list_seq)

# give haplotype sequences names *CHANGE*
names(haplo_list_seq) <- paste0("H3.", sprintf("%03d", seq_along(haplo_list_seq)))

haplo_dna <- as.DNAbin(haplo_list_seq) # convert list to dna
class(haplo_dna)

#---------------------------------------# CALCULATE STATS #---------------------------------------#

## TOTAL
# calculate and tabulate
stats_table_total <- data.frame(
  N = nrow(seq_dna),      # Number of sequences
  H = haplo_result@nhap, # Number of haplotypes
  hd = hap.div(seq_dnabin),  # Haplotype diversity
  pi = nuc.div(seq_dnabin)   # Nucleotide diversity
)

# Output the stats table
print(stats_table_total)

#------------------------------------------# WRITE DATA #------------------------------------------#

# save haplotype results to csv file *CHANGE*
haplo_list <- as.list(haplo_result)
capture.output(haplo_list$haplist, file = "nd2/haplo_stats/Him_nd2_out_haplotypes.csv")

# Save as a CSV file *CHANGE*
write.csv(stats_table_total, file = "nd2/haplo_stats/Him_nd2_out_stats_total.csv", row.names = FALSE)

# export DNAbin to FASTA file *CHANGE*
write.dna(haplo_dna, file = "nd2/haplo_stats/Him_nd2_out_haplotypes.fasta", format = "fasta")

# Write the NEXUS file *CHANGE*
# write.nexus.data(haplo_dna, file = "cytb/haplo_stats/Him_cytb_out_haplotypes.nex", datablock = FALSE, interleaved = FALSE)

# write haplotypes to PHYLIP file *CHANGE*
# write.phyDat(haplo_dna, file = "cytb/haplo_stats/Him_cytb_out_haplotypes.phy", format = "phylip")

#---------------------------------------------# END #---------------------------------------------#


