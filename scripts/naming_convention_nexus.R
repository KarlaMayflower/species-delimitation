#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("BiocManager", "data.table", "ape", "dplyr", "phangorn")
installed_packages <- rownames(installed.packages())
sapply(packages, function(pkg) {
  if (!pkg %in% installed_packages) install.packages(pkg)
})

# Load the libraries
lapply(packages[-1], library, character.only = TRUE)

#------------------------------------------# FUNCTIONS #------------------------------------------#

# Function to transform species names
transform_species <- function(species) {
  # Remove any identifiers after the species name but keep trailing numbers if present
  clean_species <- gsub(" sp\\.\\s*(\\d*)\\s*.*$", " sp\\1", species)
  
  # Extract the genus and species
  split_species <- strsplit(clean_species, "\\s+")
  
  # Combine the genus abbreviation and species name, with an underscore
  new_species <- sapply(split_species, function(x) {
    genus <- substr(x[1], 1, 3)
    species <- ifelse(grepl("^sp\\d*$", x[length(x)]), x[length(x)], paste(x[-1], collapse = ""))
    paste0(genus, "_", species)
  })
  
  # Remove spaces from the final species name (in case of sp1 or similar)
  new_species <- gsub("\\s+", "", new_species)
  return(new_species)
}

# function to replace sequence names in FASTA file
replace_fasta_names <- function(sequences, csv_data) {
  # Check if sequences is a matrix or a list
  if (is.matrix(sequences)) {
    seq_names <- rownames(sequences)
  } else {
    seq_names <- names(sequences)
  }
  # Modify the sequence names in the FASTA file
  for (i in seq_along(seq_names)) {
    seq_name <- seq_names[i]
    # Check all rows in csv_data for matching dataset_id
    match_rows <- csv_data[csv_data$dataset_id == seq_name, ]
    if (nrow(match_rows) == 1) {
      new_name <- match_rows$fsname
      seq_names[i] <- new_name
    }
  }
  # Update sequence names
  if (is.matrix(sequences)) {
    rownames(sequences) <- seq_names
  } else {
    names(sequences) <- seq_names
  }
  return(sequences)
}

#------------------------------------# SET WORKING DIRECTORY #------------------------------------#

setwd("/media/karla/stash/sharkray_lab/project/bash_rrr/test/data") # *CHANGE*
getwd() # check wd

#------------------------------------# IMPORT AND MERGE DATA #------------------------------------#

# read csv files *CHANGE*
# species names should be in the format "genus_species", this includes "sp." and "sp. 1";
# any other identifiers should be removed
csv_filepath_coi <- "Him_coi_metadata.csv"
csv_data_coi <- fread(csv_filepath_coi, header = TRUE, sep = ",") # read CSV file using data.table library
csv_filepath_cytb <- "Him_cytb_metadata.csv"
csv_data_cytb <- fread(csv_filepath_cytb, header = TRUE, sep = ",") # read CSV file using data.table library
csv_filepath_nd2 <- "Him_nd2_metadata.csv"
csv_data_nd2 <- fread(csv_filepath_nd2, header = TRUE, sep = ",") # read CSV file using data.table library
csv_filepath_own <- "Him_own_metadata.csv"
csv_data_own <- fread(csv_filepath_own, header = TRUE, sep = ",") # read CSV file using data.table library

# read fasta file *CHANGE*
fasta_filepath <- "Him_cytb_comb.fasta"
seq_fasta <- read.dna(fasta_filepath, format = "fasta") # read FASTA file using ape library

# create combined marker csv data frame for coi, cytb, nd2 and own *CHANGE*
csv_data <- rbind(csv_data_coi, csv_data_cytb, csv_data_nd2, csv_data_own, fill = TRUE)

#------------------------------------# DATASET MANIPULATION #-------------------------------------#

# Apply the function to the species column
csv_data$species <- transform_species(csv_data$species)

# create names for sequences in the CSV file by combining species_name and dataset_id
csv_data <- csv_data %>%
  mutate(fsname = paste(species, dataset_id, sep = "_"))

# replace names in the FASTA file
mod_seq <- replace_fasta_names(seq_fasta, csv_data) # replace sequences' names with new ones

#------------------------------------------# WRITE DATA #------------------------------------------#

# save the modified CSV file *CHANGE*
fwrite(csv_data, file = "Him_all_metadata.fsname.csv")

# Write the modified FASTA file
write.dna(mod_seq, file = gsub(".fasta", ".fsname.fasta", fasta_filepath), format = "fasta")

# write haplotypes to PHYLIP file
write.phyDat(mod_seq, file = gsub(".fasta", ".phy", fasta_filepath), format = "phylip")

#---------------------------------------------# END #---------------------------------------------#
