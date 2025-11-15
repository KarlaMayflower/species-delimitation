#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("data.table", "ape", "dplyr", "phangorn")
installed_packages <- rownames(installed.packages())
sapply(packages, function(pkg) {
  if (!pkg %in% installed_packages) install.packages(pkg)
})

# Load the libraries
lapply(packages, library, character.only = TRUE)

#------------------------------------------# FUNCTIONS #------------------------------------------#

# Function to transform species names
# Converts "Himantura uarnak" to "Him_uarnak", "Himantura sp. 1" to "Him_sp1", etc.
transform_species <- function(species) {
  # Remove any identifiers after the species name but keep trailing numbers if present
  clean_species <- gsub(" sp\\.\\s*(\\d*)\\s*.*$", " sp\\1", species)

  # Extract the genus and species
  split_species <- strsplit(clean_species, "\\s+")

  # Combine the genus abbreviation and species name, with an underscore
  new_species <- sapply(split_species, function(x) {
    genus <- substr(x[1], 1, 3)
    species <- ifelse(grepl("^sp\\d*$", x[length(x)]), x[length(x)],
                      paste(x[-1], collapse = ""))
    paste0(genus, "_", species)
  })

  # Remove spaces from the final species name (in case of sp1 or similar)
  new_species <- gsub("\\s+", "", new_species)
  return(new_species)
}

# Function to replace sequence names in FASTA file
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
    } else if (nrow(match_rows) == 0) {
      warning("No match found for sequence: ", seq_name)
    } else {
      warning("Multiple matches found for sequence: ", seq_name,
              ". Using first match.")
      seq_names[i] <- match_rows$fsname[1]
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

#---------------------------------# CONFIGURATION SECTION #---------------------------------#

# *CHANGE* Select mode: "nexus" for pre-delimitation naming, "motu" for post-delimitation
mode <- "nexus"

# *CHANGE* Set this to your project root directory (where your data/ folder is located)
setwd("/media/karla/stash/sharkray_lab/project/bash_rrr/test/data")
cat("Working directory set to:", getwd(), "\n")
cat("Running in mode:", mode, "\n\n")

#---------------------------------# MODE 1: NEXUS (PRE-DELIMITATION) #---------------------------------#

if (mode == "nexus") {
  cat("=== NEXUS MODE: Creating standardized naming convention ===\n")

  #------------------------------------# IMPORT AND MERGE DATA #------------------------------------#

  # *CHANGE* Read csv files for all markers
  # Species names should be in the format "genus_species", this includes "sp." and "sp. 1";
  # any other identifiers should be removed
  cat("Reading metadata files...\n")

  csv_filepath_coi <- "Him_coi_metadata.csv"
  csv_filepath_cytb <- "Him_cytb_metadata.csv"
  csv_filepath_nd2 <- "Him_nd2_metadata.csv"
  csv_filepath_own <- "Him_own_metadata.csv"

  # Check which files exist and read them
  csv_data_list <- list()

  if (file.exists(csv_filepath_coi)) {
    csv_data_list$coi <- fread(csv_filepath_coi, header = TRUE, sep = ",")
    cat("  - COI:", nrow(csv_data_list$coi), "sequences\n")
  }
  if (file.exists(csv_filepath_cytb)) {
    csv_data_list$cytb <- fread(csv_filepath_cytb, header = TRUE, sep = ",")
    cat("  - cytb:", nrow(csv_data_list$cytb), "sequences\n")
  }
  if (file.exists(csv_filepath_nd2)) {
    csv_data_list$nd2 <- fread(csv_filepath_nd2, header = TRUE, sep = ",")
    cat("  - nd2:", nrow(csv_data_list$nd2), "sequences\n")
  }
  if (file.exists(csv_filepath_own)) {
    csv_data_list$own <- fread(csv_filepath_own, header = TRUE, sep = ",")
    cat("  - own data:", nrow(csv_data_list$own), "sequences\n")
  }

  if (length(csv_data_list) == 0) {
    stop("No metadata CSV files found. Check file paths and working directory.")
  }

  # *CHANGE* Read fasta file
  fasta_filepath <- "Him_cytb_comb.fasta"

  if (!file.exists(fasta_filepath)) {
    stop("FASTA file not found: ", fasta_filepath)
  }

  cat("\nReading FASTA file:", fasta_filepath, "\n")
  seq_fasta <- read.dna(fasta_filepath, format = "fasta")
  cat("  - Sequences in FASTA:", nrow(seq_fasta), "\n")

  # Create combined marker csv data frame for coi, cytb, nd2 and own
  csv_data <- rbindlist(csv_data_list, fill = TRUE)
  cat("\nCombined metadata contains", nrow(csv_data), "total sequences\n")

  #------------------------------------# DATASET MANIPULATION #-------------------------------------#

  cat("Transforming species names...\n")
  # Apply the function to the species column
  csv_data$species <- transform_species(csv_data$species)

  # Create names for sequences in the CSV file by combining species_name and dataset_id
  csv_data <- csv_data %>%
    mutate(fsname = paste(species, dataset_id, sep = "_"))

  cat("Replacing FASTA sequence names...\n")
  # Replace names in the FASTA file
  mod_seq <- replace_fasta_names(seq_fasta, csv_data)

  #------------------------------------------# WRITE DATA #------------------------------------------#

  # *CHANGE* Save the modified CSV file
  output_csv <- "Him_all_metadata.fsname.csv"
  fwrite(csv_data, file = output_csv)
  cat("\nSaved combined metadata to:", output_csv, "\n")

  # Write the modified FASTA file
  output_fasta <- gsub(".fasta", ".fsname.fasta", fasta_filepath)
  write.dna(mod_seq, file = output_fasta, format = "fasta")
  cat("Saved modified FASTA to:", output_fasta, "\n")

  # Write haplotypes to PHYLIP file
  output_phylip <- gsub(".fasta", ".phy", fasta_filepath)
  write.phyDat(mod_seq, file = output_phylip, format = "phylip")
  cat("Saved PHYLIP format to:", output_phylip, "\n")

  cat("\n=== NEXUS mode complete ===\n")

#---------------------------------# MODE 2: MOTU (POST-DELIMITATION) #---------------------------------#

} else if (mode == "motu") {
  cat("=== MOTU MODE: Adding MOTU assignments to sequence names ===\n")

  #------------------------------------# IMPORT AND MERGE DATA #------------------------------------#

  # *CHANGE* Read csv file using data.table library
  # Species names should be in the format "genus_species", this includes "sp." and "sp. 1";
  # any other identifiers should be removed
  # CSV file should contain a "consensus" column with MOTU assignments
  csv_filepath <- "Him_cytb_motus.csv"

  if (!file.exists(csv_filepath)) {
    stop("MOTU CSV file not found: ", csv_filepath)
  }

  cat("Reading MOTU metadata file:", csv_filepath, "\n")
  csv_data <- fread(csv_filepath, header = TRUE, sep = ",")
  cat("  - Sequences in metadata:", nrow(csv_data), "\n")

  # Check that consensus column exists
  if (!"consensus" %in% colnames(csv_data)) {
    stop("CSV file must contain a 'consensus' column with MOTU assignments.")
  }

  # Check for valid MOTU assignments
  if (any(is.na(csv_data$consensus))) {
    warning("Some sequences have NA in the consensus column. ",
            "These will be labeled as 'MOTUNA'.")
    csv_data$consensus[is.na(csv_data$consensus)] <- "NA"
  }

  # *CHANGE* Read fasta file using ape library
  fasta_filepath <- "Him_cytb_comb.fasta"

  if (!file.exists(fasta_filepath)) {
    stop("FASTA file not found: ", fasta_filepath)
  }

  cat("Reading FASTA file:", fasta_filepath, "\n")
  seq_fasta <- read.dna(fasta_filepath, format = "fasta")
  cat("  - Sequences in FASTA:", nrow(seq_fasta), "\n")

  #------------------------------------# DATASET MANIPULATION #-------------------------------------#

  cat("Transforming species names...\n")
  # Apply the function to the species column
  csv_data$species <- transform_species(csv_data$species)

  # Add MOTU prefix to consensus column
  csv_data$consensus <- paste0("MOTU", csv_data$consensus)

  # Create names for sequences in the CSV file by combining species_name, dataset_id, and MOTU
  csv_data <- csv_data %>%
    mutate(fsname = paste(species, dataset_id, consensus, sep = "_"))

  cat("Replacing FASTA sequence names with MOTU assignments...\n")
  # Replace names in the FASTA file
  mod_seq <- replace_fasta_names(seq_fasta, csv_data)

  # Count MOTUs
  unique_motus <- unique(csv_data$consensus)
  cat("  - Unique MOTUs found:", length(unique_motus), "\n")
  cat("  - MOTU labels:", paste(sort(unique_motus), collapse = ", "), "\n")

  #------------------------------------------# WRITE DATA #------------------------------------------#

  # Write the modified FASTA file
  output_fasta <- gsub("comb.fasta", "motus.fsname.fasta", fasta_filepath)
  write.dna(mod_seq, file = output_fasta, format = "fasta")
  cat("\nSaved modified FASTA to:", output_fasta, "\n")

  # Write the NEXUS file
  output_nexus <- gsub("comb.fasta", "motus.nex", fasta_filepath)
  write.nexus.data(mod_seq, file = output_nexus, datablock = FALSE)
  cat("Saved NEXUS format to:", output_nexus, "\n")

  cat("\n=== MOTU mode complete ===\n")

} else {
  stop("Invalid mode. Please set mode to either 'nexus' or 'motu'.")
}

#---------------------------------------------# END #---------------------------------------------#
