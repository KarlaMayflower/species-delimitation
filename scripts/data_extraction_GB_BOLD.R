#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("refdb", "tidyverse", "bold", "dplyr", "bioseq")
installed_packages <- rownames(installed.packages())
sapply(packages, function(pkg) {
  if (!pkg %in% installed_packages) install.packages(pkg)
})

# Load the libraries
lapply(packages, library, character.only = TRUE)

#------------------------------------------# FUNCTIONS #------------------------------------------#

# Function to merge the columns with the specified condition
merge_columns <- function(data, col1, col2, new_col) {
  data[[new_col]] <- ifelse(is.na(data[[col1]]), data[[col2]], data[[col1]])
  return(data)
}

# function that does the conversion
write_fasta <- function(data, filename) {
  fasta_lines <- apply(data, 1, function(row) {
    c(paste(">", row["dataset_id"], sep = ""), as.character(row["sequence"]))
  })
  fasta_lines <- unlist(fasta_lines)
  writeLines(fasta_lines, filename)
}

#------------------------------------# SET WORKING DIRECTORY #------------------------------------#

# *CHANGE* Set this to your project root directory (where your data/ folder is located)
setwd("/media/karla/stash/sharkray_lab/project/bash_rrr/test")
cat("Working directory set to:", getwd(), "\n")

#------------------------------------# EXTRACT AND POOL DATA #------------------------------------#

# *CHANGE* Indicate target marker: "COI", "nd2", or "cytb"
target_mark <- "nd2"
cat("Downloading sequence data from NCBI for marker:", target_mark, "\n")

# Download from NCBI with error handling
raw_ncbi <- tryCatch({
  # *CHANGE* Download sequence data from NCBI
  # Options: "Himantura COI" / "Himantura NADH dehydrogenase subunit 2" / "Himantura cytb"
  refdb_import_NCBI("Himantura NADH dehydrogenase subunit 2")
}, error = function(e) {
  stop("Failed to download data from NCBI. Check your internet connection or query string.\n  Error: ", e$message)
})

cat("Successfully downloaded", nrow(raw_ncbi), "sequences from NCBI\n")

# For COI marker, also download from BOLD database
if (target_mark == "COI") {
  cat("Downloading additional COI data from BOLD database...\n")

  raw_bold <- tryCatch({
    bold_seqspec(taxon = "Himantura", marker = "COI-5P", fill = TRUE)
  }, error = function(e) {
    warning("Failed to download data from BOLD. Continuing with NCBI data only.\n  Error: ", e$message)
    NULL
  })

  # Merge the two dataframes if BOLD download was successful
  if (!is.null(raw_bold)) {
    cat("Successfully downloaded", nrow(raw_bold), "sequences from BOLD\n")
    comb_data <- full_join(raw_ncbi, raw_bold, join_by("id" == "genbank_accession"))
    cat("Combined dataset contains", nrow(comb_data), "sequences\n")
  } else {
    comb_data <- raw_ncbi
  }
}

#------------------------------# DATASET MANIPULATION AND CLEANUP #-------------------------------#

if (target_mark == "COI") {
  manip_data <- comb_data %>%
    # convert nucleotides field (character vector) to DNA (same as sequence field)
    mutate(nucleotides = new_dna(nucleotides)) %>% 
    # combine various fields into one field using defined function
    merge_columns("nucleotides", "sequence", "sequence") %>% 
    merge_columns("gene", "markercode", "marker") %>%
    merge_columns("genus_name", "genus", "genus") %>%
    merge_columns("country_location", "country", "country") %>%
    merge_columns("lat", "latitude", "latitude") %>%
    merge_columns("lon", "longitude", "longitude") %>%
    # combine info while removing "NA" values
    unite(locality, country, province_state, region, sector, exactsite, sep = ", ", na.rm = TRUE) %>%
    unite(species, species_name, species, sep = ", ", na.rm = TRUE) %>%
    # rename BOLD id
    rename(bold_id = processid)
} else { #change variables to be consistent going forward (if not COI)
  manip_data <- raw_ncbi %>%
    rename(marker = gene, locality = country_location)
}

manip_data <- manip_data %>%
  # combine coordinates info while removing "NA" values
  unite(coordinates, latitude, longitude, sep = ", ", na.rm = TRUE) %>%
  # rename ncbi id
  rename(accession_num = id)

cat("Data manipulation complete:", nrow(manip_data), "sequences processed\n")

# keep only relevant fields (can change this according to needs)
if (target_mark == "COI") {
  manip_data <- manip_data %>%
    select(source,
      species,
      accession_num,
      bold_id,
      sampleid,
      catalognum,
      fieldnum,
      bin_uri,
      locality,
      coordinates,
      marker,
      identification_provided_by,
      sequence)
} else {
  manip_data <- manip_data %>%
    select(source,
      species,
      accession_num,
      locality,
      coordinates,
      marker,
      sequence)
}
#-----------------------------------------# FILTER DATA #-----------------------------------------#

# *CHANGE* Array with the species names to filter for
# (other species may be downloaded under their previous name)
species_list <- c("uarnak", "leoparda", "undulata", "tutul", "australis", "sp.")

cat("Filtering for species containing:", paste(species_list, collapse = ", "), "\n")

if (target_mark == "COI") {
  manip_data <- manip_data %>%
    # remove species that are not in the list
    filter(marker %in% c("COI", "COI-5P"),
      str_detect(species, paste(species_list, collapse = "|"))) %>%
    # Group by the columns you want to check for duplicates
    group_by(accession_num, bold_id) %>%
    filter(row_number() == 1) %>%  # Keeps only the first occurrence
    ungroup()  # Remove the grouping
} else {
  manip_data <- manip_data %>%
    # remove species that are not in the list
    filter(str_detect(species, paste(species_list, collapse = "|")))
}

cat("After filtering:", nrow(manip_data), "sequences remain\n")

# Check that we have data after filtering
if (nrow(manip_data) == 0) {
  stop("No sequences remain after filtering. Check your species_list and marker specification.")
}

# OPTIONAL: Filter sequences by length
# Uncomment the following lines to remove sequences shorter than a threshold
# # Remove dashes from sequences
# manip_data <- manip_data %>%
#   mutate(sequence = gsub("-", "", sequence))
#
# # Filter sequences that are at least 550 bases long (or your desired threshold)
# manip_data <- manip_data %>%
#   filter(nchar(sequence) >= 550)
# cat("After length filtering:", nrow(manip_data), "sequences remain\n")

#-----------------------------------------# WRITE DATA #-----------------------------------------#

# set the fields
final_data <- refdb_set_fields(manip_data,
                        taxonomy = c(species = "species"),
                        sequence = "sequence",
                        marker = "marker")

# *CHANGE* Add dataset_id column with custom prefix (e.g., "Him3" for Himantura dataset 3)
final_data <- final_data %>%
  mutate(dataset_id = paste("Him3", sprintf("%03d", row_number()), sep = ".")) %>%
  select(dataset_id, everything())

# create separate dataframe containing only the dataset_ids and sequences
seq_data <- select(final_data, dataset_id, sequence)

# *CHANGE* Specify output file paths (relative to working directory)
output_seq_file <- "data/Him_nd2_dataset.fasta"
output_file <- "data/Him_nd2_metadata.csv"

# Check that output directory exists
output_dir <- dirname(output_seq_file)
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat("Created output directory:", output_dir, "\n")
}

# Convert dataframe to fasta file and export
write_fasta(seq_data, filename = output_seq_file)

# Output the sequence information to a .csv file
write.csv(final_data, file = output_file, row.names = FALSE)

# Print a message indicating successful completion
cat("\n=== Data extraction complete ===\n")
cat("Total sequences:", nrow(final_data), "\n")
cat("Sequences saved to:", output_seq_file, "\n")
cat("Metadata saved to:", output_file, "\n")

#---------------------------------------------# END #---------------------------------------------#