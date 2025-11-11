#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("BiocManager", "refdb", "tidyverse", "bold", "dplyr", "bioseq")
installed_packages <- rownames(installed.packages())
sapply(packages, function(pkg) {
  if (!pkg %in% installed_packages) install.packages(pkg)
})

# Load the libraries
lapply(packages[-1], library, character.only = TRUE)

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

setwd("/media/karla/stash/sharkray_lab/project/bash_rrr/test") # *CHANGE*
getwd()  # check wd

#------------------------------------# EXTRACT AND POOL DATA #------------------------------------#

# indicate target marker *CHANGE*
target_mark <- "nd2"

# download sequence data from NCBI *CHANGE*
# COI / NADH dehydrogenase subunit 2 / cytb
raw_ncbi <- refdb_import_NCBI("Himantura NADH dehydrogenase subunit 2") #references included - full = TRUE

if (target_mark == "COI") {
  # download sequence data from BOLD
  raw_bold <- bold_seqspec(taxon = "Himantura", marker = "COI-5P", fill = TRUE)

  # merge the two dataframes
  comb_data <- full_join(raw_ncbi, raw_bold, join_by("id" == "genbank_accession"))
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

# array with the species names since other species were also downloaded (under their previous name) *CHANGE/COMMENT OUT*
species_list <- c("uarnak", "leoparda", "undulata", "tutul", "australis", "sp.")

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

# ## filter sequences by length *CHANGE/COMMENT OUT*
# # Remove dashes from sequences
# manip_data <- manip_data %>%
#   mutate(sequence = gsub("-", "", sequence))
# 
# # Filter sequences that are at least 550 bases long (or your desired threshold)
# manip_data <- manip_data %>%
#   filter(nchar(sequence) >= 550)

#-----------------------------------------# WRITE DATA #-----------------------------------------#

# set the fields
final_data <- refdb_set_fields(manip_data,
                        taxonomy = c(species = "species"),
                        sequence = "sequence",
                        marker = "marker")

# add dataset_id column *CHANGE*
final_data <- final_data %>%
  mutate(dataset_id = paste("Him3", sprintf("%03d", row_number()), sep = ".")) %>%
  select(dataset_id, everything())

# create separate dataframe containing only the dataset_ids and sequences
seq_data <- select(final_data, dataset_id, sequence)

##convert dataframe to fasta file and export *CHANGE*
output_seq_file <- "data/Him_nd2_dataset.fasta"
write_fasta(seq_data, filename = output_seq_file)

# Output the sequence information to a .csv file genus specific *CHANGE*
output_file <- "data/Him_nd2_metadata.csv"
write.csv(final_data, file = output_file, row.names = FALSE)

# Print a message indicating successful completion
cat("Sequences extracted and saved to", output_seq_file, "\n",
    "Sequence information extracted and saved to", output_file, "\n")

#---------------------------------------------# END #---------------------------------------------#