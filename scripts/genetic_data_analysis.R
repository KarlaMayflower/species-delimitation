#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("adegenet", "ape", "spider", "ggplot2", "dplyr", "svglite")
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

# *CHANGE* Import fasta file, stored as matrix class DNAbin
# Use "motus.fsname.fasta" for post-delimitation analysis
# Use regular ".fsname.fasta" for pre-delimitation analysis
seq_data_filepath <- "data/Him_cytb_motus.fsname.fasta"

cat("=== Genetic Distance Analysis ===\n")
cat("Reading sequence data from:", seq_data_filepath, "\n")

# Check file exists
if (!file.exists(seq_data_filepath)) {
  stop("FASTA file not found: ", seq_data_filepath)
}

seq_data <- read.dna(seq_data_filepath, format = "fasta")
cat("  - Sequences loaded:", nrow(seq_data), "\n")

# Extract names
specimen_names <- rownames(seq_data)

# Extract species/MOTU names based on file type
if (grepl("motus.fsname.fasta", seq_data_filepath)) {
  # Post-delimitation: extract MOTU assignments
  species_names <- sub(".*_(MOTU[0-9]+)$", "\\1", specimen_names)
  cat("  - Analysis type: Post-delimitation (MOTUs)\n")
} else {
  # Pre-delimitation: extract species names
  species_names <- sub(".*_([^_]+)_.*", "\\1", specimen_names)
  cat("  - Analysis type: Pre-delimitation (species)\n")
}

# Validate that species names were extracted correctly
if (any(species_names == specimen_names)) {
  warning("Some species names could not be extracted from sequence names. ",
          "Check naming convention.")
}

cat("  - Unique taxa/MOTUs:", length(unique(species_names)), "\n")

#---------------------------# CALCULATE GENETIC DISTANCES INDIVIDUALS #----------------------------#

cat("\nCalculating pairwise genetic distances...\n")
# Calculate pairwise genetic distance using Kimura-2-parameter (K80) model
# and pairwise deletion method for treatment of gaps/missing data
dist_matrix <- dist.dna(seq_data, pairwise.deletion = TRUE, as.matrix = TRUE)

cat("Calculating maximum intraspecific distances...\n")
# Calculate maximum intra-specific distances
max_intra <- maxInDist(dist_matrix, species_names)

cat("Calculating nearest non-conspecific distances...\n")
# Calculate nearest non-conspecific (nearest Neighbour distance)
nearN <- nonConDist(dist_matrix, species_names)

# Find the indices of the nearest neighbours
nearest_neighbour_index <- apply(dist_matrix, 1, function(x) {
  nearest <- which.min(x + diag(Inf, nrow(dist_matrix)))
  return(nearest)
})

# Get the names of the nearest neighbours
nearest_neighbour_names <- specimen_names[nearest_neighbour_index]

# Distances as percentages
nearN_per <- nearN * 100
max_intra_per <- max_intra * 100

#-----------------------------# CALCULATE GENETIC DISTANCES SPECIES #------------------------------#

cat("\nCalculating inter- and intraspecific distances...\n")

# Initialize a matrix to store the average genetic distances between species
species_list <- sort(unique(species_names)) # sort the species names alphabetically
num_species <- length(species_list)
cat("  - Number of taxa/MOTUs:", num_species, "\n")

# Create a square matrix with the correct dimensions
avg_dist_matrix <- matrix(NA, nrow = num_species, ncol = num_species)
min_dist_matrix <- matrix(NA, nrow = num_species, ncol = num_species)
max_dist_matrix <- matrix(NA, nrow = num_species, ncol = num_species)

# Set the row and column names for the matrix
rownames(avg_dist_matrix) <- species_list
colnames(avg_dist_matrix) <- species_list
rownames(min_dist_matrix) <- species_list
colnames(min_dist_matrix) <- species_list
rownames(max_dist_matrix) <- species_list
colnames(max_dist_matrix) <- species_list

# Calculate the average genetic distances between species
for (i in 1:(num_species - 1)) {
  for (j in (i + 1):num_species) {
    species_i <- species_list[i]
    species_j <- species_list[j]
    # Get the indices for the individuals of each species
    indices_i <- which(species_names == species_i)
    indices_j <- which(species_names == species_j)
    # Calculate the inter-species genetic distance (only fill upper triangle)
    intergeneric_distances <- dist_matrix[indices_i, indices_j]
    avg_dist_matrix[i, j] <- mean(intergeneric_distances)
    min_dist_matrix[i, j] <- min(intergeneric_distances)
    max_dist_matrix[i, j] <- max(intergeneric_distances)
  }
}

# Initialize a vector to store the intraspecies genetic distances
avg_intra_distances <- numeric(num_species)
min_intra_distances <- numeric(num_species)
max_intra_distances <- numeric(num_species)

# Calculate the average intraspecies genetic distances
for (i in 1:num_species) {
  species_i <- species_list[i]
  # Get the indices for the individuals of the species
  indices_i <- which(species_names == species_i)
  # Calculate the intraspecies genetic distances
  if (length(indices_i) > 1) {
    intra_distances <- dist_matrix[indices_i, indices_i][upper.tri(
      dist_matrix[indices_i, indices_i], diag = FALSE)]
    avg_intra_distances[i] <- mean(intra_distances)
    min_intra_distances[i] <- min(intra_distances)
    max_intra_distances[i] <- max(intra_distances)
  } else {
    # If only one individual, set as NA
    avg_intra_distances[i] <- NA
    min_intra_distances[i] <- NA
    max_intra_distances[i] <- NA
  }
}

# Check how many taxa have sufficient samples for intraspecific distance calculation
taxa_with_samples <- sum(!is.na(avg_intra_distances))
cat("  - Taxa with >1 sample (for intraspecific distances):", taxa_with_samples, "\n")

# Create a data frame for intraspecies distances (already calculated)
intraspecies_dist_df <- data.frame(
  Species = species_list,
  AvgIntraspeciesDistance = avg_intra_distances,
  MinIntraspeciesDistance = min_intra_distances,
  MaxIntraspeciesDistance = max_intra_distances
)

#--------------------------------# PLOT DISTANCE MATRIX SPECIES #----------------------------------#

cat("\nGenerating distance matrix visualization...\n")

# Prepare the intraspecies data
intraspecies_dist_df_long <- intraspecies_dist_df %>%
  mutate(Species1 = Species, Species2 = Species) %>%
  select(Species1, Species2, AvgIntraspeciesDistance)

# Rename the intraspecies column to match the interspecies data
colnames(intraspecies_dist_df_long)[3] <- "AverageDistance"

# Prepare the interspecies data
dist_df <- as.data.frame(as.table(avg_dist_matrix))
colnames(dist_df) <- c("Species1", "Species2", "AverageDistance")

# Remove NA values from interspecies distances
dist_df <- dist_df[!is.na(dist_df$AverageDistance), ]

# Combine the intraspecies and interspecies data into one data frame
combined_dist_df <- bind_rows(intraspecies_dist_df_long, dist_df)
# convert to percentages
combined_dist_df <- combined_dist_df %>%
  mutate(across(where(is.numeric), ~ . * 100))

# Add a column to indicate intraspecies (diagonal) cells
combined_dist_df$is_intraspecies <- combined_dist_df$Species1 == combined_dist_df$Species2

# Plot the combined distance matrix with different colors for intraspecies cells
combined_dist_plot <- ggplot(combined_dist_df, aes(Species1, Species2)) +
  geom_tile(aes(fill = is_intraspecies), color = "black") +  # Fill based on intraspecies
  scale_fill_manual(values = c("TRUE" = "powderblue", "FALSE" = "white"), guide = "none") +  # Powder blue for intraspecies, white for interspecies
  geom_text(aes(label = sprintf("%.2f", AverageDistance)), size = 5) +  # Display the distances
  scale_y_discrete(limits = rev(levels(factor(combined_dist_df$Species2)))) +
  scale_x_discrete(limits = levels(factor(combined_dist_df$Species1))) +
  labs(title = "Average Genetic Distances (Intra- and Interspecific)",
       x = "", y = "", size = 14) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 14),
    axis.text.y = element_text(size = 14),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.ticks = element_blank()
  )

#-----------------------------------------# BARCODE GAP #------------------------------------------#

cat("Generating barcoding gap plot...\n")

# Make a dataframe with both distances
gen_dist_per_df <- data.frame(nearN_per, max_intra_per, row.names = specimen_names)

# Plot barcoding gap
barGap_plot <- ggplot(gen_dist_per_df, aes(x = max_intra_per, y = nearN_per)) +
  geom_point(size = 2, color = "#d55e00") +
  xlim(0, 16) + ylim(0, 16) +
  labs(x = "Maximum intraspecific distance", y = "Minimum distance to NN") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(size = 12, color = "gray40"),
    axis.text.y = element_text(size = 12, color = "gray40"),
    axis.title.x = element_text(size = 14, color = "gray40"),
    axis.title.y = element_text(size = 14, color = "gray40"),
    panel.grid.major = element_line(color = "lightblue", size = 0.5),
    panel.grid.minor = element_line(color = "lightblue", size = 0.25),
    panel.background = element_rect(fill = "white", color = NA),
    panel.border = element_blank(),
    axis.line = element_line(color = "gray40")
  )

#------------------------------------# COMBINE AND WRITE DATA #------------------------------------#

cat("\nSaving results...\n")

# Add nearest neighbour names to the existing dataframe
gen_dist_per_df$nearest_neighbour <- nearest_neighbour_names

# *CHANGE* Specify output directory and file prefix
# Use "pre" or "post" to indicate pre- or post-delimitation analysis
output_dir <- "cytb/gen_dist"
output_prefix <- "post"  # or "pre"

# Check that output directory exists
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat("Created output directory:", output_dir, "\n")
}

# Export as CSV
csv_file <- file.path(output_dir, paste0("genDist_per_", output_prefix, ".csv"))
write.csv(gen_dist_per_df, csv_file)
cat("  - Saved:", csv_file, "\n")

# Export max and min distances as CSV
max_file <- file.path(output_dir, paste0("max_dist_matrix_", output_prefix, ".csv"))
write.csv(max_dist_matrix, max_file)
cat("  - Saved:", max_file, "\n")

min_file <- file.path(output_dir, paste0("min_dist_matrix_", output_prefix, ".csv"))
write.csv(min_dist_matrix, min_file)
cat("  - Saved:", min_file, "\n")

intra_file <- file.path(output_dir,
                        paste0("intraspecies_dist_", output_prefix, ".csv"))
write.csv(intraspecies_dist_df, intra_file)
cat("  - Saved:", intra_file, "\n")

# Save the combined plot as a SVG file
plot_file <- file.path(output_dir,
                       paste0("intra_inter_dist_matrix_", output_prefix, ".svg"))
ggsave(filename = plot_file, plot = combined_dist_plot,
       width = 8, height = 6, dpi = 300, device = "svg")
cat("  - Saved:", plot_file, "\n")

# Save the barcode gap plot as a SVG file
bargap_file <- file.path(output_dir, paste0("barGap_plot_", output_prefix, ".svg"))
ggsave(filename = bargap_file, plot = barGap_plot,
       width = 6, height = 6, dpi = 300, device = "svg")
cat("  - Saved:", bargap_file, "\n")

cat("\n=== Genetic distance analysis complete ===\n")

#---------------------------------------------# END #---------------------------------------------#