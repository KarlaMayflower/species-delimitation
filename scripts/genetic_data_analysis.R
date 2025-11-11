#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------# # nolint: line_length_linter.

# Install necessary packages if they are not already installed
packages <- c("BiocManager", "adegenet", "ape", "spider", "ggplot2", "dplyr", "svglite")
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

# Import fasta file, stored as matrix class DNAbin *CHANGE*
seq_data_filepath <- "data/Him_cytb_motus.fsname.fasta"
seq_data <- read.dna(seq_data_filepath, format = "fasta")

# Extract names
specimen_names <- rownames(seq_data)
if (grepl("motus.fsname.fasta", seq_data_filepath)) {
  species_names <- sub(".*_(MOTU[0-9]+)$", "\\1", specimen_names)
} else {
  species_names <- sub(".*_([^_]+)_.*", "\\1", specimen_names)
}

#---------------------------# CALCULATE GENETIC DISTANCES INDIVIDUALS #----------------------------#

# Calculate pairwise genetic distance using Kimura-2-parameter (K80) model
# and pairwise deletion method for treatment of gaps/missing data
dist_matrix <- dist.dna(seq_data, pairwise.deletion = TRUE, as.matrix = TRUE)

# Calculate maximum intra-specific distances
max_intra <- maxInDist(dist_matrix, species_names)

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

# Initialize a matrix to store the average genetic distances between species
species_list <- sort(unique(species_names)) # sort the species names alphabetically
num_species <- length(species_list)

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
    intra_distances <- dist_matrix[indices_i, indices_i][upper.tri(dist_matrix[indices_i, indices_i], diag = FALSE)]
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

# Create a data frame for intraspecies distances (already calculated)
intraspecies_dist_df <- data.frame(
  Species = species_list,
  AvgIntraspeciesDistance = avg_intra_distances,
  MinIntraspeciesDistance = min_intra_distances,
  MaxIntraspeciesDistance = max_intra_distances
)

#--------------------------------# PLOT DISTANCE MATRIX SPECIES #----------------------------------#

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

# Add nearest neighbour names to the existing dataframe
gen_dist_per_df$nearest_neighbour <- nearest_neighbour_names

# Export as CSV *CHANGE*
write.csv(gen_dist_per_df, "cytb/gen_dist/genDist_per_post.csv")

# Export max and min distances as CSV *CHANGE*
write.csv(max_dist_matrix, "cytb/gen_dist/max_dist_matrix_post.csv")
write.csv(min_dist_matrix, "cytb/gen_dist/min_dist_matrix_post.csv")
write.csv(intraspecies_dist_df, "cytb/gen_dist/intraspecies_dist_post.csv")

# Save the combined plot as a SVG file *CHANGE*
ggsave(filename = "cytb/gen_dist/intra_inter_dist_matrix_post.svg",
       plot = combined_dist_plot, width = 8, height = 6, dpi = 300, device = "svg")

# Save the plot as a PNG file *CHANGE*
ggsave(filename = "cytb/gen_dist/barGap_plot_post.svg",
       plot = barGap_plot, width = 6, height = 6, dpi = 300, device = "svg")

#---------------------------------------------# END #---------------------------------------------#