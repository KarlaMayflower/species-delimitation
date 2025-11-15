#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("ape", "paran")
installed_packages <- rownames(installed.packages())
sapply(packages, function(pkg) {
  if (!pkg %in% installed_packages) install.packages(pkg)
})

# Install splits package from R-Forge if not already installed
if (!require("splits", quietly = TRUE)) {
  cat("Installing 'splits' package from R-Forge...\n")
  install.packages("splits", repos = "http://R-Forge.R-project.org")
}

# Load the libraries
lapply(packages, library, character.only = TRUE)
library(splits)

# OPTIONAL: Load ggtree for tree visualization
# Uncomment the following line if you want to visualize trees
# library(ggtree)

#------------------------------------# SET WORKING DIRECTORY #------------------------------------#

# *CHANGE* Set this to your project root directory
setwd("/media/karla/stash/sharkray_lab/project/bash_rrr/test")
cat("Working directory set to:", getwd(), "\n\n")

#-----------------------------------------# IMPORT DATA #-----------------------------------------#

cat("=== GMYC Species Delimitation ===\n")

# *CHANGE* Read tree file (ultrametric tree from BEAST/TreeAnnotator)
tree_file <- "nd2/gmyc.out/beast.out/Him_nd2_treeannotator.out.trees"

if (!file.exists(tree_file)) {
  stop("Tree file not found: ", tree_file,
       "\n  Make sure you have run BEAST and TreeAnnotator to generate an ultrametric tree.")
}

cat("Reading tree from:", tree_file, "\n")
ultra_tree <- read.nexus(tree_file)

# Validate that tree is ultrametric
cat("Checking if tree is ultrametric...\n")
is_ultrametric <- is.ultrametric(ultra_tree)

if (!is_ultrametric) {
  stop("Tree is not ultrametric. GMYC requires an ultrametric tree.\n",
       "  Please check your BEAST/TreeAnnotator output.\n",
       "  Common causes:\n",
       "    - Tree was not generated with a clock model\n",
       "    - TreeAnnotator settings were incorrect\n",
       "    - Wrong tree file was selected")
} else {
  cat("  - Tree is ultrametric: OK\n")
}

#-------------------------------------------# RUN GMYC #-------------------------------------------#

cat("\nRunning GMYC analysis (single-threshold method)...\n")

# Run GMYC in its single-threshold version
gmyc_run <- tryCatch({
  gmyc(ultra_tree, method = "single", quiet = TRUE)
}, error = function(e) {
  stop("GMYC analysis failed.\n  Error: ", e$message)
})

# Get summary of results
gmyc_run_sum <- summary(gmyc_run)

# Display summary information
cat("\nGMYC Results:\n")
cat("  - Number of ML clusters:", gmyc_run_sum$n.clust, "\n")
cat("  - Number of ML entities:", gmyc_run_sum$n.ent, "\n")
cat("  - Threshold time:", round(gmyc_run_sum$threshold, 4), "\n")
cat("  - Likelihood ratio:", round(gmyc_run_sum$likelihood.ratio, 4), "\n")
cat("  - P-value:", gmyc_run_sum$p.value, "\n")

# Check if delimitation was significant
if (!is.null(gmyc_run_sum$p.value) && gmyc_run_sum$p.value < 0.05) {
  cat("  - Delimitation is statistically significant (p < 0.05)\n")
} else {
  warning("Delimitation may not be statistically significant. ",
          "Consider comparing with other methods.")
}

# Save results to dataframe
gmyc_run_species <- spec.list(gmyc_run) # list of defined species

#------------------------------------------# WRITE DATA #------------------------------------------#

cat("\nSaving results...\n")

# *CHANGE* Specify output file path
output_file <- "nd2/gmyc.out/Him_nd2_gmyc.out.csv"

# Check that output directory exists
output_dir <- dirname(output_file)
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat("Created output directory:", output_dir, "\n")
}

# Output CSV with the results
write.csv(gmyc_run_species, file = output_file, row.names = TRUE)
cat("  - Saved GMYC species assignments:", output_file, "\n")

cat("\n=== GMYC analysis complete ===\n")
cat("Total MOTUs delimited:", length(unique(gmyc_run_species$GMYC_spec)), "\n")

#---------------------------------------------# END #---------------------------------------------#
