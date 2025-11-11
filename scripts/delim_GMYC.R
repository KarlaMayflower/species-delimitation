#----------------------------------# INSTALL AND LOAD PACKAGES #----------------------------------#

# Install necessary packages if they are not already installed
packages <- c("BiocManager", "ape", "paran")
installed_packages <- rownames(installed.packages())
sapply(packages, function(pkg) {
  if (!pkg %in% installed_packages) install.packages(pkg)
})

if (!require("splits", "ggtree")) {
  install.packages("splits", repos="http://R-Forge.R-project.org")
}

# Load the libraries
lapply(packages[-1], library, character.only = TRUE)
# library(ggtree)
library(splits)

#------------------------------------# SET WORKING DIRECTORY #------------------------------------#

setwd("/media/karla/stash/sharkray_lab/project/bash_rrr/test") # *CHANGE*
getwd()  # check wd

#-----------------------------------------# IMPORT DATA #-----------------------------------------#

# read tree file *CHANGE*
ultra_tree <- read.nexus("nd2/gmyc.out/beast.out/Him_nd2_treeannotator.out.trees")
is.ultrametric(ultra_tree)

#-------------------------------------------# RUN GMYC #-------------------------------------------#

# run GMYC in its single-threshold version
gmyc_run <- gmyc(ultra_tree, method = "single", quiet = TRUE)
gmyc_run_sum <- summary(gmyc_run) #summary

# save results to dataframe
gmyc_run_species <- spec.list(gmyc_run) #list of defined species
class(gmyc_run_species)

#------------------------------------------# WRITE DATA #------------------------------------------#

#output csv with the results *CHANGE*
write.csv(gmyc_run_species, file = "nd2/gmyc.out/Him_nd2_gmyc.out.csv")

#---------------------------------------------# END #---------------------------------------------#
