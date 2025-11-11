# install packages
install.packages("data.table")
install.packages("ape")
# install.packages("phangorn")

# load packages
library(data.table)
library(ape)
# library(phangorn)

# function to create fsname in CSV data
create_fsname <- function(xfile) {
    df_name <- deparse(substitute(xfile))
    xfile$species_name <- gsub("Himantura ", "Him_", xfile$species_name)  # modify species_name
    if (grepl("_own", df_name) == TRUE) {
        xfile$dataset_id <- gsub("_", "", xfile$dataset_id)  # remove underscore
    } else {
        xfile$dataset_id <- gsub("_", ".", xfile$dataset_id)  # replace underscore with dot 
    }
    xfile$fsname <- paste(xfile$species_name, xfile$dataset_id, sep = "_")  # create new column with dataset_id and species
    return(xfile)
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

# set working directory
setwd("/media/karla/stash/project/analysis/species_delimitation/bash_rrr/data")  # set working directory
getwd()  # check wd

# read files
csv_filepath_cytb <- "himantura_cytb.csv"
csv_data_cytb <- fread(csv_filepath_cytb, header = TRUE, sep = ",")  # read CSV file using data.table library
csv_filepath_nd2 <- "himantura_nd2.csv"
csv_data_nd2 <- fread(csv_filepath_nd2, header = TRUE, sep = ",")  # read CSV file using data.table library
csv_filepath_own <- "himantura_own.csv"
csv_data_own <- fread(csv_filepath_own, header = TRUE, sep = ",")  # read CSV file using data.table library

fasta_filepath_cytb <- "Him_comb_cytb_out.fasta"
sequences_cytb <- read.dna(fasta_filepath_cytb, format = "fasta")  # read FASTA file using ape library
fasta_filepath_nd2 <- "Him_comb_nd2_out.fasta"
sequences_nd2 <- read.dna(fasta_filepath_nd2, format = "fasta", as.character = TRUE)  # read FASTA file using ape library
fasta_filepath_concat <- "Him_concat_out.fasta"
sequences_concat <- read.dna(fasta_filepath_concat, format = "fasta", as.character = TRUE)  # read FASTA file using ape library

class(sequences_cytb)
#View(sequences_nd2)

# create combined marker csv data frame for cytb and nd2
csv_data <- rbind(csv_data_cytb, csv_data_nd2, csv_data_own, fill = TRUE)

# create names for sequences in the CSV file by combining species_name and dataset_id
csv_data <- csv_data %>%
  mutate(fsname = paste(species, dataset_id, sep = "_"))

# save the modified CSV file
fwrite(csv_data, file = "himantura_all.fsname.csv")

# replace names in the FASTA file
mod_seq_cytb <- replace_fasta_names(sequences_cytb, csv_data) # replace sequences' names with new ones
# View(mod_seq_cytb)
mod_seq_nd2 <- replace_fasta_names(sequences_nd2, csv_data) # replace sequences' names with new ones
# View(mod_seq_nd2)
mod_seq_concat <- replace_fasta_names(sequences_concat, csv_data) # replace sequences' names with new ones
# View(mod_seq_concat)

# Write the modified FASTA file
write.dna(mod_seq_cytb, file = gsub(".fasta", ".fsname.fasta", fasta_filepath_cytb), format = "fasta")
write.dna(mod_seq_nd2, file = gsub(".fasta", ".fsname.fasta", fasta_filepath_nd2), format = "fasta")
write.dna(mod_seq_concat, file = gsub(".fasta", ".fsname.fasta", fasta_filepath_concat), format = "fasta")

# Convert DNAbin to phyDat
# phyDat_sequences_cytb <- as.phyDat(mod_seq_cytb)
# phyDat_sequences_nd2 <- as.phyDat(mod_seq_nd2)

# write modified sequences to PHYLIP format
# phylip_filepath_cytb <- gsub(".fasta", ".mod.phy", fasta_filepath_cytb)
# write.phyDat(phyDat_sequences_cytb, file = phylip_filepath_cytb, format = "phylip")
# phylip_filepath_nd2 <- gsub(".fasta", ".mod.phy", fasta_filepath_nd2)
# write.phyDat(phyDat_sequences_nd2, file = phylip_filepath_nd2, format = "phylip")

#---------------------------------------------------------------------------

##haplotype generator

if(!require('haplotypes')) {
  install.packages('haplotypes') # if not installed
  library('haplotypes') # load package
}

setwd("/media/karla/stash/project/analysis/species_delimitation/bash_rrr/")
getwd()

#convert to from DNAbin to DNA object from haplotypes package
DNA_seq_concat <- as.dna(mod_seq_concat)
class(DNA_seq_concat)

#generate haplotype data; "sic" - treat gaps as missing characters and coding them separately following the simple indel coding method.
haploResult <- haplotype(DNA_seq_concat, indels = "sic")

#save results to csv file
haploList_concat <- as.list(haploResult)
capture.output(haploList_concat$haplist, file = "concat/haplotypes.out/Him_concat_out_haplotypes.csv")

#give one sequence for each haplotype - the full sequence - no contants removed
haploList_seq_concat <- as.list(as.dna(haploResult))   # convert to list
class(haploList_seq_concat)

names(haploList_seq_concat) <- paste0("H4.", seq_along(haploList_seq_concat)) # give haplotype sequences names

haplo_DNA_concat <- as.DNAbin(haploList_seq_concat) # convert list to DNAbin
class(haplo_DNA_concat)

#export DNAbin to FASTA file
write.dna(haplo_DNA_concat, file = "concat/haplotypes.out/Him_concat_out_haplotypes.fasta", format = "fasta")

#---------------------------------------------------------------------------

## convert iqtree output to a .nwk file
# set working directory
setwd("/media/karla/stash/project/analysis/species_delimitation/bash_rrr")  # set working directory
getwd()  # check working directory

# convert .treefile outfrom from iqtree2 to .nwk with ape library
treefile_cytb <- read.tree("cytb/iqtree2.out/him_comb_cytb_out_mltree.treefile")
write.tree(treefile_cytb, file = "cytb/iqtree2.out/him_comb_cytb_out_mltree.treefile.nwk")
treefile_nd2 <- read.tree("nd2/iqtree2.out/him_comb_nd2_mltree.treefile")
write.tree(treefile_nd2, file = "nd2/iqtree2.out/him_comb_nd2_mltree.treefile.nwk")

#---------------------------------------------------------------------------
 if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("ggtree")

install_if_missing(c("ape", "dplyr", "ggplot2"))



# Usage example
tree_path <- "path/to/your/treefile"  # Replace with the path to your tree file
p <- plot_compare_tree(tree, motudf)
print(p)


# Load necessary libraries
library(ape)
library(ggtree)
library(dplyr)
library(ggplot2)

plot_compare_tree <- function(tree, motudf, nocons = FALSE, names = TRUE, save = FALSE, save_path = "compare_tree_lines.svg") {
  
  # Optionally remove the 'Consensus' column
  if (nocons) {
    motudf <- motudf %>% select(-Consensus)
  }
  
  # Ensure the tips in the DataFrame match the tree tip labels
  motudf <- motudf %>% filter(Tip %in% tree$tip.label)
  
  # Modify the tree height
  tree <- compute.brlen(tree, method = "Grafen")
  tree$edge.length <- tree$edge.length / max(tree$edge.length) * 2 * ncol(motudf)
  
  # Create base plot
  p <- ggtree(tree) + geom_tiplab(align = TRUE, linesize = 0.5, offset = 0.1)
  
  # Add rectangles for delimitation
  for (col in colnames(motudf)[-1]) {
    group_data <- motudf %>% select(Tip, !!sym(col))
    
    group_data <- group_data %>%
      arrange(match(Tip, tree$tip.label)) %>%
      mutate(group = as.numeric(factor(!!sym(col))))
    
    start_indices <- c(1, which(diff(group_data$group) != 0) + 1)
    end_indices <- c(which(diff(group_data$group) != 0), nrow(group_data))
    
    for (i in seq_along(start_indices)) {
      start <- start_indices[i]
      end <- end_indices[i]
      
      p <- p + geom_rect(
        xmin = 2 * (which(colnames(motudf) == col) - 1),
        xmax = 2 * (which(colnames(motudf) == col) - 1) + 0.5,
        ymin = start - 0.5,
        ymax = end + 0.5,
        fill = ifelse(col == "Nominal", "blue", ifelse(col == "Consensus", "red", "black")),
        alpha = 0.3
      )
    }
  }
  
  # Optionally save the plot
  if (save) {
    ggsave(save_path, plot = p, width = 10, height = 8)
  }
  
  return(p)
}

# Example usage
tree_newick <- "((A:1,B:1):2,(C:1,D:1):2);"
tree <- read.tree(text = tree_newick)

motudf <- data.frame(
  Tip = c("A", "B", "C", "D"),
  Nominal = c("Group1", "Group1", "Group2", "Group2"),
  Consensus = c("Clade1", "Clade1", "Clade2", "Clade2")
)

p <- plot_compare_tree(tree, motudf)
print(p)
