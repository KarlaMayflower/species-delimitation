# Species Delimitation Pipeline

A comprehensive R-based pipeline for molecular species delimitation using multiple genetic markers and delimitation methods. This pipeline was developed for analyzing stingray (*Himantura* spp.) genetic data but can be adapted for any taxonomic group.

## Overview

This pipeline implements a complete workflow from data extraction to specimen assignment, incorporating:
- **Multiple genetic markers**: COI, cytb, NADH dehydrogenase subunit 2 (nd2)
- **Multiple delimitation methods**: ABGD, ASAP, mPTP, bPTP, GMYC
- **Genetic distance analysis**: Pre- and post-delimitation comparisons
- **Haplotype network generation**: Population-level analysis
- **Specimen assignment**: Multiple validation methods (BCMA, BP, FZ, FZKMER)

## Table of Contents

- [Requirements](#requirements)
- [Installation](#installation)
- [Pipeline Workflow](#pipeline-workflow)
- [Script Descriptions](#script-descriptions)
- [Usage Instructions](#usage-instructions)
- [File Naming Conventions](#file-naming-conventions)
- [Customization](#customization)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)

## Requirements

### R Packages

The following R packages are required:

**Data extraction and manipulation:**
- `refdb` - Reference database management
- `bold` - BOLD Systems API access
- `tidyverse` - Data manipulation
- `dplyr` - Data transformation
- `data.table` - Fast data handling
- `bioseq` - Biological sequence manipulation

**Phylogenetic and genetic analysis:**
- `ape` - Phylogenetic analysis
- `phangorn` - Phylogenetic reconstruction
- `adegenet` - Population genetics
- `pegas` - Population genetics and phylogenetics
- `haplotypes` - Haplotype identification

**Species delimitation:**
- `splits` - GMYC implementation
- `spider` - Species identification
- `BarcodingR` - DNA barcoding methods

**Visualization:**
- `ggplot2` - Plotting
- `svglite` - SVG graphics
- `ggtree` - Phylogenetic tree visualization (optional)

**Utilities:**
- `stringr` - String manipulation
- `paran` - Parallel analysis

### External Software

The following external tools are required for the complete pipeline:

- **ABGD** - Automatic Barcode Gap Discovery
- **ASAP** - Assemble Species by Automatic Partitioning
- **IQ-TREE** - Maximum likelihood phylogenetic inference
- **BEAST2** - Bayesian phylogenetic analysis (for GMYC)
- **mPTP** - Multi-rate Poisson Tree Processes
- **bPTP** - Bayesian Poisson Tree Processes
- **PopART** or **FastHaN** - Haplotype network visualization (optional)

### System Dependencies

For Ubuntu/Debian systems, install the following:

```bash
sudo apt install -y pkg-config libcurl4-openssl-dev libssl-dev \
  libfontconfig1-dev libxml2-dev gdal-bin libgdal-dev \
  libharfbuzz-dev libfribidi-dev libgsl0-dev flex bison
```

See [rrr_trouble.sh](scripts/rrr_trouble.sh) for detailed dependency installation instructions.

## Installation

### 1. Install System Dependencies

```bash
# Ubuntu/Debian
sudo apt install -y pkg-config libcurl4-openssl-dev libssl-dev \
  libfontconfig1-dev libxml2-dev gdal-bin libgdal-dev \
  libharfbuzz-dev libfribidi-dev
```

### 2. Install R Packages

Open R and run:

```r
# Install packages from CRAN
packages <- c("tidyverse", "dplyr", "data.table", "ape", "phangorn",
              "adegenet", "pegas", "spider", "ggplot2", "svglite",
              "stringr", "paran", "bioseq")

install.packages(packages)

# Install packages from GitHub
install.packages("remotes")
remotes::install_github("ropensci/bold")
remotes::install_github("fkeck/refdb")

# Install from Bioconductor
if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install("haplotypes")

# Install from R-Forge
install.packages("splits", repos = "http://R-Forge.R-project.org")

# Install BarcodingR (if available)
# Check CRAN or contact package maintainer
install.packages("BarcodingR")
```

### 3. Download External Software

Follow installation instructions in [pipeline.md](pipeline.md) for:
- ABGD, ASAP, IQ-TREE, BEAST2, mPTP, bPTP

## Pipeline Workflow

```
┌─────────────────────────────────────────────────────────────────┐
│                    PHASE 1: DATA PREPARATION                     │
└─────────────────────────────────────────────────────────────────┘

1. data_extraction_GB_BOLD.R
   ↓ Downloads sequences from NCBI/BOLD

2. Manual data cleaning in Geneious (alignment, quality control)
   ↓

3. naming_convention.R (mode = "nexus")
   ↓ Standardizes sequence names and creates combined metadata

4. genetic_data_analysis.R (pre-delimitation)
   ↓ Calculates genetic distances and barcoding gaps

5. haplotypes_stats.R
   ↓ Generates haplotypes and diversity statistics

┌─────────────────────────────────────────────────────────────────┐
│                 PHASE 2: SPECIES DELIMITATION                    │
└─────────────────────────────────────────────────────────────────┘

6. External delimitation methods:
   - ABGD (command line)
   - ASAP (command line)
   - IQ-TREE → mPTP/bPTP
   - BEAST → TreeAnnotator → delim_GMYC.R
   ↓ Multiple methods produce MOTU assignments

7. Manual consensus determination
   ↓ Compare results, establish consensus MOTUs

┌─────────────────────────────────────────────────────────────────┐
│              PHASE 3: POST-DELIMITATION ANALYSIS                 │
└─────────────────────────────────────────────────────────────────┘

8. naming_convention.R (mode = "motu")
   ↓ Adds MOTU assignments to sequence names

9. genetic_data_analysis.R (post-delimitation)
   ↓ Recalculates distances with MOTU groupings

10. specimen_assignment.R
    ↓ Validates MOTU assignments using multiple methods
```

## Script Descriptions

### Core R Scripts

#### 1. data_extraction_GB_BOLD.R
**Purpose:** Downloads and pools sequence data from online databases

**Input:**
- NCBI GenBank (via API)
- BOLD Systems (via API, COI only)

**Output:**
- `Him_nd2_dataset.fasta` - FASTA file with sequences
- `Him_nd2_metadata.csv` - Metadata including accessions, localities, etc.

**Customization points:**
- `target_mark` - Specify marker (COI, nd2, cytb)
- Query strings for NCBI/BOLD
- Species list for filtering
- Dataset ID prefix (e.g., "Him3")

---

#### 2. naming_convention.R
**Purpose:** Standardizes sequence naming conventions (combined script with two modes)

**Mode 1: "nexus" (Pre-delimitation)**
- Combines metadata from multiple markers
- Creates standardized names: `genus_species_datasetID`
- Exports FASTA and PHYLIP formats

**Mode 2: "motu" (Post-delimitation)**
- Adds MOTU assignments to sequence names
- Creates names: `genus_species_datasetID_MOTU##`
- Exports FASTA and NEXUS formats

**Input:**
- Metadata CSV files for each marker
- FASTA alignment files
- (MOTU mode) Consensus MOTU assignments CSV

**Output:**
- Modified FASTA files with standardized names
- Combined metadata CSV
- PHYLIP/NEXUS format files

**Customization points:**
- `mode` - Select "nexus" or "motu"
- Input file paths for different markers
- Output file names

---

#### 3. genetic_data_analysis.R
**Purpose:** Calculates genetic distances and evaluates barcoding gaps

**Run this script twice:**
1. **Pre-delimitation:** Using original species names
2. **Post-delimitation:** Using MOTU assignments

**Analyses performed:**
- Pairwise genetic distances (Kimura-2-parameter)
- Maximum intraspecific distances
- Nearest non-conspecific distances
- Inter- and intraspecific distance matrices
- Barcoding gap plots

**Input:**
- FASTA file with named sequences

**Output:**
- `genDist_per_[pre/post].csv` - Per-specimen distances
- `max_dist_matrix_[pre/post].csv` - Maximum distance matrix
- `min_dist_matrix_[pre/post].csv` - Minimum distance matrix
- `intraspecies_dist_[pre/post].csv` - Intraspecific distances
- `intra_inter_dist_matrix_[pre/post].svg` - Distance matrix heatmap
- `barGap_plot_[pre/post].svg` - Barcoding gap visualization

**Customization points:**
- Input file path
- Output directory
- Output prefix (pre/post)

---

#### 4. haplotypes_stats.R
**Purpose:** Generates haplotypes and calculates diversity statistics

**Analyses performed:**
- Haplotype identification using simple indel coding (SIC)
- Haplotype diversity (h)
- Nucleotide diversity (π)
- Haplotype frequency distribution

**Input:**
- Aligned FASTA file

**Output:**
- `Him_nd2_out_haplotypes.csv` - Haplotype assignments
- `Him_nd2_out_stats_total.csv` - Diversity statistics
- `Him_nd2_out_haplotypes.fasta` - Haplotype sequences
- (Optional) NEXUS and PHYLIP formats

**Customization points:**
- Input file path
- Haplotype prefix (e.g., "H3")
- Output directory

---

#### 5. delim_GMYC.R
**Purpose:** Performs GMYC (Generalized Mixed Yule Coalescent) species delimitation

**Prerequisites:**
- Ultrametric tree from BEAST/TreeAnnotator (see [pipeline.md](pipeline.md))

**Analyses performed:**
- Single-threshold GMYC method
- Statistical significance testing
- MOTU assignment for each sequence

**Input:**
- Ultrametric tree file (NEXUS format from TreeAnnotator)

**Output:**
- `Him_nd2_gmyc.out.csv` - GMYC species assignments

**Customization points:**
- Tree file path
- Output file path

---

#### 6. specimen_assignment.R
**Purpose:** Assigns specimens/haplotypes to MOTUs using multiple methods

**Methods implemented:**
- **BCMA** (Best Close Match Analysis) - Threshold-based assignment
- **BP** (Bayesian Posterior) - Probabilistic assignment
- **FZ** (Fuzzy Identification) - Fuzzy logic assignment
- **FZKMER** (Fuzzy K-mer) - K-mer based assignment

**Input:**
- FASTA file with MOTU-assigned sequences
- Reference FASTA with one representative per MOTU
- Haplotype FASTA to be assigned

**Output:**
- `bcma_results.csv` - BCMA assignments
- `bp_results.csv` - BP assignments
- `fz_results.csv` - FZ assignments
- `fzkmer_results.csv` - FZKMER assignments
- Sensitivity/specificity plot (displayed)

**Customization points:**
- Input file paths
- BCMA threshold (default: 0.011)
- Output directory

---

### Supporting Files

#### pipeline.md
Detailed step-by-step instructions for the complete pipeline, including:
- External software installation
- Command-line tool usage
- BEAST configuration
- Haplotype network generation

#### rrr_trouble.sh
System dependency installation guide for troubleshooting R package installation issues.

---

## Usage Instructions

### Quick Start

1. **Set your working directory** in each script:
   ```r
   setwd("/path/to/your/project")
   ```

2. **Run scripts in order:**

   ```r
   # Phase 1: Data Preparation
   source("scripts/data_extraction_GB_BOLD.R")
   # Manual cleaning in Geneious
   source("scripts/naming_convention.R")  # mode = "nexus"
   source("scripts/genetic_data_analysis.R")  # pre-delimitation
   source("scripts/haplotypes_stats.R")

   # Phase 2: Species Delimitation
   # Run external tools (see pipeline.md)
   source("scripts/delim_GMYC.R")
   # Determine consensus MOTUs manually

   # Phase 3: Post-Delimitation
   source("scripts/naming_convention.R")  # mode = "motu"
   source("scripts/genetic_data_analysis.R")  # post-delimitation
   source("scripts/specimen_assignment.R")
   ```

### Detailed Workflow

#### Step 1: Data Extraction

```r
# Edit script to specify:
# - target_mark (COI, nd2, or cytb)
# - NCBI query string
# - Species list for filtering
# - Output file names

source("scripts/data_extraction_GB_BOLD.R")
```

**Expected output:** Raw sequences and metadata in `data/` folder

---

#### Step 2: Manual Data Cleaning

Use Geneious (or similar software) to:
- Align sequences using MAFFT or MUSCLE
- Remove poor quality sequences
- Trim alignment ends
- Check for stop codons (protein-coding genes)
- Export cleaned alignment as FASTA

Save cleaned files as `Him_[marker]_comb.fasta`

---

#### Step 3: Standardize Naming

```r
# Edit script to set mode = "nexus"
# Verify input file paths

source("scripts/naming_convention.R")
```

**Expected output:**
- Combined metadata CSV
- Standardized FASTA files
- PHYLIP format files

---

#### Step 4: Pre-Delimitation Analysis

```r
# Edit script to specify:
# - Input file (pre-delimitation)
# - Output prefix = "pre"

source("scripts/genetic_data_analysis.R")
source("scripts/haplotypes_stats.R")
```

**Expected output:**
- Genetic distance matrices
- Barcoding gap plots
- Haplotype assignments
- Diversity statistics

---

#### Step 5: Species Delimitation

Follow instructions in [pipeline.md](pipeline.md) to run:
- ABGD (distance-based)
- ASAP (distance-based)
- IQ-TREE (ML tree construction)
- mPTP and bPTP (tree-based)
- BEAST → TreeAnnotator (ultrametric tree)
- GMYC (tree-based)

```r
source("scripts/delim_GMYC.R")
```

---

#### Step 6: Consensus MOTUs

Compare results from different methods:
1. Create a spreadsheet with all delimitation results
2. Identify MOTUs supported by ≥2 methods
3. Create consensus column in CSV file
4. Save as `Him_[marker]_motus.csv`

**Required columns:**
- `dataset_id` - Matches FASTA sequence names
- `species` - Original species name
- `consensus` - Consensus MOTU number (e.g., 1, 2, 3...)

---

#### Step 7: Post-Delimitation Analysis

```r
# Edit naming_convention.R to set mode = "motu"
source("scripts/naming_convention.R")

# Edit genetic_data_analysis.R to:
# - Use MOTU-labeled FASTA
# - Set output prefix = "post"
source("scripts/genetic_data_analysis.R")
```

**Expected output:**
- Sequences with MOTU labels
- Post-delimitation distance matrices
- Updated barcoding gap plots

---

#### Step 8: Specimen Assignment

Create a reference file with one representative sequence per MOTU:
1. Open haplotype FASTA in Geneious
2. Select most representative haplotype for each MOTU
3. Export as `Him_[marker]_motu_ref.fasta`

```r
source("scripts/specimen_assignment.R")
```

**Expected output:**
- Assignment results from 4 methods
- Sensitivity/specificity optimization plot

---

## File Naming Conventions

### Input Files

- `Him_[marker]_dataset.fasta` - Raw sequences from databases
- `Him_[marker]_metadata.csv` - Sequence metadata
- `Him_[marker]_comb.fasta` - Cleaned and aligned sequences
- `Him_[marker]_motus.csv` - Consensus MOTU assignments

### Output Files

- `Him_[marker]_comb.fsname.fasta` - Standardized names (pre-delimitation)
- `Him_[marker]_motus.fsname.fasta` - With MOTU labels (post-delimitation)
- `Him_[marker]_out_haplotypes.fasta` - Haplotype sequences
- `Him_[marker]_motu_ref.fasta` - Reference sequences (1 per MOTU)

### Naming Pattern

Sequence names follow this pattern:
- **Pre-delimitation:** `genus_species_datasetID`
  - Example: `Him_uarnak_Him3.001`

- **Post-delimitation:** `genus_species_datasetID_MOTU##`
  - Example: `Him_uarnak_Him3.001_MOTU01`

### Directory Structure

```
project/
├── data/                       # Input/output data files
│   ├── Him_nd2_dataset.fasta
│   ├── Him_nd2_metadata.csv
│   ├── Him_nd2_comb.fasta
│   └── Him_nd2_motus.csv
├── nd2/                        # Marker-specific outputs
│   ├── abgd.out/              # ABGD results
│   ├── asap.out/              # ASAP results
│   ├── iqtree.out/            # IQ-TREE results
│   ├── mptp.out/              # mPTP results
│   ├── bptp.out/              # bPTP results
│   ├── gmyc.out/              # GMYC results
│   │   └── beast.out/         # BEAST/TreeAnnotator files
│   ├── gen_dist/              # Genetic distance analysis
│   ├── haplo_stats/           # Haplotype statistics
│   └── spec_assign/           # Specimen assignment results
├── cytb/                       # Similar structure for cytb
├── coi/                        # Similar structure for COI
└── scripts/                    # R scripts
    ├── data_extraction_GB_BOLD.R
    ├── naming_convention.R
    ├── genetic_data_analysis.R
    ├── haplotypes_stats.R
    ├── delim_GMYC.R
    └── specimen_assignment.R
```

## Customization

### For Different Taxonomic Groups

1. **Modify genus abbreviation:**
   - In `naming_convention.R`, the `transform_species()` function uses the first 3 letters of the genus
   - Adjust if needed for clarity

2. **Adjust genetic distance thresholds:**
   - In `specimen_assignment.R`, modify BCMA threshold (default: 0.011)
   - Based on your group's typical intra/interspecific divergence

3. **Change barcoding gap plot limits:**
   - In `genetic_data_analysis.R`, adjust `xlim()` and `ylim()` values
   - Based on your data distribution

### For Different Markers

1. **Update marker names:**
   - Modify `target_mark` variable in scripts
   - Adjust NCBI query strings accordingly

2. **Adjust file paths:**
   - All input/output paths are marked with `# *CHANGE*`
   - Update directory names (e.g., "nd2" → "16S")

### Color Schemes

Plots use colorblind-friendly palettes:
- Distance matrices: powder blue for intraspecific
- Barcoding gaps: orange (#d55e00)
- Sensitivity/specificity: blue (#0072B2) / orange (#D55E00)

Modify in the ggplot2 `scale_*` or base R `col=` parameters.

## Troubleshooting

### Common Issues

#### 1. Package Installation Failures

**Problem:** R packages fail to install due to missing system libraries

**Solution:**
```bash
# Run the dependency installer
bash scripts/rrr_trouble.sh

# Or install specific dependencies
sudo apt install libcurl4-openssl-dev libssl-dev
```

See [rrr_trouble.sh](scripts/rrr_trouble.sh) for complete list.

---

#### 2. NCBI/BOLD Download Failures

**Problem:** `data_extraction_GB_BOLD.R` fails to download sequences

**Solutions:**
- Check internet connection
- Verify API access (NCBI/BOLD may be temporarily down)
- Try running at a different time
- Check query string formatting

---

#### 3. Sequence Name Extraction Errors

**Problem:** Warning: "Some species names could not be extracted"

**Solutions:**
- Verify sequence names follow the expected pattern
- Check that MOTU labels are formatted correctly (e.g., MOTU01, MOTU02)
- Adjust regex patterns in `genetic_data_analysis.R` or `specimen_assignment.R`

---

#### 4. Tree Not Ultrametric

**Problem:** `delim_GMYC.R` fails with "Tree is not ultrametric"

**Solutions:**
- Verify BEAST was run with a clock model (strict or relaxed)
- Check TreeAnnotator settings
- Ensure correct tree file was selected
- Try re-running TreeAnnotator with different burnin

---

#### 5. File Not Found Errors

**Problem:** Scripts can't find input files

**Solutions:**
- Verify working directory is set correctly (`getwd()`)
- Check file paths are relative to working directory
- Ensure files exist at specified locations
- Check for typos in file names

---

#### 6. Memory Issues with Large Datasets

**Problem:** R runs out of memory during distance calculations

**Solutions:**
- Increase R memory limit: `memory.limit(size = 16000)` (Windows)
- Use `gc()` to free up memory between steps
- Consider analyzing markers separately
- Use a machine with more RAM

---

## Citation

If you use this pipeline in your research, please cite:

**For the pipeline methodology:**
- This repository: [Your DOI/URL when published]

**For individual methods, cite the original papers:**

- **ABGD:** Puillandre et al. (2012) Mol. Ecol. 21: 1864-1877
- **ASAP:** Puillandre et al. (2021) Methods Ecol. Evol. 12: 2766-2777
- **mPTP/bPTP:** Kapli et al. (2017) Bioinformatics 33: 1578-1580
- **GMYC:** Pons et al. (2006) Syst. Biol. 55: 595-609
- **IQ-TREE:** Nguyen et al. (2015) Mol. Biol. Evol. 32: 268-274
- **BEAST:** Bouckaert et al. (2019) PLoS Comput. Biol. 15: e1006650
- **Spider:** Brown et al. (2012) Mol. Ecol. Res. 12: 186-192
- **BarcodingR methods:** Zhang et al. (2012) Mol. Ecol. Res. 12: 832-841; Delrieu-Trottin et al. (2020)

## License

This pipeline is provided for academic and research use. Please cite appropriately if used in publications.

## Contact

For questions, issues, or suggestions:
- Open an issue on GitHub
- Contact: [Your contact information]

## Acknowledgments

This pipeline was developed for molecular species delimitation of stingray species but is broadly applicable to other taxonomic groups. We thank the developers of all software packages and tools integrated into this workflow.

---

**Last updated:** 2025
