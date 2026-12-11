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
- [Templates vs. worked copies](#templates-vs-worked-copies)
- [Script Descriptions](#script-descriptions)
- [Usage Instructions](#usage-instructions)
- [File Naming Conventions](#file-naming-conventions)
- [Customization](#customization)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)

## Requirements

### R Packages

Not every step needs every package — `refdb`/`bold` are step 1 only,
`splits`/`paran` step 12 only, `BarcodingR` step 17 only. Install details and
CRAN-archive fallbacks are in [Installation step 3](#3-install-r-packages).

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

- **ABGD** - Automatic Barcode Gap Discovery (step 6)
- **ASAP** - Assemble Species by Automatic Partitioning (step 7)
- **IQ-TREE 2** - maximum likelihood phylogenetic inference (step 8)
- **mPTP** - multi-rate Poisson Tree Processes (step 9)
- **bPTP** - Bayesian Poisson Tree Processes (step 10)
- **BEAST2** - Bayesian phylogenetic analysis; ultrametric tree for GMYC (step 11)
- **fastHaN** - haplotype networks; PopART is an alternative (step 16)

Version and install notes are in [section 4 below](#4-external-software).

### System Dependencies

Ubuntu/Debian build libraries for the R packages and for compiling ABGD/ASAP/mPTP
— the `apt` line is in [Installation step 1](#1-install-system-dependencies).
[rrr_trouble.sh](scripts/rrr_trouble.sh) lists which library fixes which package.

## Installation

### 1. Install System Dependencies

```bash
# Ubuntu/Debian
sudo apt install -y pkg-config build-essential \
  libcurl4-openssl-dev libssl-dev libfontconfig1-dev libxml2-dev \
  gdal-bin libgdal-dev libharfbuzz-dev libfribidi-dev \
  libgsl-dev flex bison
```

See [rrr_trouble.sh](scripts/rrr_trouble.sh) for which library fixes which
package.

### 2. Create the R environment

R (and IQ-TREE) run from a [micromamba](https://mamba.readthedocs.io)
environment named `speciesdelim`:

```bash
micromamba create -n speciesdelim -c conda-forge -c bioconda r-base iqtree
micromamba activate speciesdelim
```

### 3. Install R Packages

```r
# CRAN
packages <- c("tidyverse", "dplyr", "data.table", "ape", "phangorn",
              "adegenet", "pegas", "spider", "ggplot2", "svglite",
              "stringr", "paran", "bioseq")
install.packages(packages)

# GitHub (data extraction, step 1)
install.packages("remotes")
remotes::install_github("ropensci/bold")
remotes::install_github("fkeck/refdb")

# Bioconductor (haplotypes, step 5)
if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install("haplotypes")

# splits — GMYC, step 12 only. Archived from CRAN; install from R-Forge,
# or from the CRAN archive if R-Forge is down:
install.packages("splits", repos = "http://R-Forge.R-project.org")
# remotes::install_version("splits", "1.0-20")

# BarcodingR — specimen assignment, step 17 only. Archived from CRAN:
remotes::install_version("BarcodingR", "1.0-3")
```

Not every step needs every package — `refdb`/`bold` are only for step 1,
`splits`/`paran` only for step 12, `BarcodingR` only for step 17. See the
per-step table in [Templates vs. worked copies](#templates-vs-worked-copies).

### 4. External Software

| Tool | Used in | Install |
|------|---------|---------|
| IQ-TREE 2 | step 8 | in the `speciesdelim` env (above) |
| ABGD | step 6 | build the C binary vendored in `software/ABGDpy/src/abgd` (`make`) — the original `bioinfo.mnhn.fr` host is gone |
| ASAP | step 7 | build the C binary vendored in `software/ASAPy/src/asap` (`make`) |
| mPTP | step 9 | <https://github.com/Pas-Kapli/mptp> |
| bPTP | step 10 | <https://github.com/zhangjiajie/PTP> or the webserver <https://species.h-its.org/> |
| BEAST2 | step 11 | <https://www.beast2.org/> (BEAUti, BEAST, LogCombiner, TreeAnnotator, Tracer) |
| fastHaN | step 16 | <https://github.com/ChenHuaLab/fastHaN> (see pipeline.md) |

Full commands are in [pipeline.md](pipeline.md).

## Pipeline Workflow

The workflow is one numbered sequence of 17 steps in three phases. The same
numbers are used in [pipeline.md](pipeline.md), which gives the exact commands
for each step.

```
┌─────────────────────────────────────────────────────────────────┐
│                    PHASE 1: DATA PREPARATION                     │
└─────────────────────────────────────────────────────────────────┘
 1. data_extraction_GB_BOLD.R ...... download + pool NCBI/BOLD sequences
 2. Manual curation (Geneious) ..... align, QC, clean species names
 3. naming_convention.R [nexus] .... standardise names; write .fsname.fasta + .phy
 4. genetic_data_analysis.R [pre] .. pre-delimitation distances + barcoding gap
 5. haplotypes_stats.R [comb + out]  haplotypes + diversity stats

┌─────────────────────────────────────────────────────────────────┐
│                 PHASE 2: SPECIES DELIMITATION                    │
└─────────────────────────────────────────────────────────────────┘
 6. ABGD ........................... distance-based
 7. ASAP ........................... distance-based
 8. IQ-TREE ........................ ML tree (ingroup + rooted)
 9. mPTP ........................... tree-based
10. bPTP ........................... tree-based
11. BEAST2 → TreeAnnotator ......... ultrametric tree
12. delim_GMYC.R ................... tree-based (GMYC)
13. Manual consensus .............. ≥2 methods agree → Him_<marker>_motus.csv

┌─────────────────────────────────────────────────────────────────┐
│              PHASE 3: POST-DELIMITATION ANALYSIS                 │
└─────────────────────────────────────────────────────────────────┘
14. naming_convention.R [motu] .... append _MOTU## to names
15. genetic_data_analysis.R [post]  post-delimitation distances + barcoding gap
16. fastHaN → tcsBU ............... haplotype networks
17. specimen_assignment.R ......... BCMA / BP / FZ / FZKMER validation
```

Labels in `[brackets]` are the value of the `# *CHANGE*` switch in that script
(and the suffix of the matching worked copy in `run/` — see
[Templates vs. worked copies](#templates-vs-worked-copies)).

## Templates vs. worked copies

The R code lives in two directories:

| Directory  | Purpose |
|------------|---------|
| `scripts/` | **Generic templates.** Every tunable line is tagged `# *CHANGE*` — working directory, input/output paths, prefixes, mode switches. Edit these before running. |
| `run/`     | **Worked copies** used for the *Himantura* nd2 study, already pointed at this repo. Run them as-is to reproduce the example, or copy and re-edit for a new dataset. |

Worked copies are named `<script>_<variant>.R`, where the variant is the value
of the script's `# *CHANGE*` switch:

| Worked copy | Template | Step | Variant |
|-------------|----------|------|---------|
| `run/genetic_data_analysis_pre.R`  | `genetic_data_analysis.R` | 4  | input = `*_comb.fsname.fasta`, prefix `pre` |
| `run/genetic_data_analysis_post.R` | `genetic_data_analysis.R` | 15 | input = `*_motus.fsname.fasta`, prefix `post` |
| `run/haplotypes_stats_comb.R`      | `haplotypes_stats.R` | 5 | ingroup alignment (`*_comb`) — for networks |
| `run/haplotypes_stats_out.R`       | `haplotypes_stats.R` | 5 | outgroup-inclusive alignment (`*_out`) — for rooted trees |
| `run/specimen_assignment.R`        | `specimen_assignment.R` | 17 | (also fixes a `localMinima` call — see Troubleshooting) |

Steps 1, 3, 12 and 14 have no worked copy; edit the template directly.

## Script Descriptions

### Core R Scripts

#### data_extraction_GB_BOLD.R — step 1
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

#### naming_convention.R — steps 3 and 14
**Purpose:** Standardizes sequence naming conventions. One script, one
`mode` switch (line 77).

> This script sets its working directory to `<project>/data`, not the project
> root, and reads/writes file names relative to `data/`.

**`mode <- "nexus"` — step 3 (pre-delimitation)**
- Combines metadata from multiple markers
- Creates standardized names: `genus_species_datasetID`
- Exports `.fsname.fasta`, `Him_all_metadata.fsname.csv`, and `.phy` (PHYLIP,
  used by fastHaN in step 16)

**`mode <- "motu"` — step 14 (post-delimitation)**
- Adds MOTU assignments to sequence names
- Creates names: `genus_species_datasetID_MOTU##`
- Exports `.fsname.fasta` and NEXUS formats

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

#### genetic_data_analysis.R — steps 4 and 15
**Purpose:** Calculates genetic distances and evaluates barcoding gaps

**Run this script twice** (worked copies `run/genetic_data_analysis_pre.R` and
`run/genetic_data_analysis_post.R`):
1. **Step 4, pre-delimitation:** grouping by original species names
2. **Step 15, post-delimitation:** grouping by MOTU assignments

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

#### haplotypes_stats.R — step 5
**Purpose:** Generates haplotypes and calculates diversity statistics

Run both worked copies: `run/haplotypes_stats_comb.R` (ingroup only, feeds the
networks in step 16) and `run/haplotypes_stats_out.R` (outgroup-inclusive, feeds
the rooted trees in steps 8 and 11).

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

#### delim_GMYC.R — step 12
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

#### specimen_assignment.R — step 17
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
The runnable protocol: the exact command, options and outputs for every one of
the 17 steps, including the external tools (ABGD, ASAP, IQ-TREE, mPTP, bPTP,
BEAST2, fastHaN). Same step numbers as this document.

#### PROTOCOL_CHANGES.md
What changed when the protocol was consolidated, and why.

#### rrr_trouble.sh
Which system library to install for each R package that fails to build.

---

## Usage Instructions

### Quick Start

1. Set the project root once per shell and activate the R environment:

   ```bash
   export PROJ=/path/to/species-delimitation
   cd "$PROJ"
   micromamba activate speciesdelim
   ```

2. For the *Himantura* nd2 example, run the worked copies (they already point at
   this repo); for a new dataset, edit the `# *CHANGE*` lines in the `scripts/`
   templates first. Follow [pipeline.md](pipeline.md) for the external tools
   (steps 6–11, 16).

   ```bash
   # Phase 1 — data preparation
   Rscript scripts/data_extraction_GB_BOLD.R          # 1
   #        curation in Geneious                        2
   Rscript scripts/naming_convention.R                # 3   (mode <- "nexus")
   Rscript run/genetic_data_analysis_pre.R            # 4
   Rscript run/haplotypes_stats_comb.R               # 5
   Rscript run/haplotypes_stats_out.R                # 5

   # Phase 2 — species delimitation (steps 6–11 are external, see pipeline.md)
   Rscript scripts/delim_GMYC.R                       # 12
   #        consensus MOTUs -> data/Him_nd2_motus.csv  13

   # Phase 3 — post-delimitation
   Rscript scripts/naming_convention.R                # 14  (mode <- "motu")
   Rscript run/genetic_data_analysis_post.R           # 15
   #        fastHaN networks, see pipeline.md          16
   Rscript run/specimen_assignment.R                 # 17
   ```

### Step-by-step commands

The exact command for every step — options to set, files produced, external-tool
invocations — is in **[pipeline.md](pipeline.md)**, the single source of truth,
using the same step numbers as this document.

At-a-glance:

| Step | What | Where |
|------|------|-------|
| 1  | Download + pool sequences | `scripts/data_extraction_GB_BOLD.R` |
| 2  | Align, QC, clean species names | Geneious (manual) |
| 3  | Standardise names → `.fsname.fasta`, `.phy` | `scripts/naming_convention.R` (`"nexus"`) |
| 4  | Pre-delimitation distances + barcoding gap | `run/genetic_data_analysis_pre.R` |
| 5  | Haplotypes + diversity stats | `run/haplotypes_stats_comb.R`, `run/haplotypes_stats_out.R` |
| 6  | ABGD | `software/ABGDpy/src/abgd/abgd` |
| 7  | ASAP | `software/ASAPy/src/asap/asap` |
| 8  | ML tree (ingroup + rooted) | IQ-TREE |
| 9  | mPTP | `mptp` |
| 10 | bPTP | `bPTP.py` or <https://species.h-its.org/> |
| 11 | Ultrametric tree | BEAST2 → TreeAnnotator |
| 12 | GMYC | `scripts/delim_GMYC.R` |
| 13 | Consensus MOTUs → `Him_<marker>_motus.csv` | manual (≥2 methods agree) |
| 14 | Append `_MOTU##` to names | `scripts/naming_convention.R` (`"motu"`) |
| 15 | Post-delimitation distances + barcoding gap | `run/genetic_data_analysis_post.R` |
| 16 | Haplotype networks | fastHaN → tcsBU |
| 17 | Specimen assignment (BCMA/BP/FZ/FZKMER) | `run/specimen_assignment.R` |

## File Naming Conventions

`<marker>` is `nd2`, `coi`, or `cytb`.

| File | Produced by | Contents |
|------|-------------|----------|
| `Him_<marker>_dataset.fasta` | step 1 | raw sequences from NCBI/BOLD |
| `Him_<marker>_metadata.csv` | step 1 | accession, locality, coordinates, … |
| `Him_<marker>_comb.fasta` | step 2 | curated, aligned ingroup |
| `Him_<marker>_out.fasta` | step 2 | curated, aligned, outgroups included |
| `Him_<marker>_comb.fsname.fasta` | step 3 | standardised names (pre-delimitation) |
| `Him_<marker>_comb.phy` | step 3 | PHYLIP, for fastHaN (step 16) |
| `Him_<marker>_motus.csv` | step 13 | consensus MOTU per `dataset_id` |
| `Him_<marker>_motus.fsname.fasta` | step 14 | names with `_MOTU##` appended |
| `Him_<marker>_{comb,out}_haplotypes.fasta` | step 5 | one sequence per haplotype |
| `Him_<marker>_motu_ref.fasta` | before step 17 | one representative sequence per MOTU |

**Sequence-name pattern:**
- Pre-delimitation: `genus_species_datasetID` — e.g. `Him_uarnak_Him3.001`
- Post-delimitation: `genus_species_datasetID_MOTU##` — e.g. `Him_uarnak_Him3.001_MOTU01`

### Directory Structure

Everything except `README.md`, `pipeline.md` and `scripts/` is git-ignored
(sequence data, tool output, downloaded software — see `.gitignore`).

```
species-delimitation/
├── README.md   pipeline.md   PROTOCOL_CHANGES.md
├── data/                       # input + intermediate data (git-ignored)
│   ├── Him_nd2_dataset.fasta       # step 1
│   ├── Him_nd2_metadata.csv        # step 1
│   ├── Him_nd2_comb.fasta          # step 2 (curated alignment)
│   ├── Him_nd2_comb.fsname.fasta   # step 3
│   ├── Him_nd2_comb.phy            # step 3  (fastHaN input)
│   ├── Him_nd2_motus.csv           # step 13 (consensus)
│   ├── Him_nd2_motus.fsname.fasta  # step 14
│   └── Him_nd2_motu_ref.fasta      # step 17 (one seq per MOTU)
├── nd2/                        # marker-specific output (git-ignored)
│   ├── abgd.out/  asap.out/  iqtree.out/  mptp.out/  bptp.out/
│   ├── gmyc.out/ └── beast.out/
│   ├── gen_dist/               # steps 4 + 15
│   ├── haplo_stats/            # step 5
│   ├── networks.out/           # step 16
│   └── spec_assign/            # step 17
├── coi/   cytb/                # same layout for the other markers
├── scripts/                    # generic templates (tracked)
│   ├── data_extraction_GB_BOLD.R   naming_convention.R
│   ├── genetic_data_analysis.R     haplotypes_stats.R
│   ├── delim_GMYC.R                specimen_assignment.R
│   └── rrr_trouble.sh
├── run/                        # worked copies for the nd2 study (git-ignored)
│   ├── genetic_data_analysis_pre.R    genetic_data_analysis_post.R
│   ├── haplotypes_stats_comb.R        haplotypes_stats_out.R
│   └── specimen_assignment.R
└── software/                   # built tools (git-ignored)
    ├── ABGDpy/  ASAPy/         # iTaxoTools forks; C binaries under src/
    └── fastHaN/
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

**Solution:** install the system libraries (see
[rrr_trouble.sh](scripts/rrr_trouble.sh) for which one fixes which package),
then retry.

**`splits` (step 12):** archived from CRAN and R-Forge is often down. Fall back
to the CRAN archive:
```r
remotes::install_version("splits", "1.0-20")
```
`paran` is a hard dependency of the current `splits` and is loaded by
`delim_GMYC.R` even though the script does not call it — install it too, or
delete the `paran` entries from the script's `packages` vector and `library()`
call.

**`BarcodingR` (step 17):** also archived — `remotes::install_version("BarcodingR", "1.0-3")`.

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
- Use `gc()` to free memory between steps
- Analyse markers separately
- Use a machine with more RAM (there is no `memory.limit()` on Linux/macOS, and
  it was removed from R on Windows in 4.2)

---

#### 7. fastHaN reads the wrong number of sequences

**Problem:** `fastHaN … mjn` reports `seq_num=` one higher than the alignment.

**Cause:** fastHaN trusts the count in the first line of the PHYLIP file
(`<n_seq> <n_sites>`). If that header is stale the network is built from a
phantom sequence.

**Solution:** make the header match
`grep -c '>' data/Him_<marker>_comb.fsname.fasta` before running step 16.

---

#### 8. `localMinima` error in specimen_assignment.R

**Problem:** the `scripts/` template does `spider::localMinima(pGen_dist)`
without extracting `$localMinima`, so `opt_thresh` is a list, not a number.

**Solution:** already fixed in `run/specimen_assignment.R`; in the template,
use `spider::localMinima(pGen_dist)$localMinima`.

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

## Acknowledgments

This pipeline was developed for molecular species delimitation of stingray species but is broadly applicable to other taxonomic groups. We thank the developers of all software packages and tools integrated into this workflow.

---

**Last updated:** 2026-08
