# Species Delimitation Pipeline — Protocol

Step-by-step commands for the full workflow. Every step is numbered; the same
numbers are used in [README.md](README.md) (overview, script reference,
troubleshooting). Read the README first for installation.

## Conventions

- `$PROJ` — the project root (the directory that contains `data/`, `scripts/`,
  `run/`, `software/`). Set it once per shell:

  ```bash
  export PROJ=/path/to/species-delimitation
  cd "$PROJ"
  ```

- `<marker>` — `nd2`, `coi`, or `cytb`. The worked example below uses `nd2`.
- **`scripts/`** holds the generic templates. Every tunable line is tagged
  `# *CHANGE*`; edit those (working directory, file paths, prefixes) before
  running.
- **`run/`** holds the exact copies used for the *Himantura* nd2 study, already
  pointed at this repo. Use them as worked examples, or copy and re-edit for a
  new dataset. Naming: `<script>_<variant>.R`, where the variant is the value of
  the `# *CHANGE*` switch (`pre`/`post` for genetic distances, `comb`/`out` for
  haplotype sets).
- R is run from the `speciesdelim` micromamba environment:

  ```bash
  micromamba activate speciesdelim
  Rscript run/<script>.R          # or: scripts/<script>.R after editing
  ```

| Step | Script (template → worked copy) |
|------|---------------------------------|
| 1  | `scripts/data_extraction_GB_BOLD.R` |
| 3  | `scripts/naming_convention.R` (`mode <- "nexus"`) |
| 4  | `scripts/genetic_data_analysis.R` → `run/genetic_data_analysis_pre.R` |
| 5  | `scripts/haplotypes_stats.R` → `run/haplotypes_stats_comb.R`, `run/haplotypes_stats_out.R` |
| 12 | `scripts/delim_GMYC.R` |
| 14 | `scripts/naming_convention.R` (`mode <- "motu"`) |
| 15 | `scripts/genetic_data_analysis.R` → `run/genetic_data_analysis_post.R` |
| 17 | `scripts/specimen_assignment.R` → `run/specimen_assignment.R` |

---

## Phase 1 — Data preparation

### 1. Retrieve sequences

`scripts/data_extraction_GB_BOLD.R` — downloads and pools sequence data.

- Set `target_mark` (`"nd2"`, `"COI"`, `"cytb"`).
- Set the NCBI query string (e.g. `"Himantura NADH dehydrogenase subunit 2"`).
  For COI, BOLD is queried as well and merged on the accession.
- Set `species_list` (partial names to keep — congeners are often deposited
  under an older name).
- Set the `dataset_id` prefix (e.g. `Him3`).

```bash
Rscript scripts/data_extraction_GB_BOLD.R
```

Outputs: `data/Him_<marker>_dataset.fasta`, `data/Him_<marker>_metadata.csv`.

### 2. Curate and align (manual, Geneious or equivalent)

1. Align with MAFFT or MUSCLE.
2. Remove low-quality / short sequences; trim alignment ends.
3. For protein-coding markers, check the reading frame for stop codons.
4. Clean the `species` column in the metadata CSV so every name is
   `Genus species`, `Genus sp.`, or `Genus sp. 1` — strip trailing collector
   codes, "cf.", author strings, etc. (`naming_convention.R` keeps a trailing
   `sp.` number but nothing else.)
5. Export the cleaned alignment as `data/Him_<marker>_comb.fasta`.

Also assemble an outgroup-inclusive alignment,
`data/Him_<marker>_out.fasta`, for tree rooting (steps 8, 11).

### 3. Standardise sequence names

`scripts/naming_convention.R` with `mode <- "nexus"`.

> **Note:** this script sets its working directory to `$PROJ/data` (not the
> project root) and reads/writes file names *relative to `data/`*. Edit the
> metadata CSV names and `fasta_filepath` accordingly.

```bash
Rscript scripts/naming_convention.R
```

Renames every sequence to `genus_species_datasetID` (e.g. `Him_uarnak_Him3.001`)
by matching `dataset_id` in the metadata.

Outputs (in `data/`):
`Him_<marker>_comb.fsname.fasta`, `Him_all_metadata.fsname.csv`,
`Him_<marker>_comb.phy` (PHYLIP, used in step 16).

Repeat for the outgroup-inclusive alignment from step 2 (set
`fasta_filepath <- "Him_<marker>_out.fasta"`) to get
`Him_<marker>_out.fsname.fasta`, the input for `run/haplotypes_stats_out.R` in
step 5. Rename the outgroup sequences to something recognisable.

> **Sanity check:** the first line of the `.phy` file is
> `<n_sequences> <n_sites>`. Confirm `n_sequences` matches
> `grep -c '>' data/Him_<marker>_comb.fsname.fasta` — some downstream tools
> (fastHaN) trust the header count.

### 4. Pre-delimitation genetic distances

`scripts/genetic_data_analysis.R` → worked copy `run/genetic_data_analysis_pre.R`.

- Input: `data/Him_<marker>_comb.fsname.fasta`
- `output_prefix <- "pre"`

```bash
Rscript run/genetic_data_analysis_pre.R
```

Computes K2P pairwise distances, maximum intraspecific distance, nearest
non-conspecific distance, and the inter/intra distance matrices, grouping by the
*species* portion of each name.

Outputs in `nd2/gen_dist/`: `genDist_per_pre.csv`, `max_dist_matrix_pre.csv`,
`min_dist_matrix_pre.csv`, `intraspecies_dist_pre.csv`,
`intra_inter_dist_matrix_pre.svg`, `barGap_plot_pre.svg`.

### 5. Haplotypes and diversity statistics

`scripts/haplotypes_stats.R` → worked copies `run/haplotypes_stats_comb.R`
(ingroup only) and `run/haplotypes_stats_out.R` (with outgroups).

Run **both** variants:

```bash
Rscript run/haplotypes_stats_comb.R   # -> Him_nd2_comb_haplotypes.fasta  (networks, ingroup tree)
Rscript run/haplotypes_stats_out.R    # -> Him_nd2_out_haplotypes.fasta   (rooted tree for figures)
```

Collapses sequences to haplotypes (simple indel coding) and reports haplotype
diversity (*h*) and nucleotide diversity (*π*).

Outputs in `nd2/haplo_stats/`: `Him_nd2_{comb,out}_haplotypes.fasta`,
`Him_nd2_{comb,out}_haplotypes.csv`, `Him_nd2_{comb,out}_stats_total.csv`.

> When building the outgroup haplotype file for figures, rename the outgroup
> haplotypes by hand so they are recognisable in the tree.

---

## Phase 2 — Species delimitation

Run at least three methods and take a consensus (step 13). All output
directories live under `nd2/` (or `<marker>/`).

ABGD and ASAP are built from the iTaxoTools forks vendored in `software/`
(the original `bioinfo.mnhn.fr` host is dead). Build the bundled C binaries
once:

```bash
cd "$PROJ/software/ABGDpy/src/abgd" && make        # -> software/ABGDpy/src/abgd/abgd
cd "$PROJ/software/ASAPy/src/asap"  && make         # -> software/ASAPy/src/asap/asap
cd "$PROJ"
export ABGD="$PROJ/software/ABGDpy/src/abgd/abgd"
export ASAP="$PROJ/software/ASAPy/src/asap/asap"
```

(The Python/Qt GUIs in `software/ABGDpy` and `software/ASAPy` are optional:
`pip install ./software/ABGDpy` then `abgdpy` / `abgdpy-qt`.)

### 6. ABGD

Simple distance (`-d 3`), relative gap width `X = 1.0`, all output files (`-a`):

```bash
mkdir -p nd2/abgd.out
"$ABGD" -d 3 -X 1.0 -a -o nd2/abgd.out data/Him_nd2_comb.fsname.fasta
```

### 7. ASAP

Simple distance (`-d 3`), all output files (`-a`):

```bash
mkdir -p nd2/asap.out
"$ASAP" -a -d 3 -o nd2/asap.out data/Him_nd2_comb.fsname.fasta
```

Save the ranked partition table printed to the terminal as
`nd2/asap.out/asap_nd2_top10.out.txt`.

### 8. Maximum-likelihood tree (IQ-TREE)

```bash
mkdir -p nd2/iqtree.out

# ingroup tree — used by mPTP and bPTP (steps 9-10)
iqtree2 -s nd2/haplo_stats/Him_nd2_comb_haplotypes.fasta \
        -m TEST -T AUTO -B 1000 -alrt 1000 \
        --prefix nd2/iqtree.out/Him_nd2_mltree

# rooted tree — for figures and for checking topology
iqtree2 -s nd2/haplo_stats/Him_nd2_out_haplotypes.fasta \
        -m TEST -T AUTO -B 1000 -alrt 1000 \
        -o Fluvitrygon_signifer \
        --prefix nd2/iqtree.out/Him_nd2_out_mltree
```

Options: ModelFinder (`-m TEST`), 1000 ultrafast bootstraps (`-B`), 1000
SH-aLRT replicates (`-alrt`).

### 9. mPTP

```bash
mkdir -p nd2/mptp.out
mptp --ml --multi \
     --tree_file nd2/iqtree.out/Him_nd2_mltree.treefile \
     --output_file nd2/mptp.out/Him_nd2.mptp.out
```

### 10. bPTP

```bash
mkdir -p nd2/bptp.out
python "$PROJ/software/bptp/PTP/bin/bPTP.py" \
    -t nd2/iqtree.out/Him_nd2_mltree.treefile \
    -o nd2/bptp.out/Him_nd2.bptp.out \
    -s 1234 -r
```

If the local install fails, the webserver <https://species.h-its.org/> gives the
same result (rooted tree, defaults).

### 11. Ultrametric tree (BEAST2 → TreeAnnotator)

GUI steps; the alignment is the **ingroup** haplotype file
(`nd2/haplo_stats/Him_nd2_comb_haplotypes.fasta`).

1. **BEAUti** — import the haplotype alignment.
   - Site model: gamma categories = 4, estimate shape, substitution model K3P
     (estimate `kappa1`, `kappa2`).
   - Clock: strict, mean rate = 1.
   - Tree prior: Yule.
   - MCMC: chain 10,000,000; trace log every 2,000; screen log every 10,000.
   - Save `Him_nd2_beauti.out.xml`.
2. **BEAST** — run the XML twice (independent chains). Rename each run, e.g.

   ```bash
   rename 's/Him_nd2_beauti.out/Him_nd2_beauti.out-1/' Him_nd2_beauti.out*
   mkdir -p nd2/gmyc.out/beast.out
   mv Him_nd2_beauti.out* nd2/gmyc.out/beast.out
   ```
3. **LogAnalyser / Tracer** — check ESS values for both runs.
4. **LogCombiner** — combine the two `.trees` files →
   `Him_nd2_yule_strict.out.trees`.
5. **TreeAnnotator** — burnin 10 %, posterior probability limit 0, other
   defaults → `nd2/gmyc.out/beast.out/Him_nd2_treeannotator.out.trees`.

### 12. GMYC

`scripts/delim_GMYC.R` — single-threshold GMYC on the ultrametric tree.

- `tree_file <- "nd2/gmyc.out/beast.out/Him_nd2_treeannotator.out.trees"`

```bash
Rscript scripts/delim_GMYC.R
```

Output: `nd2/gmyc.out/Him_nd2_gmyc.out.csv`. The script stops if the tree is not
ultrametric and warns if the likelihood-ratio test is not significant.

> `splits` (R-Forge) and `paran` are needed only for this step — see the README
> troubleshooting section.

### 13. Consensus MOTUs (manual)

1. Build a spreadsheet with one row per sequence and one column per method
   (ABGD, ASAP, mPTP, bPTP, GMYC).
2. Add a `consensus` column: the MOTU a sequence is assigned to when **≥ 2
   methods agree**. Number MOTUs sequentially (`1, 2, 3, …`).
3. Optionally validate borderline groups against a MEGA within/between-group
   p-distance analysis.
4. Save as `data/Him_<marker>_motus.csv` with columns
   `dataset_id`, `species`, `consensus`.

---

## Phase 3 — Post-delimitation analysis

### 14. Add MOTU labels to sequence names

`scripts/naming_convention.R` with `mode <- "motu"`.

- `csv_filepath <- "Him_<marker>_motus.csv"`
- `fasta_filepath <- "Him_<marker>_comb.fasta"`

```bash
Rscript scripts/naming_convention.R
```

Appends the MOTU to every name → `genus_species_datasetID_MOTU##`
(e.g. `Him_uarnak_Him3.001_MOTU01`).

Outputs (in `data/`): `Him_<marker>_motus.fsname.fasta`,
`Him_<marker>_motus.nex`.

### 15. Post-delimitation genetic distances

`scripts/genetic_data_analysis.R` → worked copy `run/genetic_data_analysis_post.R`.

- Input: `data/Him_<marker>_motus.fsname.fasta`
- `output_prefix <- "post"`

```bash
Rscript run/genetic_data_analysis_post.R
```

Same analysis as step 4, now grouping by MOTU. Outputs the `*_post.*` set in
`nd2/gen_dist/`. Compare with the `*_pre.*` set to see how delimitation changed
the intra/inter-group structure.

### 16. Haplotype networks (fastHaN → tcsBU)

Install fastHaN once:

```bash
cd "$PROJ/software"
git clone https://github.com/ChenHuaLab/fastHaN.git
chmod +x fastHaN/fastHaN_linux
python3 -c "import zipfile; zipfile.ZipFile('fastHaN/Visualization/tcsBU.zip').extractall('fastHaN/Visualization')"
cd "$PROJ"
```

Build the network from the PHYLIP file written in step 3:

```bash
mkdir -p nd2/networks.out
./software/fastHaN/fastHaN_linux mjn \
    -i data/Him_nd2_comb.phy -t 8 \
    -o nd2/networks.out/Him_nd2_haplotypes
```

Outputs: `Him_nd2_haplotypes.gml`, `Him_nd2_haplotypes.json`.

Prepare a **meta file** — two tab-separated columns, `sampleID` then group
label (MOTU, locality, …), one line per sequence, no header:

```
Him_sp_2RR1	MOTU13
Him_uarnak_H006	MOTU13
...
```

Save as `nd2/networks.out/Him_nd2_haplotypes.meta`. Then generate the tcsBU
config:

```bash
python3 software/fastHaN/Script/GenNetworkConfig.py \
    nd2/networks.out/Him_nd2_haplotypes.json \
    nd2/networks.out/Him_nd2_haplotypes.meta \
    nd2/networks.out/Him_nd2_haplotypes_Conf
```

Outputs: `Him_nd2_haplotypes_Conf_hapconf.csv` (haplotype → group) and
`Him_nd2_haplotypes_Conf_groupconf.csv` (group → colour). The script warns for
any sample present in the network but missing from the meta file.

Visualise: open `software/fastHaN/Visualization/tcsBU-master/index.html` in a
browser, load the `.gml`, then import the two `_Conf_*.csv` files.

(Alternative: PopART — see [Appendix A](#appendix-a--popart).)

### 17. Specimen assignment

`scripts/specimen_assignment.R` → worked copy `run/specimen_assignment.R`.

First build a reference file with one representative sequence per MOTU
(most central haplotype of each group), aligned to the dataset:
`data/Him_<marker>_motu_ref.fasta`.

Inputs:

- `seq_file <- "data/Him_<marker>_motus.fsname.fasta"`
- `ref_file <- "data/Him_<marker>_motu_ref.fasta"`
- `hap_file <- "nd2/haplo_stats/Him_<marker>_comb_haplotypes.fasta"`
  (remove spaces from the FASTA headers first)

```bash
Rscript run/specimen_assignment.R
```

Runs four assignment methods — BCMA (`spider`, threshold 0.011), and BP, FZ,
FZKMER (`BarcodingR`, following Delrieu-Trottin et al. 2020).

Outputs in `nd2/spec_assign/`: `bcma_results.csv`, `bp_results.csv`,
`fz_results.csv`, `fzkmer_results.csv`, plus a sensitivity/specificity plot.
Treat an assignment as reliable when the methods converge.

---

# Appendix A — PopART

An alternative haplotype network (step 16). Install:

```bash
sudo apt-get install libmarble-dev qtbase5-dev liblpsolve55-dev
cd "$PROJ/software"
git clone https://github.com/jessicawleigh/popart-current.git
cd popart-current && qmake && make
```

PopART reads a single NEXUS file: the haplotype alignment (outgroups removed)
followed by a `TRAITS` block giving the count of each haplotype per group
(locality, MOTU, …). Build it from `nd2/haplo_stats/Him_<marker>_comb_haplotypes.*`
and the haplotype-frequency table, e.g.:

```
[ Hap_1  = 14 seqs, Hap_7 = 45 seqs, ... ]

BEGIN TRAITS;
Dimensions NTRAITS=7;
Format labels=yes missing=? separator=Comma;
TraitLabels TZ_Zanzibar TZ_Mainland South_Africa Mozambique Malaysia Australia Taiwan;
Matrix
Hap_1 0,0,13,1,0,0,0
Hap_2 0,0,1,0,0,0,0
Hap_7 20,10,0,15,0,0,0
;
END;
```

Then: `./popart`, open the NEXUS file, `Network → Minimum spanning network`.

# Appendix B — Visualise trees (FigTree)

```bash
sudo apt install figtree
figtree nd2/iqtree.out/Him_nd2_out_mltree.treefile
```

Root to the outgroup if the tree is not already rooted, then save. Used for
figures and to confirm the topology behind the mPTP/bPTP/GMYC partitions.
