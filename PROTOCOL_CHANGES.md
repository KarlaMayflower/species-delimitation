# Protocol consolidation — what changed

Date: 2026-08-30

`README.md` and `pipeline.md` had drifted apart. They used three different step
-numbering schemes, referred to scripts by names that no longer exist, still
pointed at a dead download host, and never mentioned the `run/` directory at
all. This pass makes the two documents one coherent protocol. No analysis
method or parameter was changed — only the documentation (plus one stale header
in a data file, noted at the end).

---

## 1. One step numbering, used by both files

Previously:

| File | Scheme |
|------|--------|
| `README.md` workflow diagram | steps 1–10 |
| `README.md` "Detailed Workflow" | steps 1–8 (different meaning) |
| `pipeline.md` | `## 1`–`## 7`, then a fresh `1`–`6` under "after species delimitation", then unnumbered sections |

The user's request "do steps 7 and 8" was ambiguous because of this.

Now there is **one sequence of 17 numbered steps in three phases**, identical in
both files:

| # | Step | Old README (diagram / detailed) | Old pipeline.md |
|---|------|--------------------------------|-----------------|
| 1  | Retrieve sequences | 1 / 1 | "Prepare data" 1 |
| 2  | Curate + align (Geneious) | 2 / 2 | "Prepare data" 2–3 |
| 3  | Standardise names (`nexus`) | 3 / 3 | "Prepare data" 4 |
| 4  | Pre-delimitation distances | 4 / 4 | "Prepare data" 5 |
| 5  | Haplotypes + stats | 5 / 4 | "Prepare data" 6 |
| 6  | ABGD | 6 / 5 | `## 2` |
| 7  | ASAP | 6 / 5 | `## 3` |
| 8  | ML tree (IQ-TREE) | 6 / 5 | `## 4` |
| 9  | mPTP | 6 / 5 | `## 5` |
| 10 | bPTP | 6 / 5 | `## 6` |
| 11 | Ultrametric tree (BEAST2) | 6 / 5 | `## 7.1`–`7.5` |
| 12 | GMYC | 6 / 5 | `## 7.10` |
| 13 | Consensus MOTUs | 7 / 6 | "after…" 1–3 |
| 14 | Add MOTU labels (`motu`) | 8 / 7 | "after…" 4 |
| 15 | Post-delimitation distances | 9 / 7 | "after…" 5 |
| 16 | Haplotype networks (fastHaN) | — / — | "after…" 6 |
| 17 | Specimen assignment | 10 / 8 | "specimen assignment" |

Step 16 (fastHaN networks) previously had no number in either file even though
it has its own script chain.

---

## 2. `pipeline.md` — rewritten

Kept every command and parameter (ABGD `-d 3 -X 1.0 -a`, ASAP `-a -d 3`,
IQ-TREE `-m TEST -T AUTO -B 1000 -alrt 1000`, BEAUti Yule / strict clock / K3P /
10 M chain, TreeAnnotator 10 % burnin, mPTP `--ml --multi`, bPTP `-s 1234 -r`,
fastHaN `mjn -t 8`). Structural and factual fixes:

- **Single numbered protocol** in the three phases above, each step naming the
  script(s) it runs.
- **`$PROJ` convention** and a `micromamba activate speciesdelim` preamble
  instead of the repeated `cd /path/to/directory/...` and `conda create -n
  speciesdelim` / `conda activate` (the environment is micromamba, and R runs
  head-lessly via `Rscript`).
- **ABGD / ASAP install rewritten.** The old instructions were
  `wget https://bioinfo.mnhn.fr/abi/public/abgd/last.tgz` (+ the ASAP
  equivalent). That host is gone. The repo already vendors the iTaxoTools forks
  under `software/ABGDpy` and `software/ASAPy`; the protocol now builds their
  bundled C binaries (`software/ABGDpy/src/abgd/abgd`,
  `software/ASAPy/src/asap/asap`) with `make`, and mentions the optional
  `pip install` GUIs.
- **Script names corrected.** `pipeline.md` referred to
  `naming_convention_nexus.R` and `naming_convention_MOTU.R`. There is one
  script, `naming_convention.R`, with a `mode <- "nexus" | "motu"` switch
  (line 77). Every step now points at the real file and says which switch value
  and which `run/` copy to use.
- **`analysis_notes.txt` reference removed** (the file does not exist); the
  curation steps it implied are now written out inline in step 2.
- **GMYC sub-steps renumbered** — BEAST section jumped `7.1 … 7.5` then `7.10`.
  It is now steps 11 (BEAST2 → TreeAnnotator, sub-steps 1–5) and 12 (GMYC).
- **Non-English working notes and typos removed** (`"weet nie of daar 'n
  verskil is…"`, `"include zip file"`, `"eaflet"`, etc.).
- **fastHaN section tightened**: notes that `data/Him_<marker>_comb.phy` is the
  file written in step 3; gives the two-column tab-separated `.meta` format
  explicitly; names the real `GenNetworkConfig.py` outputs
  (`*_Conf_hapconf.csv`, `*_Conf_groupconf.csv` — the docstring's "group.csv /
  haplotype.csv" is wrong); and corrects the tcsBU path to
  `software/fastHaN/Visualization/tcsBU-master/index.html` (the zip extracts to
  `tcsBU-master/`, not `tcsBU/tcsBU-master/`).
- **New "Conventions" section** at the top: `$PROJ`, `<marker>`, the
  `scripts/` vs `run/` distinction, and a step → script table.
- **New sanity-check note** after step 3: verify the PHYLIP header count matches
  the number of sequences (see §5).

---

## 3. `README.md` — realigned

- **Workflow diagram** redrawn as the 17-step / 3-phase list, each line naming
  its script and the `[nexus]` / `[pre]` / `[comb]` switch value.
- **"Detailed Workflow"** was a second copy of `pipeline.md` (with the *other*
  numbering). Replaced with a one-line pointer to `pipeline.md` plus a 17-row
  quick-reference table. `pipeline.md` is now the single source of truth for
  commands.
- **"Quick Start"** rewritten to `Rscript` invocations of the `run/` copies in
  order, with the step number against each line, instead of an R `source()`
  block that mixed template paths and skipped the external tools.
- **New section "Templates vs. worked copies"** documenting `scripts/`
  (editable templates, `# *CHANGE*` markers) vs `run/` (configured copies for
  the nd2 study), with a table mapping every `run/` file to its template, step
  and variant. This directory pair was undocumented.
- **Script Descriptions**: headers changed from `#### 1.`–`#### 6.` (yet another
  numbering) to `#### <script> — step N`. Added the note that
  `naming_convention.R` `setwd()`s into `data/`, not the project root, and that
  step 5 runs both haplotype variants.
- **Installation** section:
  - `conda` → `micromamba create -n speciesdelim` and split into
    numbered sub-steps 1–4.
  - `splits` and `BarcodingR` are archived from CRAN — added
    `remotes::install_version(...)` fallbacks and flagged that each is needed
    for one step only (12 and 17).
  - New **External Software table** (tool → step → install), replacing the bare
    bullet list; ABGD/ASAP rows point at the vendored forks.
  - Removed the duplicated `apt install` block under Requirements (kept one copy,
    under Installation step 1, with `libgsl-dev flex bison` added for
    mPTP/ABGD).
- **Directory Structure** updated to show `run/`, `software/`,
  `nd2/networks.out/`, `PROTOCOL_CHANGES.md`, the real `data/` file set with the
  step that produces each, and a note that everything but the docs and
  `scripts/` is git-ignored.
- **Troubleshooting**:
  - Removed `memory.limit(size = 16000)` advice (removed from R 4.2; never
    existed on Linux/macOS).
  - Added: `splits`/`paran` install fallback; fastHaN sequence-count mismatch
    (§5); the `localMinima` bug (§4).
- **"Last updated: 2025" → "2026-08".**

---

## 4. Code issue noted, not changed

`scripts/specimen_assignment.R` line 79 calls
`spider::localMinima(pGen_dist)` and assigns the result (a list) to
`opt_thresh`, then prints it as if it were a number. `run/specimen_assignment.R`
already has the fix (`...$localMinima`). The template is left as-is (this pass
only touches the two docs); the discrepancy is now recorded in the README
troubleshooting section and the `run/` mapping table.

Similarly, `delim_GMYC.R` loads `paran` but never calls it — noted in
Troubleshooting, not removed.

---

## 5. Related data fix (earlier in this session)

`data/Him_nd2_comb.phy` declared `117 685` in its PHYLIP header but contains
116 sequences (matching `Him_nd2_comb.fsname.fasta`). fastHaN trusts the header
and was reading a 117th phantom sequence. The header was corrected to
`116 685` and the network (step 16) regenerated. The new note after step 3 in
`pipeline.md` is there to catch this class of error in future runs.
