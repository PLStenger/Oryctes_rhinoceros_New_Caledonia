# Oryctes_rhinoceros_New_Caledonia
# COI Phylogeography Pipeline

*Phylogeographic analysis of *Oryctes rhinoceros* (Coconut Rhinoceros Beetle) populations in New Caledonia using mitochondrial COI barcoding*

***

## Overview

This pipeline reconstructs the phylogeographic relationships between *Oryctes rhinoceros* populations recently detected on Lifou (Loyalty Islands) and established populations on Grande Terre (New Caledonia mainland), relative to a global reference dataset of known haplotypes (Marshall et al., 2017). The analysis aims to determine whether the Lifou population shares a common origin with the Grande Terre individuals or represents an independent introduction.

***

## Scientific Context

The Coconut Rhinoceros Beetle (*Oryctes rhinoceros*) is a major pest of coconut and oil palms across the Indo-Pacific. Marshall et al. (2017) identified four major haplogroups based on COI sequences, notably the invasive CRB-G clade (Guam, Hawaii, Solomon Islands, Philippines, PNG) which is characterized by tolerance to the biological control agent *Oryctes rhinoceros* nudivirus (OrNV). Identifying the haplotype of newly introduced populations is critical for implementing appropriate management strategies. 

***

## Dependencies

Install all required tools before running the pipeline:

```bash
# MAFFT - multiple sequence aligner
brew install mafft

# trimAl - alignment trimming
brew install trimal

# IQ-TREE 3 - phylogenetic inference
# Download binary from https://github.com/iqtree/iqtree3/releases
sudo cp iqtree-3.1.2-macOS/bin/iqtree3 /usr/local/bin/iqtree
sudo chmod +x /usr/local/bin/iqtree

# PopART - haplotype network (GUI, download from http://popart.otago.ac.nz)

# Python packages
pip install biopython
```

**Software versions used:**
- MAFFT v7.505
- trimAl v1.4
- IQ-TREE v3.1.2
- PopART v1.7
- Python 3.x + Biopython

***

## Repository Structure

```
.
├── 00_scripts/
│   ├── 00_merge_COI_sequences.py     # Merge forward/reverse Sanger reads
│   └── fasta_to_popart_nexus.py      # Convert FASTA to PopART NEXUS format
├── 01_raw_data/                       # Raw Sanger sequencing files (.ab1, .seq)
│   ├── 1-HCO_A06_048.ab1
│   ├── 1-LCO_A12_096.ab1
│   └── ...
├── 02_merged_data/                    # Merged consensus sequences (output of Step 1)
│   └── sequences_COI.fasta
├── 03_Marshall_data/                  # Reference sequences from Marshall et al. 2017
│   └── marshall2017_COI.fasta        # GenBank: KY313828-KY313858
├── 03_Oryctes_nasicornis/             # Outgroup sequence
│   └── O_nasicornis.fasta            # GenBank: KM445796
├── 03_Guam/                           # Additional CRB-G reference
│   └── guam.fasta
└── 04_All_sequences_aligned/          # All outputs from Steps 2-5
    ├── all_COI_oryctes.fasta          # Concatenated raw sequences
    ├── all_COI_aligned.fasta          # MAFFT alignment
    ├── all_COI_aligned_trimmed.fasta  # trimAl-trimmed alignment
    ├── oryctes_COI_ModelFinder_rooted.*  # IQ-TREE outputs
    └── oryctes_popart.nex             # PopART input file
```

***

## Pipeline

### Step 1 — Merge forward and reverse Sanger reads

Each sample was sequenced in both directions using the universal COI primers LCO1490 and HCO2198 (Folmer et al., 1994). This step merges the forward (HCO) and reverse complement (LCO) reads into a single consensus sequence per individual, trimming low-quality ends (ambiguous N bases).

```bash
python3 00_scripts/00_merge_COI_sequences.py \
    --input_dir 01_raw_data \
    --output 02_merged_data/sequences_COI.fasta
```

**Input:** Raw `.seq` files from Genoscreen (Sanger sequencing)  
**Output:** `02_merged_data/sequences_COI.fasta` — 8 consensus COI sequences (~650 bp each)

***

### Step 2 — Concatenate all sequences

Merge your New Caledonian sequences with the Marshall et al. (2017) reference dataset (KY313828–KY313858), the outgroup (*O. nasicornis*, KM445796), and additional reference sequences into a single FASTA file.

```bash
cat 02_merged_data/sequences_COI.fasta \
    03_Marshall_data/marshall2017_COI.fasta \
    03_Oryctes_nasicornis/O_nasicornis.fasta \
    03_Guam/guam.fasta \
    > 04_All_sequences_aligned/all_COI_oryctes.fasta
```

**Input:** Individual FASTA files per dataset  
**Output:** `all_COI_oryctes.fasta` — ~40 sequences ready for alignment

***

### Step 3 — Multiple sequence alignment (MAFFT)

Align all sequences using MAFFT with automatic algorithm selection. The `--adjustdirection` flag automatically detects and corrects sequences in reverse-complement orientation, which is critical when combining Sanger reads from both strands with GenBank reference sequences.

```bash
mafft --auto \
      --adjustdirection \
      04_All_sequences_aligned/all_COI_oryctes.fasta \
      > 04_All_sequences_aligned/all_COI_aligned.fasta
```

**Input:** `all_COI_oryctes.fasta`  
**Output:** `all_COI_aligned.fasta` — globally aligned sequences  
**Key parameter:** `--adjustdirection` — reverse-complements sequences that do not match the majority orientation

***

### Step 4 — Alignment trimming (trimAl)

Remove alignment columns with excessive missing data (gaps or ambiguous bases). The `-gt 0.8` threshold retains only columns present in at least 80% of sequences, eliminating poorly aligned terminal regions while preserving the core 676 bp COI barcode region.

```bash
trimal \
    -in  04_All_sequences_aligned/all_COI_aligned.fasta \
    -out 04_All_sequences_aligned/all_COI_aligned_trimmed.fasta \
    -gt 0.8 \
    -fasta
```

**Input:** `all_COI_aligned.fasta`  
**Output:** `all_COI_aligned_trimmed.fasta` — trimmed alignment ready for phylogenetic analysis  
**Key parameter:** `-gt 0.8` — gap threshold (columns with > 20% gaps are removed); `-fasta` forces FASTA format output and ensures compatibility with ambiguous DNA characters (N)

***

### Step 5 — Phylogenetic inference (IQ-TREE 3)

Reconstruct a maximum likelihood phylogenetic tree with automatic substitution model selection (ModelFinder, Kalyaanamoorthy et al., 2017) and ultrafast bootstrap support (1000 replicates). *Oryctes nasicornis* is specified as the outgroup to root the tree.

```bash
cd 04_All_sequences_aligned/

iqtree -s all_COI_aligned_trimmed.fasta \
       -m MFP \
       -B 1000 \
       -T AUTO \
       -o "_R_Oryctes_nasicornis_voucher_KM445796" \
       --prefix oryctes_COI_ModelFinder_rooted
```

**Input:** `all_COI_aligned_trimmed.fasta`  
**Output:**
- `oryctes_COI_ModelFinder_rooted.treefile` — best-fit ML tree in Newick format **(main result)**
- `oryctes_COI_ModelFinder_rooted.iqtree` — full report including selected substitution model, log-likelihood scores, and pairwise ML distances
- `oryctes_COI_ModelFinder_rooted.mldist` — pairwise maximum likelihood distance matrix

**Key parameters:**
- `-m MFP` — ModelFinder Plus: tests all substitution models and selects the best one by BIC
- `-B 1000` — 1000 ultrafast bootstrap replicates (branch support values)
- `-T AUTO` — automatically selects the optimal number of CPU threads
- `-o` — designates the outgroup taxon for tree rooting

**Visualisation:** Open `oryctes_COI_ModelFinder_rooted.treefile` in [FigTree](https://github.com/rambaut/figtree/releases) or upload to [iTOL](https://itol.embl.de).

***

### Step 6 — Haplotype network (PopART)

Convert the trimmed FASTA alignment to NEXUS format with a geographic traits block, then build a Median-Joining haplotype network in PopART to visualize phylogeographic relationships between haplotypes.

**6a. Convert FASTA to NEXUS with geographic traits:**

```bash
python3 00_scripts/fasta_to_popart_nexus.py
```

Edit the `groups` dictionary in the script to assign each sequence to its geographic origin before running.

**Input:** `all_COI_aligned_trimmed.fasta`  
**Output:** `oryctes_popart.nex` — NEXUS file with DATA + TRAITS blocks

**6b. Build the network in PopART (GUI):**

1. Open PopART → **File → Open** → select `oryctes_popart.nex`
2. **Network → Median Joining** → set **Epsilon = 0** → click OK
3. **View → Traits** to colour nodes by geographic origin
4. **File → Export → SVG** for publication-quality output

**Epsilon = 0:** Recommended for intraspecific COI data with low divergence. Epsilon > 0 allows less parsimonious connections and can simplify overly complex networks.

***

### Step 7 — BLAST similarity search

Independently verify haplotype identity by querying each New Caledonian sequence against NCBI GenBank.

**7a. Extract clean sequences (no gaps):**

```bash
for sample in NC-OR-001 NC-OR-002 NC-OR-003 NC-OR-004 NC-OR-005 NC-OR-006 NC-OR-007 NC-OR-008; do
    grep -A 1 "${sample}" 04_All_sequences_aligned/all_COI_aligned_trimmed.fasta \
        | tail -1 \
        | tr -d '-' \
        > blast_input_${sample}.fasta
done
```

**7b. Online BLASTn:**
1. Go to [https://blast.ncbi.nlm.nih.gov](https://blast.ncbi.nlm.nih.gov) → **Nucleotide BLAST**
2. Paste sequence or upload `.fasta` file
3. Set **Organism:** *Oryctes rhinoceros* (taxid: 7373)
4. Click **BLAST**
5. Record top hit accession number, % identity, and E-value

**Expected result for CRB-G haplotype:** ≥ 99.5% identity with Guam (KY313846), Hawaii (KY313847), or Solomon Islands (KY313844) sequences.

***

## Reference

> Marshall, S.D.G., Moore, A., Vaqalo, M., Noble, A., & Jackson, T.A. (2017). A new haplotype of the coconut rhinoceros beetle, *Oryctes rhinoceros*, has escaped biological control by *Oryctes rhinoceros* nudivirus and is invading Pacific Islands. *Journal of Invertebrate Pathology*, 149, 127–136. https://doi.org/10.1016/j.jip.2017.07.006

***

## Citation

If you use this pipeline, please cite:
- Stenger P.-L. et al. (in prep.) — *Phylogeographic origin of* Oryctes rhinoceros *populations recently detected on Lifou, New Caledonia.*
- Marshall et al. (2017) — Reference haplotype dataset
- Katoh & Standley (2013) — MAFFT
- Capella-Gutiérrez et al. (2009) — trimAl
- Nguyen et al. (2015) — IQ-TREE
- Leigh & Bryant (2015) — PopART
- Bandelt et al. (1999) — Median-Joining algorithm

***

