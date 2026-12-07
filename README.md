# bristol-mystery-meat
## Overview
Bioinformatic analysis of a food poisoning simulation in Bristol.
A tree was created by clustering, translating, and identifying 100 DNA sequences from bacteria that were obtained from meat at eight different outlets using BLASTP. RNA polymerase subunit beta (rpoB) is encoded by five sequence groups.
*Staphylococcus aureus* was the only group found in outlets 01 and 02.

## Repository contents
| File | Description |
|---|---|
| `catFASTA.sh` | combines sequences and adds outlet names to the headers |
| `r code.R` | PCoA, k-means, silhouette, representatives, phylogeny |
| `orfpython.py` | ORF prediction and translation |
| `sequences_by_outlet.zip` | Raw input data: 100 DNA sequences in 8 outlet folders|
| `all_sequences.fasta` | 100 combined DNA sequences |
| `all_sequences.aln-fasta` | DNA alignment (Clustal Omega) |
| `representatives.fasta` | 1 DNA representative per group |
| `orf_translated.fas` | Predicted proteins for the representatives |
| `all_proteins.fasta` | Representatives with the reference sequences and outgroup |
| `all_proteins.aln-fasta` | Protein alignment done on Clustal Omega |
| `pcoa_colored_by_kmeans_cluster.png` | PCoA colored by k-means group |
| `pcoa_colored_by_outlet.png` | PCoA colored by food outlet |
| `rooted_tree_bootstrap.png` | Rooted NJ tree with bootstrap |

## Software and dependencies
- Bash: GitBash on Windows
- RStudio 2026.11.1: Install R packages (treesurgeon, cluster, ggplot2)
- Visual Studio Code 1.149: Biopython
- Web tools: NCBI, BLASTP, Clustal Omega

## How to reproduce the analysis

### Step 1: Data preparation (Bash)
On GitBash, run this in the folder that contains sequences_by_outlet
```
bash catFASTA.sh
```
Output: all_sequences.fasta
### Step 2: Sequence clustering (R)
1. Align `all_sequences.fasta` with Clustal Omega.

Output: `all_sequences.aln-fasta`

2. Run step 2 of r code.R

Output: correcting distances using the Jukes–Cantor model, PCoA plots, cluster analysis using kmeans
### Step 3: Representative sequences (R)
Run step 3 of r code.R

Output: representatives.fasta
### Step 4: ORF prediction (Python)
Open Visual Studio Code and run this code
```
python orfpython.py
```
Input: `representatives.fasta`
Output: `orf_translated.fas`
### Step 5: Protein identification (BLASTP, manual)
See manual steps

### Step 6: Multiple sequence alignment (Clustal Omega, manual)
Align `all_proteins.fasta`

Output: `aligned_proteins.aln-fasta`
### Step 7: Phylogenetic tree (R)
Run step 7 of r code.R

Output: rooted tree with bootstrap
## Key parameters
- DNA distances: JC69 (`ape::dist.dna`)
- PCoA: `cmdscale`, 10 axes
- k-means: 10 PCoA axes, `nstart = 25`, `set.seed(123)`
- Silhouette: k = 2–10; k = 5 chosen (highest mean silhouette width)
- Representative: medoid
- ORF: three forward frames translated, longest stop-free stretch kept
- BLASTP: NCBI nr, default settings
- Protein distances: JTT (`phangorn::dist.ml`)
- Tree: neighbour-joining (`nj`), rooted with `treesurgeon::root_node`
- Support: 100 bootstrap replicates (`bootstrap.phyDat`, `clade_support`)
- Outgroup: *Escherichia coli* K-12 RpoB (P0A8V2.1)

## Reference sequences
| *Micrococcus* | WP_012751038.1 (*M. luteus*), WP_184169854.1 (*M. endophyticus*), WP_260060508.1 (*M. terreus*), WP_345360685.1 (*Citricoccus nitrophenolicus*) |
| *Lactiplantibacillus* | WP_058011659.1, WP_420328518.1 (*L. plantarum*), Q88XZ3.2 (*L. plantarum* WCFS1), WP_033609627.1 (*L. paraplantarum*) |
| *Brachybacterium* | WP_114328543.1 (*B. alimentarium*), WP_193116781.1 (*B. tyrofermentans*), ACU86185.1 (*B. faecium* DSM 4810), WP_279064975.1 (*Dermabacter hominis*) |
| *Bifidobacterium* | WP_013582405.1, WP_012578318.1 (*B. longum*), WP_251868742.1, WP_019727872.1 (*B. breve*) |
| *Staphylococcus* | WP_031907103.1 (*S. aureus*), WP_031787941.1, WP_000918683.1 (*S. argenteus*), WP_002498824.1 (*S. epidermidis*) |
| Outgroup | P0A8V2.1 (*E. coli* K-12) |

## Manual steps
1. **DNA alignment:** EBI Clustal Omega, input `all_sequences.fasta`, type DNA,
   output Pearson/FASTA.
2. **BLASTP:** NCBI BLASTP, input `orf_translated.fas`, database nr. For the *Staphylococcus* representative all top hits were *S. aureus* so search was edited to restricted to *S. epidermidis*, *S. argenteus* and *S. haemolyticus*.
3. **Downloading references:** accessions downloaded as FASTA from NCBI
   Protein, combined with `orf_translated.fas` and the outgroup into
   `all_proteins.fasta`. Headers were shortened to `Genus_species_Accession`
   for readable tree labels.
4. **Protein alignment:** EBI Clustal Omega, input `all_proteins.fasta`,
   type Protein, output Pearson/FASTA.

## Reflection on methods
**Bash to combine files**: Quick way to analyze all sequences instead of uploading each one

**Aligned DNA before R analysis**: The code wouldn't work since the sequences were at different lengths. Clustal Omega was used to align them.

**JC69**: Corrects for multiple substitutions at the same site.

**PCoA, k-means and silhouette**: Gives an objective number of groups. Silhouette picked k = 5, which matched what the PCoA showed.

**Medoid as representative**: A real sequence from the middle of its group so it represents the group fairly.

**Translating to protein**: Protein is better for comparing distantly related bacteria. BLASTP also confirms the gene's identity.

**Reference choice**: Aimed for breadth so the tree could actually test the identification.

**E. coli outgroup**: A different phylum from every group, so the root falls outside the ingroup.

**NJ and bootstrap**: Fast, and bootstrap measures support.
