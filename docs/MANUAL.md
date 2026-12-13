# GapSealer v1.0 Manual

GapSealer closes and repairs plastid genome (plastome) assemblies from degraded herbarium DNA and shallow genome skims. Every base it writes is supported by the sample's own reads, every junction that no read crosses is left as an explicit gap, and every plastome receives a structural verdict. This manual describes installation, inputs, the method with its equations, the outputs, the interpretation of results, and two simulated test cases.

**Contents.**
[1. Overview](#1-overview) ·
[2. Installation](#2-installation) ·
[3. Requirements and Dependencies](#3-requirements-and-dependencies) ·
[4. Preparing Inputs](#4-preparing-inputs) ·
[5. Running GapSealer](#5-running-gapsealer) ·
[6. Method](#6-method) ·
[7. Outputs](#7-outputs) ·
[8. Interpreting Results](#8-interpreting-results) ·
[9. Test Cases](#9-test-cases) ·
[10. Recommendations](#10-recommendations) ·
[11. Troubleshooting](#11-troubleshooting) ·
[12. Version History](#12-version-history) ·
[13. Citation and References](#13-citation-and-references)

---

## 1. Overview

Plastomes are now routinely recovered from the off target reads of target capture experiments, such as Angiosperms353 (1), and from genome skims of herbarium specimens. Such libraries are difficult to assemble. Postmortem fragmentation yields inserts that are often shorter than a single read, deamination alters bases near fragment ends, PCR duplicates inflate apparent depth, and plastid depth is frequently below 20×. Organelle assemblers such as GetOrganelle (2) then stop at junctions where no read survives, at short repeats, and at rearrangements, and a common remedy is to finish the plastome by a consensus guided by a reference. That consensus copies the reference wherever reads are missing, so the result appears complete while carrying sequence that the sample never contributed, and a rearrangement absent from the reference is forced into the reference's gene order.

GapSealer takes the opposite position. Reads decide every base and every join, the reference orders only pieces that no read connects, and a junction without read support becomes a gap of fixed length rather than a guess. GapSealer recruits plastid reads, assembles them twice with SPAdes (3), removes copies of plastid DNA from the nuclear and mitochondrial genomes by depth and alignment, extends contig ends from soft clipped reads, joins contigs only by exact overlaps or read walks, locates the inverted repeat (IR) edges from the reads themselves, polishes with evidence pooled across both IR copies, and closes with a quality verdict and a recommendation between its own plastome and any earlier one (Fig. 1).

![GapSealer workflow](figures/workflow_figure.png)

**Figure 1. The GapSealer v1.0 workflow.** Reads from a sample sheet are cleaned with fastp (stage 0); reads from a KASVIO run arrive cleaned. A reference is chosen (a), plastid reads are recruited and assembled (b), contig ends are extended (c), and contigs pass a plastid test (d) before they are joined only where reads cross the junction (e). IR edges are placed from clipped reads (f), the circle is built around the IR (g), polished (h), and assessed (i). Equation numbers refer to [Section 6](#6-method).

GapSealer runs in two modes. In **sheet mode**, the default and the mode for general use, each sample is described by one line of a tab separated sample sheet that names its reads and, optionally, seed contigs, a reference, and an earlier plastome. In **KASVIO mode**, GapSealer runs as a second pass on a finished run of KASVIO, the plastome pipeline for herbarium samples on CSC's Roihu supercomputer, and takes its cleaned reads, GetOrganelle contigs, HybPiper (4) supercontigs and nearest reference from KASVIO's results folder.

## 2. Installation

GapSealer is a Snakemake workflow (5) with Python and Bash scripts, started through one command, `gapsealer`. It needs no compilation. Three installation routes are described below, and all three run the same code.

### 2.1 Workstation or Server (Portable Installation)

The portable installation uses a conda environment built from `envs/gapsealer.yml`, which holds every tool that GapSealer calls together with Snakemake.

```bash
git clone https://github.com/Pangolin69/GapSealer.git
cd GapSealer
mamba env create -f envs/gapsealer.yml        # or: conda env create -f envs/gapsealer.yml
conda activate gapsealer
export PATH="$PWD:$PATH"                       # puts the gapsealer command on PATH
gapsealer check                                # lists every tool and its version
gapsealer test                                 # runs both simulated test cases (about 1 min)
```

Micromamba serves equally well (`micromamba create -f envs/gapsealer.yml`). The tests complete in about one minute on two cores with 6 GB of memory.

### 2.2 CSC Roihu

On Roihu, the tools are installed once into a containerized conda environment with Tykky, and Snakemake comes from CSC's module. Run the installer on a login node, giving your project.

```bash
cd /projappl/project_2010900
git clone https://github.com/Pangolin69/GapSealer.git
cd GapSealer
bash platforms/csc_roihu/install_roihu.sh project_2010900
```

The installer builds `/projappl/<project>/gapsealer_env` from `platforms/csc_roihu/gapsealer_tykky.yml`, tests every tool, and prints the `tool_bin` line for the configuration. Two configurations are provided in `platforms/csc_roihu`. The file `config_kasvio.yaml` runs GapSealer on a KASVIO results folder, and `config_sheet.yaml` runs it on reads listed in a sample sheet. Copy the appropriate file into a run folder as `config.yaml`, set `tool_bin` and, for KASVIO mode, `kasvio_results`, and submit the batch script from that folder.

```bash
mkdir -p /scratch/project_2010900/$USER/PAFTOL_CP/gapsealer_run
cd /scratch/project_2010900/$USER/PAFTOL_CP/gapsealer_run
cp /projappl/project_2010900/GapSealer/platforms/csc_roihu/config_kasvio.yaml config.yaml
export GAPSEALER_HOME=/projappl/project_2010900/GapSealer
bash $GAPSEALER_HOME/platforms/csc_roihu/scan_results.sh      # optional: list the samples KASVIO left open
sbatch $GAPSEALER_HOME/platforms/csc_roihu/run_gapsealer_roihu.sh
```

The batch script requests 32 cores, 64 GB and 24 h on the `small` partition. With eight threads per step, four samples run side by side. These values are a starting point. After the first run, `seff <jobid>` reports what the job used, and lowering the request to that use plus a margin keeps CSC job efficiency high.

### 2.3 Other Slurm Clusters

`platforms/slurm/run_gapsealer_slurm.sh` runs GapSealer within one allocation on any Slurm cluster. It activates the conda environment named `gapsealer` (or the one given in `GAPSEALER_ENV`), finds GapSealer through `GAPSEALER_HOME` or the `PATH`, and passes its options to `gapsealer run`. Edit the account and partition lines before the first submission. Running within one allocation is the simplest and the most efficient choice for up to a few hundred samples, because the per sample steps last minutes and would otherwise wait in the queue individually. Snakemake's own Slurm executor (`gapsealer run -- --executor slurm --jobs 50`, with the `snakemake-executor-plugin-slurm` package installed) distributes steps as separate jobs where a site prefers it.

### 2.4 Verifying an Installation

`gapsealer check` lists each tool with its version and reports any that are missing, and `gapsealer test` runs the two simulated test cases of [Section 9](#9-test-cases) and compares each plastome with the simulated truth. Both commands should complete without error before GapSealer is used on real data.

![gapsealer check and gapsealer test](figures/screenshot_check_test.png)

**Figure 2.** Output of `gapsealer check` and `gapsealer test` on a correctly installed system.

## 3. Requirements and Dependencies

GapSealer runs on Linux with Python 3.10 or later; it was developed and tested on Linux, and macOS is not supported in this version. Memory is governed by the SPAdes step (`assembly.spades_mem_gb`), which assembles only the recruited plastid reads, and run time grows with the number of reads mapped in recruitment, extension and polishing. Each simulated test sample ran in less than a minute on two cores with at most 6 GB per step; on real data, the resource use of a first run (reported by `seff` on Slurm) is the best guide to sizing later runs.

| Tool | Version tested | Minimum | Used for | Reference |
|---|---|---|---|---|
| Python, with pysam and NumPy | 3.12, pysam 0.24.1 | 3.10, pysam 0.22 | all scripts, alignment parsing | |
| Snakemake | 9.27.2 (Roihu module 9.14.0) | 8 | workflow | (5) |
| fastp | 1.4.0 | 0.23 | read cleaning and merging (sheet mode) | (6) |
| minimap2 | 2.31 | 2.26 | recruitment, placement, read mapping | (7) |
| SPAdes | 4.3.0 | 3.15 | two rounds of assembly | (3) |
| SeqKit | 2.14.0 | 2.4 | read extraction | (8) |
| BWA | 0.7.19 | 0.7.17 | polishing and final mapping (BWA-MEM) | (9) |
| SAMtools | 1.25 | 1.16 | sorting, depth, duplicate marking | (10) |
| BLAST+ | 2.17.0 | 2.12 | IR detection, orientation, gene map | (11) |
| Mash | 2.3 | 2.3 | reference ranking (optional) | (12) |

The protein and RNA genes of *Nicotiana tabacum* (GenBank Z00044) and the tobacco plastome itself are shipped in `workflow/resources` and serve as the gene map's query set and as the default fallback reference.

## 4. Preparing Inputs

### 4.1 Sample Sheet

`gapsealer init <folder>` copies a configuration and a sample sheet template into a new run folder. The sample sheet is tab separated with one line per sample, and lines that begin with `#` are ignored. Paths are read relative to the folder that holds the sheet.

| Column | Required | Content |
|---|---|---|
| `sample` | yes | sample name (letters, digits, `_`, `.` and `-`) |
| `r1`, `r2` | yes | paired reads, FASTQ, gzipped or not |
| `se` | no | unpaired or merged reads |
| `seeds` | no | contigs from an earlier assembly (GetOrganelle, SPAdes, NOVOPlasty); several files separated by `;` |
| `reference` | no | the nearest complete plastome known (FASTA); when empty, `fallback_reference` is used |
| `prior` | no | an earlier plastome of the same sample, for comparison and recommendation |

```text
sample	r1	r2	se	seeds	reference	prior
Solanum_x	reads/Solanum_x_R1.fq.gz	reads/Solanum_x_R2.fq.gz			refs/Solanum_lycopersicum.fasta
Physalis_y	reads/Physalis_y_R1.fq.gz	reads/Physalis_y_R2.fq.gz		go/Physalis_y.fasta	refs/Physalis_peruviana.fasta	draft/Physalis_y.fasta
```

Raw reads are cleaned with fastp (6) unless `trim.run` is false. Adapters are detected from read overlap, poly G tails and low quality 3′ ends are removed, reads shorter than 30 bp are discarded, and overlapping pairs are merged. Merging matters for herbarium material, because short inserts are read through into the adapter and most pairs overlap completely. Merged reads and orphans are passed on as unpaired reads.

Seed contigs are optional but useful. They join the recruitment bait and add sequence that SPAdes misses, and any assembly of the same reads may serve. A reference is likewise optional, although a close one improves recruitment and orders the pieces that reads cannot connect. Without one, GapSealer uses tobacco, which recruits plastid reads adequately across angiosperms but orders unlinked pieces only by tobacco's gene order.

### 4.2 KASVIO Mode

In KASVIO mode (`input_mode: kasvio`), GapSealer locates each input in a KASVIO results folder through the path templates in `inputs`, in which `{kasvio}` stands for `kasvio_results` and `{sample}` for the sample name. With `samples: auto` it selects every sample whose KASVIO plastome contains N or is missing. `platforms/csc_roihu/scan_results.sh` writes a sample list in which each line carries KASVIO's status; with `sample_list.use: true`, GapSealer runs exactly the uncommented lines.

### 4.3 Choosing the Reference

By default each sample is assembled against the reference named in its sheet line (or by KASVIO). A wider choice is enabled by any of three settings under `reference_choice`. `closed_priors` adds the closed (N free) prior plastomes of the run as candidates, `plastomes` adds a folder or list of further plastomes in GenBank or FASTA format, and `tree` supplies a phylogeny whose tips name samples and candidates. With a tree, the candidate in the smallest clade shared with the sample is chosen, because a sister lineage inherits more of the plastome's arrangement than a more distant relative; ties are broken by patristic distance. Names are matched to tips by species and then by genus, tolerating misspellings, and `aliases` and `map` resolve the remaining cases. Without a tree, for a sample that the tree lacks, or for a tie, Mash (12) ranks the candidates by k-mer identity to the sample's reads. The next two candidates join the recruitment bait, and each sample's ranking is written to `samples/<sample>/00_reference/reference_ranking.tsv`. `workflow/scripts/fetch_ncbi_plastomes.sh` downloads the complete plastomes of a taxon from NCBI for this purpose.

### 4.4 Configuration Reference

All settings are documented in `config/config.yaml`. The settings that change results are listed below with their defaults and the equation they enter.

| Setting | Default | Meaning | Eq. |
|---|---|---|---|
| `assembly.min_depth_fraction` | 0.25 | segments below this fraction of the median plastid depth are dropped | 1 |
| `assembly.extension_rounds` | 4 | rounds of contig end extension | 2 |
| `assembly.extension_min_reads` | 2 | reads needed to add a base at a contig end | 2 |
| `scaffold.foreign_depth` | 0.4 | unaligned stretches below this fraction of plastid depth are cut out | 3 |
| `scaffold.repeat_depth` | 1.5 | unaligned contigs above this multiple of plastid depth are kept as repeats | 4 |
| `scaffold.min_overlap` | 20 | shortest exact overlap accepted as a join | 6 |
| `scaffold.walk_min_reads` | 2 | reads that must support every step of a read walk | 7 |
| `scaffold.walk_max` | 1500 | longest read walk (bp) | |
| `scaffold.gap_n` | 100 | N written at a junction that no read crosses | 9 |
| `scaffold.close_identity` | 0.97 | identity from which the reference decides order and orientation | 15 |
| `polish.max_nm`, `polish.max_clip` | 2, 20 | mismatches and soft clipped bases allowed in a polishing read | 17 |
| `polish.min_depth`, `polish.min_fraction` | 3, 0.667 | evidence needed to change a base | 18 |

## 5. Running GapSealer

### 5.1 Commands

```bash
gapsealer init myrun          # config.yaml and samples.tsv templates in ./myrun
cd myrun                      # edit samples.tsv, and config.yaml if needed
gapsealer run -n              # dry run: lists the steps for each sample
gapsealer run -j 16           # run on 16 cores
gapsealer status -w           # follow a run from another terminal (refreshes every 20 s)
```

`gapsealer run` accepts `-c` for another configuration, `-j` for cores, `-m` for memory in megabytes, and passes any further option to Snakemake after `--`. A run that stops can be started again with the same command; finished steps are kept and only the remainder is run. Each run is logged in `logs/` and in Snakemake's own log, from which `gapsealer status` reports progress per step, the jobs running, and any that failed (Fig. 3).

![A GapSealer run](figures/screenshot_run.png)

![gapsealer status](figures/screenshot_status.png)

**Figure 3.** The start banner and progress bar of `gapsealer run` (top) and the status screen of a finished run (bottom). Colors are shown in a terminal and switched off in log files or with `GAPSEALER_COLOR=0`.

### 5.2 Resources

Each sample passes through eight steps (nine with read cleaning). Threads and memory per step are set under `threads` and `memory_mb`, and Snakemake runs as many samples side by side as the cores and the memory given to `gapsealer run` allow. On the simulated test cases, a complete sample took 19 s and 37 s on two cores.

## 6. Method

The stages below follow Fig. 1. Equations use the default values of [Section 4.4](#44-configuration-reference); each value can be changed in the configuration.

### 6.0 Read Cleaning (Sheet Mode)

Reads are cleaned with fastp (6) by adapter detection from pair overlap, poly G trimming, a sliding window quality cut at the 3′ end (mean Phred 20) and a minimum length of 30 bp, and overlapping pairs are merged. Merged and orphan reads continue as unpaired reads. Because degraded DNA yields short reads after merging, the largest SPAdes k-mer is held below 0.9 of the median read length, taken over paired and unpaired reads together, and SPAdes assembles unpaired reads alone when fewer than 50 pairs remain.

### 6.1 Reference and Recruitment (Stages a and b)

The reference is rotated to the order LSC, IRb, SSC, IRa by BLASTN self alignment, with *ndhF* next to IRb and *rbcL* on the plus strand. Seed contigs are split at runs of ten or more N, and pieces of 200 bp or more form the seed set *S*. Reads are recruited by mapping all reads with minimap2 (7) in short read mode against the bait *B* = {reference} ∪ *E* ∪ *S*, where *E* holds the next ranked candidates and any extra bait, and every read with a primary alignment is kept. The recruited reads are assembled with SPAdes (3) in isolate mode. Contigs of 200 bp or more, together with *S*, bait a second round of recruitment and assembly, and segments of the second assembly graph of 500 bp or more that align to *B* over at least 300 bp are kept.

Copies of plastid DNA in the nuclear and mitochondrial genomes also align to the bait, but they are assembled at a fraction of plastid depth. A segment *s* with SPAdes k-mer depth *d*(*s*) is therefore kept only if

```math
d(s) \;\ge\; f\,\tilde{d}, \qquad \tilde{d} = \mathrm{median}_{\ell}\bigl\{\, d(s') : |s'| \ge 1\ \mathrm{kb} \,\bigr\}, \qquad f = 0.25 \qquad (1)
```

where the median is weighted by segment length. Seed contigs that the kept segments cover over less than half their length are added to the contig set.

### 6.2 Contig End Extension (Stage c)

Contig ends are extended in four rounds from the reads that run off them. In each round all reads are mapped to the contigs, and a read contributes to an end if it aligns over at least 40 bp with *NM* ≤ 0.04 *L*<sub>a</sub> + 1 (where *L*<sub>a</sub> is the aligned length), reaches within 3 bp of the end, and carries at least 10 soft clipped bases beyond it. With *n*<sub>i</sub> the number of such reads that reach position *i* beyond the end and *c*<sub>i</sub>(*b*) the number that show base *b* there, base *b* is added at position *i* if

```math
n_i \;\ge\; m \quad\text{and}\quad \frac{\max_b c_i(b)}{n_i} \;\ge\; 0.75, \qquad m = 2 \qquad (2)
```

and the extension of that end stops at the first position that fails either condition. An end that reaches a repeat boundary, where reads from two different flanks disagree, therefore stops rather than choosing a flank.

### 6.3 Plastid Test and Redundant Contigs (Stage d)

SPAdes can join nuclear or mitochondrial DNA to a plastid contig through a short insert of plastid origin, and plastid copies from other genomes can survive the filter of Eq. 1. Before any join, all reads are mapped to the contigs of 500 bp or more, and each contig is aligned to the reference plastomes (minimap2 `asm20`, alignments of 150 bp or more). With $\tilde{P}$ the median read depth over the aligned bases of contigs of 2 kb or more, a stretch *U* of consecutive unaligned bases is cut out as foreign if

```math
|U| \;\ge\; 800\ \mathrm{bp} \quad\text{and}\quad \bar{d}(U) \;<\; 0.4\,\tilde{P} \qquad (3)
```

where $\bar{d}(U)$ is its mean read depth. Pieces left between cuts are discarded when shorter than 500 bp, or shorter than 2 kb and also below 0.4 $\tilde{P}$. Plastid tandem repeats, such as the *accD* repeat domain of the Goetzeoideae (Solanaceae), align to no reference but are deep, whereas nuclear repeats are deep only when all reads are mapped. A contig of which less than half aligns to a reference is therefore kept as a plastid repeat only if it is deep in read depth and also in SPAdes k-mer depth κ, which derives from the plastid recruited reads alone,

```math
\bar{d}(c) \;\ge\; 1.5\,\tilde{P} \quad\text{and}\quad \kappa(c) \;\ge\; 1.5\,\tilde{\kappa} \qquad (4)
```

where $\tilde{\kappa}$ is the length weighted median k-mer depth of the contigs of 2 kb or more that are at least half aligned. Any other mostly unaligned contig is kept only if reads link both of its ends to other contigs ([Section 6.4](#64-joins-supported-by-reads-stage-e)). Everything set aside is written to `foreign.fa`.

A contig is then removed as redundant when longer contigs together cover it, so that partial copies are not placed twice. With minimap2 self alignment (`asm10`, blocks of 100 bp or more at 97% identity or more), contig *c* is dropped if

```math
\Bigl|\, \bigcup_{c' :\, |c'| > |c|} \mathrm{aln}(c, c') \,\Bigr| \;\ge\; 0.9\,|c| \qquad (5)
```

where aln(*c*, *c*′) is the part of *c* covered by alignments to *c*′.

### 6.4 Joins Supported by Reads (Stage e)

Each contig has two ends. An end *X* is written as the sequence that leaves its contig, read outward, and an end *Y* as the sequence that enters its contig. Two ends are linked when reads show that they are adjacent, in one of three ways. An **exact overlap** is the longest suffix of *X* that equals a prefix of *Y*,

```math
\mathrm{ov}(X, Y) \;=\; \max\bigl\{\, k \ge k_{\min} : X_{|X|-k+1\,..\,|X|} = Y_{1..k} \,\bigr\}, \qquad k_{\min} = 20 \qquad (6)
```

searched within the first 800 bp of *Y* (3 kb when neighboring pieces are joined later). Because contig ends have already been extended, most true junctions appear as overlaps of 100 bp or more.

A **read walk** starts from the last 150 bp of an end without an overlap partner. At each step GapSealer collects every read that contains the terminal 31-mer of the growing sequence, or its reverse complement, and keeps a read if its part upstream of the k-mer differs from the sequence at no more than max(2, 0.03 *n*) of its *n* shared positions. The bases that these reads carry beyond the k-mer are added column by column, and column *j* is accepted if

```math
n_j \;\ge\; m_w \quad\text{and}\quad \frac{\max_b c_j(b)}{n_j} \;\ge\; 0.8, \qquad m_w = 2 \qquad (7)
```

The walk stops at the first conflicting column, when fewer than two reads remain, or after 1.5 kb. The walk *W* reaches another end *Y* if a 31-mer taken from the first 500 bp of *Y*, at offsets *i* = 0, 15, 30, and so on, occurs at a position *p* in *W* and the two sequences agree beyond it,

```math
W_{p\,..\,p+30} = Y_{i\,..\,i+30} \quad\text{and}\quad \frac{1}{n}\sum_{t=0}^{n-1} \mathbf{1}\bigl[\,W_{p+t} = Y_{i+t}\,\bigr] \;\ge\; 0.95, \qquad n = \min\bigl(|W| - p,\; |Y| - i,\; 300\bigr) \qquad (8)
```

If the match lies within the 150 bp seed (*p* ≤ 150), no read has added a base and the two ends simply overlap at 95% identity or more; the join is then recorded as a **near overlap**. Every link is stored as a triple (*t*<sub>l</sub>, β, *t*<sub>r</sub>), and joining a left sequence *L* to a right sequence *R* gives

```math
J(L, R) \;=\; L_{1\,..\,|L| - t_l} \;\oplus\; \beta \;\oplus\; R_{t_r + 1\,..\,|R|} \qquad (9)
```

where ⊕ denotes concatenation. An exact overlap is (0, ∅, ov), a walk or near overlap is (150, *W*<sub>1..p−1</sub>, *i*), and a junction without either becomes a gap, (0, N<sub>100</sub>, 0). Each junction, its type, and its evidence are written to `joins.tsv`.

### 6.5 IR Edges From the Reads (Stage f)

IR boundaries move between relatives by kilobases, so the reference provides only a first estimate *c* of each edge. At a true IR edge, reads from the other IR copy run on into different sequence, align up to the edge, and are soft clipped there, so that clipped read ends accumulate at a single base. All reads are mapped to the chain that holds the IR, and a position *p* within 20 kb of *c* is a candidate IR start if

```math
n(p) \;\ge\; \max\bigl(4,\; 0.12\,\tilde{P}\bigr), \quad m(p) \;<\; 0.8\,n(p), \quad \bar{d}_{\mathrm{IR}}(p) \;\ge\; 1.5\,\tilde{P}, \quad \tau(p) \;\ge\; 0.5 \qquad (10)
```

where *n*(*p*) is the number of reads whose alignment starts at *p* after 20 or more soft clipped bases, *m*(*p*) is the largest pile of clips in the opposite direction within 300 bp (a local artifact or a duplicate stack produces both), $\bar{d}_{\mathrm{IR}}(p)$ is the mean depth over the 3 kb on the IR side, and τ(*p*) is the fraction of clipped tails (adapter removed, 30 bp or longer, at least two) that share a 25-mer with the assembly or a reference. The last condition ensures that the reads run on into plastid sequence rather than into adapter or foreign DNA. An IR end is found in the same way from clipped read ends. The edge is the candidate with the largest pile, discounted by its distance from *c*,

```math
\hat{p} \;=\; \arg\max_{p}\; n(p)\, e^{-|p - c| / 8\ \mathrm{kb}} \qquad (11)
```

Depth near *c* restricts the candidates further. When the outer side is already at 1.6 $\tilde{P}$ or more over 2 kb, the IR continues beyond *c*, and candidates more than 1.5 kb from *c* are accepted only on that side; when the inner side is below 1.5 $\tilde{P}$, the IR stops short of *c*, and distant candidates are accepted only inside. Without any candidate, GapSealer takes the nearest depth step within 1.5 kb of *c* (a 400 bp mean of 1.6 $\tilde{P}$ or more on the IR side, 1.35 $\tilde{P}$ or less on the other side, and a ratio of at least 1.4). If the outer side is already at double depth, the IR runs on to the chain end, as in an IR expansion, and otherwise the reference position is kept. The scaffold log records which rule placed each edge.

### 6.6 Chains and the Circle (Stage g)

Let *P*(*X*) be the set of ends linked to end *X*. Two contigs are chained, independently of any reference, wherever the link between them is unique in both directions,

```math
X \sim Y \;\iff\; P(X) = \{Y\} \;\wedge\; P(Y) = \{X\} \qquad (12)
```

so that a rearranged block that reads hold together stays together. Ends at repeat boundaries, above all the IR ends, have two partners and remain open. Chains are aligned to the reference and placed by their longest alignment. A chain whose alignments to the reference IRb cover at least 3 kb holds the collapsed IR, often with single copy flanks; it is cut at every IR edge lying 1 kb or more within it, and each single copy piece keeps min(1 kb, |IR|/4) of IR so that it rejoins the IR by exact overlap. A chain that no read links to anything, and whose reference span is at least 80% covered by longer chains, is set aside in `unplaced.fa`. The IR chain is the single chain of 5 kb or more that is either an IR piece cut at edges found in the reads or that aligns mostly within the reference IRb,

```math
|c| \;\ge\; 5\ \mathrm{kb} \quad\text{and}\quad \frac{A\bigl(c \cap \mathrm{IRb}_{\mathrm{ref}}\bigr)}{A(c)} \;\ge\; 0.7 \qquad (13)
```

where *A* is aligned length; a piece cut at edges found in the reads is preferred, because a reference with an expanded IR also covers single copy genes of the sample. Its depth is then checked by mapping all reads to the IR chain together with the single copy chains. With $\bar{d}(x)$ the mean depth in a 500 bp window centered on *x* and $\tilde{d}_{\mathrm{sc}}$ the median depth of the single copy chains, each end of the IR chain is trimmed back in steps of 50 bp, over at most a third of the chain and only where at least 1 kb would be removed, while

```math
\bar{d}(x) \;<\; 1.25\,\tilde{d}_{\mathrm{sc}} \qquad (14)
```

The trimmed sequence becomes a single copy flank that carries 1 kb of IR. Conversely, a neighboring chain that begins or ends with a contig of 1 kb or more at 1.5 to 3 times the median SPAdes depth, within 5 kb of the IR on the reference, passes that contig to the IR, so that both IR copies hold it.

The weight given to the reference depends on its similarity to the sample. The chains are aligned to it (minimap2 `asm20`), and over the alignment blocks *b* of 1 kb or more, with *M*<sub>b</sub> matching bases in a block of length ℓ<sub>b</sub>, the identity is

```math
I \;=\; \frac{\sum_b M_b}{\sum_b \ell_b}, \qquad \text{close reference} \iff I \ge 0.97 \qquad (15)
```

With a close reference, a read link that jumps far along the reference is a repeat artifact rather than a rearrangement, so the reference orders and orients the chains and read links may join only neighbors. Below 0.97, read links decide and the reference orders only the pieces that no read connects, so that rearrangements supported by reads are retained. The plastome is assembled as *L* ⊕ IRb ⊕ *S* ⊕ rc(IR). Both ends of the LSC are linked to one end of the IR chain and both ends of the SSC to the other, so the IR links name the first and the last chain of each region. Each region is walked from its first chain, and at every end the next chain is one that reads link to, preferring the orientation that follows the reference and then the smallest distance along it,

```math
\delta(a, b) = (b - a) \bmod |\mathrm{ref}|, \qquad \mathcal{C}(x) = \bigl\{\, y \in P(x) : \delta(a_x, a_y) \le \min_{z} \delta(a_x, a_z) + 3\ \mathrm{kb} \,\bigr\} \qquad (16)
```

where *a* and *b* are the reference anchors of the current and the candidate chain and the minimum runs over the chains not yet used. With a close reference only the linked chains in 𝒞(*x*) may follow; with a distant reference every linked chain may. Only where no read links on does the reference choose the next chain, and that junction becomes a gap. The LSC is always walked in the reference direction, because its first chain may itself be inverted, as is the *trnQ* to *rpoB* block of the Goetzeoideae. The four junctions around the IR copies are tested like any other, and the circle is closed by the same test between its last and its first bases. When no single IR chain exists, GapSealer walks all chains along the reference in the single IR frame, locates the collapsed IR as the run of 50 bp bins with $\bar{d}$ ≥ 1.5 $\tilde{d}_{\mathrm{sc}}$ (at least 5 kb long, merged across dips of up to 1.5 kb), refines its edges to the strongest depth step within 1 kb, and appends its reverse complement as IRa.

### 6.7 Standardization and Polishing (Stage h)

The circle is first standardized. The IR is found by BLASTN self alignment, merging collinear inverted blocks across breaks of up to 400 bp so that a gap within the IR does not split it. The sequence is rotated to LSC, IRb, SSC, IRa, the SSC is reversed if needed to place *ndhF* next to IRb, and the circle is reversed if *rbcL* lies on the minus strand. General purpose polishers follow reads from copies of plastid DNA elsewhere in the genome, so GapSealer polishes from near perfect alignments only. All reads are mapped with BWA-MEM (9), and a read is used if

```math
L_a \ge 50 \;\wedge\; NM \le 2 \;\wedge\; \textstyle\sum \mathrm{softclip} \le 20 \qquad (17)
```

For a position *i* in IRb, the counts at *i* are pooled with the complemented counts at its partner position μ(*i*) = *a*<sub>2</sub> − (*i* − *b*<sub>1</sub>) in IRa, where IRb spans *b*<sub>1</sub> to *b*<sub>2</sub> and IRa spans *a*<sub>1</sub> to *a*<sub>2</sub>. With *ĉ*<sub>i</sub>(*b*) the pooled count of base *b* and *D*<sub>i</sub> = Σ<sub>b</sub> *ĉ*<sub>i</sub>(*b*), the base at *i* is replaced by *b*′ = argmax *ĉ*<sub>i</sub> if

```math
D_i \ge 3 \quad\text{and}\quad \frac{\hat{c}_i(b')}{D_i} \ge \tfrac{2}{3}, \qquad \hat{c}_i(b) = c_i(b) + c_{\mu(i)}(\bar{b}) \qquad (18)
```

where $\bar{b}$ is the complement of *b*, and the partner position receives the complement, so that the two IR copies remain identical. Polishing is repeated for up to three rounds, until a round changes nothing, and the result is standardized once more. Because a deaminated base is supported by few reads among many, the majority rule of Eq. 18 also removes the C to T and G to A changes that accumulate at fragment ends in herbarium DNA.

### 6.8 Duplicates, Depth and Quality (Stage i)

Reads are mapped once more to the final plastome, PCR duplicates are marked with SAMtools (10) (`collate`, `fixmate -m`, `sort` and `markdup` for pairs, `markdup -s` for unpaired reads), and every depth value, table and coverage plot excludes them. With *d*(*x*) the deduplicated depth at position *x* and $\tilde{d}$ its median over called bases, two kinds of region are flagged,

```math
\mathcal{L} = \bigl\{\, \text{runs} \ge 5\ \mathrm{bp} : d(x) \le 2 \,\bigr\}, \qquad \mathcal{H} = \bigl\{\, \text{runs} \ge 50\ \mathrm{bp} : d(x) > 5\,\tilde{d} \,\bigr\} \qquad (19)
```

where runs within 150 bp of a gap are excluded from 𝓛. Stretches in 𝓗 mark collapsed repeats or copies of plastid DNA from other genomes whose true length or copy number short reads cannot resolve. Genes are mapped by TBLASTN and BLASTN (11) against the protein and RNA genes of *N. tabacum* to check completeness; this map is not an annotation.

Every plastome then receives a verdict, because an assembly can be accurate base by base and still be wrong in structure. Three measurements enter it. The first is sequence repeated outside the IR, from a minimap2 self alignment (`asm10`, blocks of 1 kb or more), excluding the IR pair, copies less than 2 kb apart (tandem repeats), and, of each remaining pair, counting the copy outside the IR or else the later copy. Blocks *B* with identity ι<sub>B</sub> are divided by the similarity of their copies,

```math
R_{\mathrm{near}} = \Bigl|\, \bigcup_{\iota_B \ge 0.95} B \,\Bigr|, \qquad R_{\mathrm{div}} = \Bigl|\, \bigcup_{0.80 \le \iota_B < 0.95} B \;\setminus\; \bigcup_{\iota_B \ge 0.95} B \,\Bigr| \qquad (20)
```

A piece that the assembly placed twice has two identical copies and counts in *R*<sub>near</sub>; nuclear or mitochondrial copies left in place, and genuine dispersed repeats such as an IR fragment next to an inversion breakpoint, count in *R*<sub>div</sub>. The second measurement, made only with a close reference (Eq. 15), is the number of order jumps. The plastome is cut into 2 kb windows with fewer than 100 N, and the windows that map uniquely to the reference (minimap2 `asm10`, MAPQ 30 or more, 1 kb or more) give positions *r*<sub>k</sub> and strands *s*<sub>k</sub> on the reference with its IRs removed, a single copy circle of length *T*. Between consecutive windows,

```math
J = \sum_k \mathbf{1}\Bigl[\, s_k \ne s_{k+1} \;\vee\; \min\bigl\{ (r_{k+1} - r_k) \bmod T,\; (r_k - r_{k+1}) \bmod T \bigr\} > 10\ \mathrm{kb} \,\Bigr] \qquad (21)
```

The third measurement is the gene map, which must recover twelve core genes (*rbcL*, *psbA*, *matK*, *ndhF*, *ycf1*, *rpoB*, *rpoC1*, *rpoC2*, *atpA*, *psaA*, *psaB*, *ycf2*) over at least 60% of their length. The conditions are listed in [Section 8](#8-interpreting-results).

Finally GapSealer recommends which plastome to use. With *C* the called (non N) bases of its plastome and *C*<sub>p</sub> those of the prior plastome, only unique sequence counts as a gain, so that a piece placed twice does not appear as progress,

```math
\text{use} = \begin{cases} \text{GapSealer} & \text{verdict} \ne \text{fail} \;\wedge\; C - R_{\mathrm{near}} \ge C_p \\ \text{prior} & \text{otherwise} \end{cases} \qquad (22)
```

Without a prior plastome, GapSealer's plastome is recommended unless it fails, in which case it is marked for checking by hand.

## 7. Outputs

### 7.1 Folder Layout

```text
GapSealer_Results/[run_name/]
├── final/                         one set of files per sample
│   ├── <sample>_GapSealer.fasta   the plastome (LSC, IRb, SSC, IRa; gaps as 100 N)
│   ├── <sample>_gaps.tsv          each gap, its region, the genes it touches, 60 bp flanks
│   ├── <sample>_joins.tsv         each junction, how it was made, and its evidence
│   ├── <sample>_gene_table.tsv    gene map against the tobacco gene set
│   ├── <sample>_genes.gff3        the same as GFF3, for a genome browser
│   ├── <sample>_low_confidence_regions.tsv   stretches flagged by Eq. 19
│   └── <sample>_coverage.pdf      deduplicated depth with regions and gaps
├── summary/
│   ├── GapSealer_summary.tsv      one row per sample (Section 7.2)
│   ├── GapSealer_plastomes.fasta  all GapSealer plastomes
│   ├── GapSealer_recommended.fasta  the recommended plastome of each sample (Eq. 22)
│   └── GapSealer_coverage_plots.pdf all coverage plots, one page per sample
├── samples/<sample>/00_reads … 05_final   working files of every stage, with logs
├── references/                    candidate references (when reference_choice is on)
├── logs/<step>/<sample>.log       one log per step and sample
└── samples_selected.tsv           the samples run and why
```

The recommended FASTA names each record with the suffix `_GapSealer` or with the prior label (for example `_KASVIO`), so that the source of every plastome remains visible. `samples/<sample>/05_final/<sample>_reads.bam` holds the deduplicated read alignments to the final plastome for inspection in a genome browser.

### 7.2 Summary Table

| Column | Meaning |
|---|---|
| `verdict`, `qc_flags` | pass, check, or fail, and the conditions that set it ([Section 8](#8-interpreting-results)) |
| `use`, `use_because` | the recommended plastome (Eq. 22) and the reason |
| `status` | `closed_circle`, `draft_with_gaps`, `no_IR_resolved`, or `no_assembly` |
| `length`, `gaps`, `N_bases`, `called_bases`, `GC_pct` | size and completeness |
| `LSC`, `IR`, `SSC` | region lengths (bp) |
| `median_depth_dedup`, `duplicate_pct` | plastid depth after duplicate removal, and the duplicate rate |
| `joins_overlap`, `joins_near_overlap`, `joins_walk`, `joins_gap` | junctions by type (Eqs 6 to 9) |
| `polish_changes` | bases changed in each polishing round |
| `low_depth_bp`, `high_depth_runs` | flagged regions (Eq. 19) |
| `genes_found`, `core_genes_missing` | gene map |
| `reference`, `reference_source`, `reference_identity` | the reference used, how it was chosen, and its identity *I* (Eq. 15) |
| `reference_ordered_gaps` | gaps whose neighbors only the reference ordered |
| `ir_boundaries` | how each IR edge was placed |
| `repeated_outside_IR_bp`, `diverged_repeat_bp` | *R*<sub>near</sub> and *R*<sub>div</sub> (Eq. 20) |
| `order_jumps_vs_close_reference` | *J* (Eq. 21), with a close reference only |
| `foreign_stretches_removed`, `unplaced_chains` | sequence set aside by the plastid test and the placement |
| `prior_label`, `prior_length`, `prior_called_bases`, `prior_N_bases`, `called_bases_gain` | comparison with the prior plastome |

### 7.3 Coverage Plot

Each sample's coverage plot shows the deduplicated depth along the final plastome, with the four regions shaded, gaps marked as grey bars, and the mean depth drawn as a line (Fig. 4). Depth should be roughly even within each single copy region and about doubled in the IR, which is assembled once and receives the reads of both copies. A sharp dip to zero away from a gap, a plateau far above the IR level, or a step at a position that is not an IR edge warrants inspection of the reads in that region.

![Coverage plot written by GapSealer](figures/example_coverage_plot.png)

**Figure 4.** The coverage plot that GapSealer wrote for test case 1 ([Section 9](#9-test-cases)). The three dips mark the gaps left where the simulated specimen yielded no reads.

## 8. Interpreting Results

Any single fail condition fails a plastome; otherwise any single check condition flags it for checking; otherwise it passes.

| Verdict | Condition | Usual cause |
|---|---|---|
| fail | *R*<sub>near</sub> ≥ 5 kb | a piece placed twice |
| fail | IR outside 8 to 45 kb | a collapsed or doubled IR |
| fail | length outside 110 to 220 kb | a misassembly or a foreign insert |
| fail | three or more core genes missing | a highly fragmented assembly |
| check | 1 kb ≤ *R*<sub>near</sub> < 5 kb | a short duplicated piece |
| check | *R*<sub>div</sub> ≥ 3 kb | a nuclear or mitochondrial copy left in place, or a genuine dispersed repeat |
| check | *J* ≥ 2 against a close reference | a misjoin, or a rearrangement real enough to deserve verification |
| check | one or two core genes missing | genes within gaps |
| check | gaps ordered only by a distant reference | uncertain order or orientation of the pieces on either side |
| check | no IR resolved | IR edges not found in the reads or the depth |

A verdict of pass establishes that no structural fault was detected; it does not establish that the plastome is complete. A plastome with gaps can pass, and its gaps are then the honest record of what the reads could not show. A check flag directs attention to the region concerned. The relevant junctions are listed in `joins.tsv`, the evidence for the IR edges in the scaffold log, and the reads themselves in `<sample>_reads.bam`. Plastomes that fail, and samples with a plastid depth below about 5×, are candidates for manual curation or for additional sequencing.

## 9. Test Cases

Two samples were simulated from the tobacco plastome (GenBank Z00044) with `tests/simulate/simulate_case.py`, which uses fixed random seeds and so regenerates identical reads. Both are shipped in `tests/`, each with its sample sheet, a configuration sized for a laptop (two threads, at most 6 GB per step), the simulated truth, and the expected outcome. `gapsealer test` runs both, aligns each plastome to its truth with `tests/evaluate.py`, and compares the result with `expected/expected.json`. `gapsealer test --simulate` regenerates the reads first.

### 9.1 Test Case 1, A Degraded Herbarium Specimen

**Design.** The sample plastome differed from tobacco by 2% in the single copy regions and 0.4% in the IR, retaining tobacco's structure (155,974 bp; IR 25,357 bp). Fragments were drawn from a log normal distribution with a median of 65 bp, so that most 150 bp reads ran through the adapter into a poly G tail. Deamination was applied to fragment ends (C to T at 5′ ends and G to A at 3′ ends, 6% at the terminal base and declining inward), 25% of fragments were duplicated, and a sequencing error of 0.1% was added. Plastid depth was about 15×. Three stretches of the single copy regions (350, 300, and 400 bp) yielded no fragments, as where degraded DNA is lost. Reads were added from a nuclear genome of 1 Mb at 2×, carrying a 5 kb plastid insertion that is 8% divergent, and from a mitochondrial genome of 150 kb at 3×, carrying a 2 kb plastid insertion that is 5% divergent. In total, 90,938 read pairs were generated (44,332 plastid, 37,978 nuclear, 8,628 mitochondrial). An earlier plastome was supplied for comparison, constructed as a consensus guided by the reference would leave it, with tobacco sequence copied into the three stretches without reads and three further runs of 1,000 N.

```bash
cd tests/case1_herbarium_skim && gapsealer run -j 2
```

**Results.** After cleaning and merging, the median read length was 58 bp, so SPAdes used k-mers of 21 and 33 only, and nearly all reads were assembled as merged reads. GapSealer produced a plastome of 154,614 bp with three gaps of 100 N, one at each stretch without reads (Fig. 5). The IR was 25,357 bp, identical to the simulated IR. All 154,314 called bases aligned to the simulated plastome without a substitution or an indel, so that neither the deaminated fragment ends, nor the duplicates, nor the divergent nuclear and mitochondrial insertions entered the sequence. The plastid test retained all six contigs and removed nothing, because the contaminant segments had already fallen below the depth threshold of Eq. 1. The stretches not covered by the plastome totaled 1,660 bp, against 1,050 bp without reads, because junctions at very low depth on either side of each stretch could not be extended further. Four junctions were closed by reads (three exact overlaps and one near overlap), and three became gaps. The deduplicated median depth was 15×, with 24.2% duplicates. The verdict was pass. GapSealer's plastome held 1,340 more called bases than the earlier plastome and contained no reference sequence, and it was recommended.

![Test case 1](figures/case1_herbarium_skim.png)

**Figure 5. Test case 1, a degraded herbarium specimen.** (*a*) Deduplicated depth along the GapSealer plastome in 500 bp windows, with the regions as GapSealer standardized them and its three gaps (dashed lines). Depth is even within the single copy regions and about doubled in the IR. (*b*) The simulated plastome with its three stretches without reads (gray), the earlier plastome guided by the reference, with sequence copied from tobacco (orange) and runs of N (hatched), and the GapSealer plastome, whose only gaps lie at the stretches without reads. Gaps shorter than 0.45 kb are drawn at that width for visibility.

**Interpretation.** This case represents the samples for which GapSealer was designed, namely short, damaged, duplicated libraries with contamination and local loss of DNA. GapSealer reconstructed 98.9% of the plastome without a single error and declined to invent the remainder. The earlier plastome appears more complete but carries 1,050 bp that the specimen never contributed. Where tobacco differs from the sample within those stretches, any phylogenetic or structural analysis would read the reference rather than the sample.

### 9.2 Test Case 2, A Rearranged Plastome

**Design.** The sample plastome carried a 22 kb inversion in the LSC (tobacco positions 30,001 to 52,000) and an IR expanded by 2.5 kb into the SSC, and it differed from tobacco by 4.5% in the single copy regions and 1% in the IR (158,331 bp; IR 27,815 bp). Reads were simulated at about 40× from fragments with a median of 280 bp, with 8% duplicates and nuclear reads at 1.5×, yielding 29,817 read pairs (24,122 plastid). Tobacco, which has neither rearrangement, was supplied as the reference.

```bash
cd tests/case2_rearranged && gapsealer run -j 2
```

**Results.** GapSealer produced a closed circle of 158,331 bp without gaps, with an LSC of 86,657 bp, an IR of 27,815 bp, and an SSC of 16,044 bp, each identical to the simulated plastome, and with no substitution or indel against it (Fig. 6). The identity to the reference was 0.955, below the threshold of Eq. 15, so read links decided the order of the pieces. The inversion was retained (GapSealer positions 30,050 to 51,956 align to tobacco 30,010 to 51,938 on the opposite strand), and the IR edge at the SSC was placed from 23 clipped reads 2.5 kb beyond the reference edge (Eqs 10 and 11). All four junctions around the IR were closed by overlaps of 212 to 240 bp. The verdict was pass.

![Test case 2](figures/case2_rearranged.png)

**Figure 6. Test case 2, a rearranged plastome.** (*a*) Alignment of the GapSealer plastome to the tobacco reference. The opposite strand block at 30 to 52 kb is the LSC inversion, and the IR (shaded) extends 2.5 kb beyond tobacco's. (*b*) Alignment of the GapSealer plastome to the simulated plastome, which is collinear from end to end; the opposite strand block reflects the two IR copies. Alignment blocks of 1 kb or more (minimap2 `asm20`) are shown.

**Interpretation.** A pipeline that orders contigs by the reference, or fills them from it, would have restored tobacco's gene order and IR boundaries and thereby erased both rearrangements. GapSealer retains rearrangements that reads support, which is the prerequisite for any comparative study of plastome structure in herbarium material.

## 10. Recommendations

**Depth.** In the first application of GapSealer (internal version 1.5) to 55 Solanaceae herbarium samples that KASVIO had left open, the plastomes retained from GapSealer had plastid depths of 14× to 395×. Samples at about 6× to 11× yielded drafts with many gaps or failed, and samples below 5× assembled only 44 to 56 kb. Samples in the lowest range benefit more from additional sequencing than from further assembly.

**References.** A reference from the same genus or tribe improves recruitment and the ordering of unlinked pieces. Where the study group is known to be rearranged, a phylogeny (`reference_choice.tree`) ensures that the reference shares as much of the sample's structure as possible. Plastomes of close relatives can be added to the bait of every sample through `extra_bait`.

**Seeds.** Contigs from any earlier assembly of the same reads (GetOrganelle, SPAdes, NOVOPlasty) can be supplied in the `seeds` column. They are used as bait and fill what SPAdes misses, and they never override read evidence.

**Prior plastomes.** Supplying an earlier plastome in the `prior` column yields a direct comparison and a recommendation for each sample. With `samples: auto`, GapSealer then runs only the samples whose earlier plastome contains N.

**Parameters.** The defaults were set on Solanaceae herbarium material. Lowering `walk_min_reads` to 1 closes more junctions at very low depth at the cost of more erroneous joins, and we do not recommend it for publication. Lowering `close_identity` lets a moderately divergent reference decide the order, which is appropriate only where the group is known to be collinear.

**Reporting.** We recommend that the version of GapSealer, the reference of each sample, and the verdict and number of gaps from `GapSealer_summary.tsv` be reported, and that gaps be retained as N in submitted sequences.

## 11. Troubleshooting

| Symptom | Cause and remedy |
|---|---|
| `status` is `no_assembly` | SPAdes received too few plastid reads. Check `logs/assemble/<sample>.log` for the number of reads recruited, and supply a closer reference or seed contigs. |
| `read files not found` at start | A path in the sample sheet is wrong. Paths are read relative to the sheet's folder. |
| SPAdes fails on k-mer coverage | Reads are shorter than expected. GapSealer caps k at 0.9 of the median read length; `assembly.spades_kmers` can be set lower by hand. |
| Many gaps with high depth | The reference is distant and contigs are short. Supply a closer reference, seeds, or `reference_choice.plastomes`. |
| `check` for diverged repeats | A nuclear or mitochondrial copy may remain. Inspect the region named in `qc_flags` in `<sample>_reads.bam`; if its depth is well below plastid depth, the sequence is foreign. |
| Tykky refuses to build on Roihu | Another Tykky environment is on `PATH`. The installer removes `/projappl` entries from `PATH`; start it in a fresh login shell. |
| A run stops midway | Submit the same command again. Finished steps are kept, and `gapsealer status` lists any failed step with its log. |

## 12. Version History

**1.0.0 (December 2026).** First public release. Version 1.0 contains the method of the internal version 1.5 with the following additions. A sample sheet mode with read cleaning by fastp lets GapSealer run on any reads without KASVIO. The largest SPAdes k-mer now follows the median read length, and SPAdes assembles merged reads alone where few pairs remain, as is common for herbarium inserts shorter than the read length. Read names with `/1` and `/2` suffixes are recognized. A command line interface (`gapsealer init`, `check`, `run`, `status`, `test`) and installations for workstations, CSC Roihu, and other Slurm clusters are provided, together with two simulated test cases. The earlier assembly is named neutrally as the prior plastome, labeled `KASVIO` in KASVIO mode.

The internal versions were 1.3 (the first run on 91 samples), 1.4 (the plastid test, redundancy removal by sequence, IR edges from reads, the dependence on reference identity, and the QC verdict), and 1.5 (repeat contigs required to be deep in k-mer depth as well as in read depth).

## 13. Citation and References

If you use GapSealer, please cite this repository and its version (see `CITATION.cff`), together with the tools it runs.

1. M. G. Johnson et al., A universal probe set for targeted sequencing of 353 nuclear genes from any flowering plant designed using k-medoids clustering. *Syst. Biol.* **68**, 594–606 (2019). [doi:10.1093/sysbio/syy086](https://doi.org/10.1093/sysbio/syy086)
2. J.-J. Jin et al., GetOrganelle: A fast and versatile toolkit for accurate de novo assembly of organelle genomes. *Genome Biol.* **21**, 241 (2020). [doi:10.1186/s13059-020-02154-5](https://doi.org/10.1186/s13059-020-02154-5)
3. A. Prjibelski, D. Antipov, D. Meleshko, A. Lapidus, A. Korobeynikov, Using SPAdes de novo assembler. *Curr. Protoc. Bioinformatics* **70**, e102 (2020). [doi:10.1002/cpbi.102](https://doi.org/10.1002/cpbi.102)
4. M. G. Johnson et al., HybPiper: Extracting coding sequence and introns for phylogenetics from high-throughput sequencing reads using target enrichment. *Appl. Plant Sci.* **4**, 1600016 (2016). [doi:10.3732/apps.1600016](https://doi.org/10.3732/apps.1600016)
5. F. Mölder et al., Sustainable data analysis with Snakemake. *F1000Research* **10**, 33 (2021). [doi:10.12688/f1000research.29032.3](https://doi.org/10.12688/f1000research.29032.3)
6. S. Chen, Y. Zhou, Y. Chen, J. Gu, fastp: An ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* **34**, i884–i890 (2018). [doi:10.1093/bioinformatics/bty560](https://doi.org/10.1093/bioinformatics/bty560)
7. H. Li, Minimap2: Pairwise alignment for nucleotide sequences. *Bioinformatics* **34**, 3094–3100 (2018). [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)
8. W. Shen, S. Le, Y. Li, F. Hu, SeqKit: A cross-platform and ultrafast toolkit for FASTA/Q file manipulation. *PLoS One* **11**, e0163962 (2016). [doi:10.1371/journal.pone.0163962](https://doi.org/10.1371/journal.pone.0163962)
9. H. Li, Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997 (2013). [doi:10.48550/arXiv.1303.3997](https://doi.org/10.48550/arXiv.1303.3997)
10. P. Danecek et al., Twelve years of SAMtools and BCFtools. *GigaScience* **10**, giab008 (2021). [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008)
11. C. Camacho et al., BLAST+: Architecture and applications. *BMC Bioinformatics* **10**, 421 (2009). [doi:10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421)
12. B. D. Ondov et al., Mash: Fast genome and metagenome distance estimation using MinHash. *Genome Biol.* **17**, 132 (2016). [doi:10.1186/s13059-016-0997-x](https://doi.org/10.1186/s13059-016-0997-x)
