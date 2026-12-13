<p align="center">
  <img src="docs/figures/gapsealer_logo.png" alt="GapSealer, sealing gaps from read evidence" width="560">
</p>

# GapSealer

**Plastome assembly from degraded herbarium DNA and shallow genome skims.**

GapSealer assembles, closes, and repairs plastid genomes (plastomes) from the reads of herbarium specimens, from the off target reads of target capture experiments such as Angiosperms353, and from shallow genome skims. It recruits plastid reads, assembles them, removes copies of plastid DNA from the nuclear and mitochondrial genomes, joins contigs only where reads cross the junction, places the inverted repeat (IR) edges where the reads show them, and leaves every other junction as an explicit gap. Each plastome then receives a structural verdict and, where an earlier assembly exists, a recommendation between the two.

Version 1.0.0 · [Manual](docs/MANUAL.md) · [Test cases](#test-cases) · [Citation](#citation)

## Why GapSealer

Herbarium libraries are short, damaged, duplicated, and shallow. Inserts are often shorter than a single read, deamination alters bases near fragment ends, and plastid depth is frequently below 20×. Organelle assemblers then stop at junctions where no read survives, at short repeats, and at rearrangements, and plastomes are commonly finished by a consensus guided by a reference. Such a consensus copies the reference wherever reads are missing, so the result appears complete while carrying sequence that the specimen never contributed, and a rearrangement that the reference lacks is forced into the reference's gene order.

GapSealer is built on the opposite principle. Reads decide every base and every join, the reference orders only the pieces that no read connects, and a junction without read support becomes a gap of 100 N rather than a guess.

![GapSealer workflow](docs/figures/workflow_figure.png)

**Figure 1. The GapSealer workflow.** Reads are cleaned (0), a reference is chosen (a), plastid reads are recruited and assembled twice (b), contig ends are extended (c), contigs pass a plastid test (d) and are joined only where reads cross the junction (e), IR edges are placed from clipped reads (f), the circle is built around the IR (g), polished (h), and assessed (i). Equations are given in the [manual](docs/MANUAL.md#6-method).

## Quick Start

```bash
git clone https://github.com/Pangolin69/GapSealer.git && cd GapSealer
mamba env create -f envs/gapsealer.yml && conda activate gapsealer
export PATH="$PWD:$PATH"
gapsealer test                       # two simulated test cases, about 1 min

gapsealer init myrun && cd myrun     # config.yaml and samples.tsv templates
# list your samples in samples.tsv, then
gapsealer run -j 16
```

The plastomes are written to `GapSealer_Results/final/`, and one row per sample to `GapSealer_Results/summary/GapSealer_summary.tsv`.

## Installation

GapSealer is a Snakemake workflow with Python and Bash scripts, started through one command, `gapsealer`. It requires no compilation, and the three installations below run the same code.

**Workstation or server.** A conda environment built from [`envs/gapsealer.yml`](envs/gapsealer.yml) holds every tool together with Snakemake, as in the quick start above. Micromamba serves equally well. `gapsealer check` lists each tool with its version.

**CSC Roihu.** [`platforms/csc_roihu/install_roihu.sh`](platforms/csc_roihu/install_roihu.sh) builds the tools into a Tykky environment under `/projappl/<project>/gapsealer_env`, and Snakemake is taken from CSC's module. Two configurations are provided, [`config_kasvio.yaml`](platforms/csc_roihu/config_kasvio.yaml) for a second pass on a KASVIO results folder and [`config_sheet.yaml`](platforms/csc_roihu/config_sheet.yaml) for reads listed in a sample sheet, and [`run_gapsealer_roihu.sh`](platforms/csc_roihu/run_gapsealer_roihu.sh) runs all samples within one allocation.

```bash
bash platforms/csc_roihu/install_roihu.sh project_2010900          # once, on a login node
cp platforms/csc_roihu/config_kasvio.yaml /scratch/<project>/<run folder>/config.yaml
cd /scratch/<project>/<run folder>                                 # set tool_bin and kasvio_results
GAPSEALER_HOME=/projappl/<project>/GapSealer sbatch $GAPSEALER_HOME/platforms/csc_roihu/run_gapsealer_roihu.sh
```

The batch script requests 32 cores, 64 GB, and 24 h as a starting point. After a first run, `seff <jobid>` reports what was used, and the request should be lowered to that use plus a margin, which keeps CSC job efficiency high.

**Other Slurm clusters.** [`platforms/slurm/run_gapsealer_slurm.sh`](platforms/slurm/run_gapsealer_slurm.sh) runs GapSealer within one allocation on any Slurm cluster, using the conda environment above. Snakemake's Slurm executor distributes steps as separate jobs where a site prefers it.

The [manual](docs/MANUAL.md#2-installation) describes each route in full.

## Requirements and Dependencies

GapSealer runs on Linux with Python 3.10 or later and calls the following tools, all installed by the environment files.

| Tool | Version tested | Minimum | Used for |
|---|---|---|---|
| Python with pysam and NumPy | 3.12, pysam 0.24.1 | 3.10, pysam 0.22 | all scripts |
| Snakemake | 9.27.2 (Roihu module 9.14.0) | 8 | workflow |
| fastp | 1.4.0 | 0.23 | read cleaning and merging |
| minimap2 | 2.31 | 2.26 | recruitment, placement, mapping |
| SPAdes | 4.3.0 | 3.15 | assembly |
| SeqKit | 2.14.0 | 2.4 | read extraction |
| BWA | 0.7.19 | 0.7.17 | polishing and final mapping |
| SAMtools | 1.25 | 1.16 | sorting, depth, duplicates |
| BLAST+ | 2.17.0 | 2.12 | IR detection, orientation, gene map |
| Mash | 2.3 | 2.3 | reference ranking (optional) |

## Inputs

Each sample is described by one line of a tab separated sample sheet. Only the reads are required.

```text
sample	r1	r2	se	seeds	reference	prior
Solanum_x	reads/Solanum_x_R1.fq.gz	reads/Solanum_x_R2.fq.gz			refs/Solanum_lycopersicum.fasta
```

Raw reads are cleaned with fastp, and overlapping pairs, which make up most of a herbarium library, are merged. Optional columns supply unpaired reads, seed contigs from an earlier assembly, the nearest reference known, and an earlier plastome for comparison. Without a reference, GapSealer uses the tobacco plastome shipped in `workflow/resources`. A wider choice of reference, ranked by a phylogeny and by Mash identity to the reads, is available through `reference_choice` in the configuration. In KASVIO mode, GapSealer takes all inputs from a KASVIO results folder instead. See the [manual](docs/MANUAL.md#4-preparing-inputs).

## Outputs

For each sample, `GapSealer_Results/final/` holds the plastome in the order LSC, IRb, SSC, IRa with gaps written as 100 N, a table of its gaps and the genes they touch, a table of every junction and the evidence that made it, a gene map, and a plot of deduplicated depth. The summary folder holds `GapSealer_summary.tsv`, all plastomes in one file, the recommended plastome of each sample, and all coverage plots in one PDF.

![Coverage plot written by GapSealer](docs/figures/example_coverage_plot.png)

Every plastome receives a verdict of pass, check, or fail from four kinds of evidence, namely sequence repeated outside the IR, jumps in gene order against a close reference, IR and genome length, and the presence of twelve core genes. A verdict of pass establishes that no structural fault was detected; a plastome with gaps can pass, and its gaps then record what the reads could not show. The [manual](docs/MANUAL.md#8-interpreting-results) explains each condition.

## Test Cases

Two samples simulated from the tobacco plastome are shipped in [`tests/`](tests) with their truth and expected outcome, and `gapsealer test` runs both and compares each plastome with its truth.

| | Case 1, degraded herbarium specimen | Case 2, rearranged plastome |
|---|---|---|
| Simulated | 2% divergent from tobacco; median fragment 65 bp; deamination; 25% duplicates; 15× plastid depth; nuclear and mitochondrial reads with plastid insertions; three stretches without reads | 4.5% divergent; 22 kb LSC inversion; IR 2.5 kb longer; 280 bp fragments; 40× |
| Read pairs | 90,938 (44,332 plastid) | 29,817 (24,122 plastid) |
| GapSealer plastome | 154,614 bp, 3 gaps of 100 N | 158,331 bp, closed circle |
| IR (bp) | 25,357, as simulated | 27,815, as simulated |
| Errors against the truth | 0 in 154,314 called bases | 0 in 158,331 bases |
| Structure | collinear with the truth | inversion and IR expansion retained |
| Verdict | pass | pass |

In case 1, the three gaps lie exactly at the three stretches that yielded no reads, where the earlier plastome guided by the reference had copied tobacco sequence instead (Fig. 2). In case 2, the identity to the reference (0.955) fell below the threshold at which the reference decides the order, so read links ordered the pieces and both rearrangements were kept (Fig. 3).

![Test case 1](docs/figures/case1_herbarium_skim.png)

**Figure 2. Test case 1.** (*a*) Deduplicated depth along the GapSealer plastome, with its three gaps. (*b*) The simulated plastome, the earlier plastome guided by the reference, and the GapSealer plastome. GapSealer leaves gaps where the reference guided plastome copied tobacco sequence (orange).

![Test case 2](docs/figures/case2_rearranged.png)

**Figure 3. Test case 2.** Alignment of the GapSealer plastome to the tobacco reference (*a*), showing the inversion and the longer IR, and to the simulated plastome (*b*), which is collinear from end to end.

![gapsealer test](docs/figures/screenshot_check_test.png)

## Recommendations

GapSealer is most effective at a plastid depth above about 14×, the lowest depth among the plastomes retained from GapSealer in its first application to 55 Solanaceae herbarium samples. Samples at about 6× to 11× yielded drafts with many gaps, and samples below 5× assembled only fragments, so they benefit more from additional sequencing. A reference from the same genus or tribe improves recruitment and the ordering of unlinked pieces, and where the study group is known to be rearranged, a phylogeny in `reference_choice.tree` selects the reference that shares the most structure with each sample. Contigs from any earlier assembly can be supplied as seeds, and an earlier plastome as `prior` yields a direct comparison. We recommend that the GapSealer version, the reference, the verdict, and the number of gaps be reported for each plastome, and that gaps be retained as N in submitted sequences.

## Documentation

The [manual](docs/MANUAL.md) describes installation, every input and setting, the method with its 22 equations, all outputs, the interpretation of verdicts, the test cases in full, and troubleshooting. `gapsealer help` lists the commands.

## Citation

If you use GapSealer, please cite this repository with its version (see [`CITATION.cff`](CITATION.cff)) together with the tools it runs, namely fastp, minimap2, SPAdes, SeqKit, BWA, SAMtools, BLAST+, Snakemake and, where used, Mash. Full references are listed in the [manual](docs/MANUAL.md#13-citation-and-references).

## License

GapSealer is released under the MIT License (see [`LICENSE`](LICENSE)).

## Contact

Péter Poczai, Museomics Research Group, Finnish Museum of Natural History (LUOMUS), University of Helsinki. Questions and bug reports are welcome as [GitHub issues](https://github.com/Pangolin69/GapSealer/issues).
