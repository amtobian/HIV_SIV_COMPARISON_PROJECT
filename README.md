# HIV/SIV Conservation Comparison Project

*Allie Tobian, Fall 2026*

*Supercomputing for Science at William & Mary with Professor Zahn*

This project collects Human Immunodeficiency Virus (HIV) and Simian Immunodeficiency Virus (SIV) genome sequences to investigate how they are conserved. Downloaded data is stored in Scratch 10 on the HPC. This project was completed for APSC 424 Supercomputing for Science at William & Mary.

> **Naming note:** `Siminian-HIV` appears throughout this repository and in its generated directories. It is an existing project label, but **`Siminian` is a typo**; the intended spelling is **`Simian-HIV`**. Script and directory names have intentionally not been changed.

## Table of Contents

- [Research Question](#research-question)
  - [Key Findings](#key-findings)
- [Why Does Human Immunodeficiency Virus (HIV) Matter?](#why-does-human-immunodeficiency-virus-hiv-matter)
- [Computing Requirements](#computing-requirements)
- [Current Workflow](#current-workflow)
  - [Running the Pipeline](#running-the-pipeline)
  - [Running the Steps Individually](#running-the-steps-individually)
- [Final Answer](#final-answer)
- [Future Steps](#future-steps)
- [Personal Reflection](#personal-reflection)

> Professor Zahn if you are reading this please make sure to open up all of the dropdowns on this Readme file. Anyone else, open the dropdowns if you want more information. 
> P.S. It was fun to learn how to do these markdown file formatting tricks. 

## Research Question

How does nucleotide sequence diversity differ among the gag, pol, and env genes across HIV-1, HIV-2, and SIV, and which genomic regions exhibit the greatest evolutionary conservation?

### Key Findings

- **env** had the highest estimated nucleotide diversity in HIV-1 and HIV-2.
- **pol** was the most conserved genomic region across HIV-1, HIV-2, and SIV.
- Diversity patterns differed less clearly in SIV, where env was only slightly more diverse than gag.

## Why Does Human Immunodeficiency Virus (HIV) Matter?
HIV is a major cause of illness and death worldwide, particularly in sub-Saharan Africa. More than 40 million people were living with HIV in 2024, according to the World Health Organization. Without effective treatment, HIV can progress to acquired immunodeficiency syndrome (AIDS). HIV-1 and HIV-2 are the two human viruses that cause HIV/AIDS; HIV-1 is responsible for most infections globally. SIV is a related simian virus and is ancestral to the HIV lineages that spread among humans, making it important for understanding HIV origins and evolution.

## Computing Requirements
Although many of these scripts seem simple, a high-performance computer is necessary to run them! Many hours of compute time were used on the Bora node of the W&M HPC. This project was completed on the Bora node, which has 2x Intel Xeon E5-2640 processors, 20 cores per node, 20 nodes, 64 GB of memory, a 10 GbE/FDR IB network, and was deployed in 2017.

## Current Workflow

### Running the Pipeline

To run the documented download, comparison, plotting, and statistical-analysis workflow as one Slurm job, submit `pipeline.sbatch` from the project root:

```bash
sbatch pipeline.sbatch
```

The pipeline creates the environment, downloads and extracts all datasets, verifies the extracted files before removing ZIP archives, and then runs the analyses and plots. It stops on the first failure. This script is designed to run on a William & Mary HPC. The combined job requests 8 CPUs and 8 GB of memory to match the largest standalone analysis stages. It currently requests 2 days of time, although more may be needed depending on the size/amount of the analysis data.

### Running the Steps Individually

#### 0. Create Directories
The scripts expect the data directories to already be created. Run the 00_setup_file_directory.sh to create them before running the download script.

```bash
bash scripts/00_setup_file_directory.sh
```

#### 1. Download genome data

Create the Conda environment in step 4 before submitting this job; it supplies the pinned NCBI Datasets CLI used for downloads.

```bash
sbatch scripts/01_download_data.sbatch
```
It uses NCBI `datasets` to download complete genomes for the configured taxon IDs (11676, 57667, 12721, 35274, 11709, and SIV). The HIV downloads are saved as `HIV1.zip`, `Siminian-HIV.zip`, `HIV.zip`, `HIV3.zip`, and `HIV2.zip`; the SIV download is saved as `SIV.zip`. The ZIP files are saved in their corresponding HIV or SIV Scratch 10 directories. The script's Slurm output and error files are written to the directory from which the job was submitted.

#### 2. Unpack the NCBI datasets

After downloading, extract each archive into its own subdirectory under the matching directory.

```bash
bash scripts/02_unpack_data.sh
```

#### 3. Remove the ZIP archives

After verifying that the extracted data is present and usable, remove the downloaded ZIP archives, while retaining the extracted directories:

```bash
bash scripts/03_clean_up_data_folder.sh
```

#### 4. Create the Conda environment

Create or update the environment by running:

```bash
bash scripts/04_create_conda_env.sh
```

<details>
<summary>Environment contents and activation</summary>

The setup script loads Miniforge 24.9.2-0 and creates or updates the `hiv-comp-env` environment from `hiv-comp-env.yml`. The file pins Python 3.15.2, Biopython 1.88, NCBI Datasets CLI 18.41.1, MAFFT 7.525, IQ-TREE 3.1.4, and unzip 6.0; packages are sourced from conda-forge and Bioconda. These tools cover GenBank extraction, data downloads, archive extraction, sequence alignment, and phylogenetic-tree inference. Slurm, Bash, and standard Unix utilities are provided by the HPC system.

To activate the environment in a later shell, initialize Conda and activate it:

```bash
module load miniforge3/24.9.2-0
eval "$(conda shell.bash hook)"
conda activate hiv-comp-env
```

The setup script verifies that Biopython imports and that the `datasets`, `mafft`, `iqtree3`, and `unzip` executables are available, then deactivates the environment. The project’s plotting and statistical-analysis scripts use Python's standard library and need no additional plotting package.

</details>

#### 5. Compare env, pol, and gag

After all six extracted datasets are present and step 4 has created `hiv-comp-env`, submit the comparison job from the project directory:

```bash
sbatch scripts/05_compare.sbatch
```

Wait for this job to finish successfully before proceeding to step 6. `05_compare.sbatch` calls `05_compare.sh`, which runs extraction, alignment, and the pairwise identity summary. Do not submit the comparison again if you have already run it successfully and `results/region_pairwise_identity.csv` exists. If working inside an allocated compute node or you are willing to see how much you can run on the login node, you can run `bash scripts/05_compare.sh`.

This stage extracts and aligns env, pol, and gag sequences, then writes pairwise identity results under `results/`.

<details>
<summary>Comparison method and output details</summary>

The script extracts annotated `env`, `pol`, and `gag` CDS features from each dataset's `.gbff` files, aligns each region separately with MAFFT, and compares every dataset-group pair. The regions are extracted from the CDS product name: 'envelope', 'gp120', or 'gp160' map to env; 'polymerase' or 'reverse transcriptase' map to pol; and 'core protein' or 'pr55' map to gag. Unmatched regions and fusion areas are skipped. The comparison includes within-group pairs as well as between-group pairs. It requires the extracted directories `HIV/HIV`, `HIV/HIV1`, `HIV/HIV2`, `HIV/HIV3`, `HIV/Siminian-HIV`, and `SIV/SIV` under `~/scr10/data_project`; it stops with an error if a dataset directory or its genome files are missing. MAFFT aligns each region, and `06b_summarize_comparison.py` summarizes the alignments.

Outputs are written to the project `results/` directory:

- `env.fasta`, `pol.fasta`, `gag.fasta`: extracted nucleotide CDS sequences, labeled with their dataset group.
- `env.aln.fasta`, `pol.aln.fasta`, `gag.aln.fasta`: MAFFT alignments.
- `region_sequence_counts.csv`: extracted sequence counts for each region and dataset group.
- `region_pairwise_identity.csv`: sequence-pair counts, alignment lengths, callable and identical site totals, and pooled percent identity for each region and group pair.

Identity is calculated over alignment columns where both sequences have an unambiguous nucleotide (`A`, `C`, `G`, or `T`); gaps and ambiguous bases are excluded. The reported percent identity is pooled across all sequence pairs in each group comparison, not an unweighted average of per-sequence identities. Rows with no available sequence pairs or no callable sites have a blank identity value. Check the extraction warnings and sequence-count table before interpreting comparisons, since datasets may lack a CDS annotation for a region.

</details>

#### 6. Run pairwise identity comparisons and create the heatmap

This step requires step 4 (the `hiv-comp-env` environment) and successful completion of step 5 (the existing `results/region_pairwise_identity.csv`). If you have already completed both, proceed directly to the plot; do not rerun either step. From the project directory, create the heatmap from the existing CSV:

```bash
bash scripts/07_pairwise_identity.sh
```

If you prefer to submit the plotting step as a small Slurm job, submit the wrapper from the project directory:

```bash
sbatch scripts/07_pairwise_identity.sbatch
```

This step creates `results/region_pairwise_identity_heatmap.svg` from the comparison results.

<img src="./results/region_pairwise_identity_heatmap.svg" alt="Pairwise nucleotide identity by gene and viral group" width="1000">

<details>
<summary>Heatmap generation and interpretation</summary>

The script loads Miniforge, initializes Conda in its current shell, activates `hiv-comp-env`, runs `07_plot_pairwise_identity.py` on the existing CSV, and deactivates the environment. The heatmap covers within-group and between-group comparisons for HIV, HIV1, HIV2, HIV3, Siminian-HIV, and SIV.

The plotting step writes `results/region_pairwise_identity_heatmap.svg`, with one heatmap panel per gene. It does not modify the comparison CSVs. Inspect the sequence counts and comparison CSV alongside the heatmap; identity values are pooled over callable nucleotide sites, with gaps and ambiguous bases excluded.

This map shows pairwise identity for the ENV, GAG, and POL regions of the genome. The direct comparisons (e.g., SIV to SIV, HIV to HIV, HIV1 to HIV1) are group averages, not comparisons of each sequence to itself. The summarizer compares every distinct pair of sequences and pools the matching and callable nucleotide sites; gaps and ambiguous bases are excluded. Because sequences vary, those averages are below 100%.

</details>

#### 7. Create sliding-window diversity and conservation profiles

This step uses the existing MAFFT alignments from step 5 to create the profiles.
```bash
sbatch scripts/08_sliding_window_profiles.sbatch
```

This stage creates sliding-window data and six plots for diversity and conservation across env, pol, and gag.

The six profiles below are arranged in a 2-row by 3-column gallery: columns are env, pol, and gag; the first row shows conservation and the second row shows nucleotide diversity.

<table>
  <tr>
    <td align="center"><strong>ENV conservation</strong><br><img src="./results/env_sliding_window_conservation.svg" alt="ENV sliding-window conservation profile" width="100%"></td>
    <td align="center"><strong>POL conservation</strong><br><img src="./results/pol_sliding_window_conservation.svg" alt="POL sliding-window conservation profile" width="100%"></td>
    <td align="center"><strong>GAG conservation</strong><br><img src="./results/gag_sliding_window_conservation.svg" alt="GAG sliding-window conservation profile" width="100%"></td>
  </tr>
  <tr>
    <td align="center"><strong>ENV nucleotide diversity</strong><br><img src="./results/env_sliding_window_nucleotide_diversity.svg" alt="ENV sliding-window nucleotide diversity profile" width="100%"></td>
    <td align="center"><strong>POL nucleotide diversity</strong><br><img src="./results/pol_sliding_window_nucleotide_diversity.svg" alt="POL sliding-window nucleotide diversity profile" width="100%"></td>
    <td align="center"><strong>GAG nucleotide diversity</strong><br><img src="./results/gag_sliding_window_nucleotide_diversity.svg" alt="GAG sliding-window nucleotide diversity profile" width="100%"></td>
  </tr>
</table>

<details>
<summary>Window calculations, outputs, and plots</summary>

The workflow uses 100 alignment columns per window, with windows advancing by 10 columns. The final window is anchored to the end of each alignment so that
the terminal columns are included; alignments shorter than 100 columns use one window. The bash script calls two python scripts, `08_sliding_window_profiles.py` and `09_plot_sliding_window_profiles.py`

`08_sliding_window_profiles.py` writes `results/sliding_window_profiles.csv`. It reports each observed dataset group separately, plus an `ALL` profile pooled across groups, for env, pol, and gag. Nucleotide diversity (π per site) is the mean per-column fraction of callable sequence pairs that differ. Mean conservation is the average frequency of the most common unambiguous nucleotide at callable columns, and invariant-site percentage is the percentage of columns with at least two callable sequences that agree completely. Gaps and ambiguous bases are excluded. The CSV records the window's alignment-column coordinates and the number of columns usable for each metric; a metric is blank when no sites can be evaluated.

`09_plot_sliding_window_profiles.py` creates six SVGs in `results/`: one nucleotide-diversity and one conservation profile for each of env, pol, and gag. The horizontal axis is alignment-column position, not genomic coordinates. The scripts use Python's standard library and require no additional package.

</details>

#### 8. Statistical comparisons of diversity among genes and viral groups

After the aligned FASTA files from step 5 are available, submit the statistical analysis as a Slurm job from the project directory:

```bash
sbatch scripts/10_statistical_diversity.sbatch
```

This stage compares diversity across groups and genes, then produces a forest plot of the results.

<details>
<summary>Statistical method and output details</summary>

The script compares mean nucleotide diversity (π per site) between every pair of observed viral groups within each gene, and between every pair of genes within each viral group. It writes estimates, differences (`A - B`), 95% block-bootstrap confidence intervals, two-sided bootstrap p-values, and Holm-adjusted p-values across all comparisons to `results/statistical_diversity_comparisons.csv`. The pooled `ALL` profile is not included as a viral group.

The analysis resamples contiguous blocks of approximately 100 alignment columns with replacement (10,000 replicates by default; random seed 314159). Comparisons between groups within one gene use the same resampled blocks; comparisons between genes use independent block resamples. P-values use a null-centered bootstrap distribution, and Holm adjustment controls the family-wise error rate across the reported comparisons. Gaps and ambiguous bases are excluded from per-site diversity, matching the sliding-window calculation. Groups with fewer than two sequences or fewer than two callable blocks are skipped and reported in the job output.

These intervals and tests measure variation across alignment blocks **conditional on the sequences included in each alignment**; they do not resample the viral sequences and therefore do not quantify uncertainty from sequence sampling. The number of sequences and callable columns for each comparison is included in the CSV. This workflow uses the existing Conda environment and Python standard library.

</details>

After the statistical job finishes, create a forest plot from its CSV:

```bash
python scripts/11_plot_statistical_diversity.py
```

The plot is saved as `results/statistical_diversity_forest_plot.svg`:

<img src="./results/statistical_diversity_forest_plot.svg" alt="Forest plot of statistical diversity comparisons with 95% confidence intervals" width="100%">

<details>
<summary>Forest plot interpretation</summary>

The plotter reads `results/statistical_diversity_comparisons.csv` and writes `results/statistical_diversity_forest_plot.svg`. It shows each estimated diversity difference and its 95% block-bootstrap confidence interval; red points indicate Holm-adjusted p-values below 0.05. It does not rerun the analysis or modify the CSV. To use different paths, pass `--input` and/or `--output`.

Each point shows the estimated difference in mean nucleotide diversity (π per site), calculated as **A − B**; the horizontal line is its 95% block-bootstrap confidence interval. Values to the right of zero indicate higher estimated diversity for A, while values to the left indicate higher estimated diversity for B. An interval crossing zero includes no difference among its plausible values.

The upper section compares viral groups within each gene; the lower section compares genes within each viral group. Red points have a Holm-adjusted p-value below 0.05, while blue points do not. The color uses the adjusted p-value, not whether the confidence interval crosses zero, so those two visual cues can differ. For example, the ENV HIV-vs-HIV1 estimate is about −0.101 π/site, indicating lower estimated diversity in HIV than HIV1; it is red because its adjusted p-value is about 0.0045.

Interpret results in the context of the included sequences. The bootstrap resamples alignment blocks, not sequences, so the intervals describe uncertainty across blocks conditional on these alignments and do not capture uncertainty from which viral sequences were sampled. Sample counts are in the CSV's `n_sequences_a` and `n_sequences_b` columns; some groups have small counts, so consult them alongside the plot.

</details>

## Final Answer

Across the analyzed sequences, **env had the highest estimated nucleotide diversity in HIV-1 and HIV-2**. In SIV, env was slightly more diverse than gag, while pol was the least diverse. The table shows mean nucleotide diversity (π per site); higher values indicate more sequence variation.

| Viral group | env | pol | gag | Highest estimated diversity |
|---|---:|---:|---:|---|
| HIV-1 | 0.2703 | 0.1229 | 0.1757 | env |
| HIV-2 | 0.2068 | 0.1560 | 0.1484 | env |
| SIV | 0.2130 | 0.0930 | 0.1939 | env, slightly above gag |

The adjusted block-bootstrap comparisons support these patterns with some qualifications. For HIV-1, all three genes differed significantly from one another. For HIV-2, env diversity was significantly higher than pol and gag, but pol and gag were not significantly different. For SIV, pol diversity was significantly lower than env and gag; the env–gag difference was not significant after Holm adjustment.

The sliding-window conservation profiles show **pol as the most conserved region in all three groups**, with average window conservation of 93.4% for HIV-1, 89.4% for HIV-2, and 93.1% for SIV. Env had the lowest average window conservation in each group.

| Viral group | env | pol | gag | Highest average window conservation |
|---|---:|---:|---:|---|
| HIV-1 | 84.2% | 93.4% | 91.5% | pol |
| HIV-2 | 82.8% | 89.4% | 88.8% | pol |
| SIV | 86.2% | 93.1% | 87.5% | pol |

Conservation values are averages of the non-empty 100-column windows in [`sliding_window_profiles.csv`](./results/sliding_window_profiles.csv); because the windows overlap, these are descriptive profile summaries, not independent observations or separately tested differences. Diversity estimates and adjusted tests are in [`statistical_diversity_comparisons.csv`](./results/statistical_diversity_comparisons.csv).

Interpret these results as conditional on the sequences included in the alignments. The diversity bootstrap resamples alignment blocks, not sequences, and does not capture uncertainty from viral-sequence sampling. Sample counts also differ substantially: HIV-1 has about 7,700–8,300 sequences per gene, HIV-2 about 41–44, and SIV about 2,500–2,550. These imbalances, especially the small HIV-2 sample, warrant caution when generalizing beyond the analyzed data.

## Future Steps
This question can be expanded across more sequences. I used the already compiled NCBI sequences, but more HIV and SIV sequences are publicly available in the NCBI database. Although additional sequence cleaning would be necessary, this could be further work on this question.

I likely have access to some *weird env sequences* that I would have to request from the lab work that I did this summer. I think that a future step that would be interesting would be to compare these full genomes from NCBI to these sequences.

Another future step for this project would be to examine HIV evolution. Because HIV is an RNA virus, it evolves rapidly. Using tools from Nextstrain, I could potentially look deeper into the phylogenies of HIV and track the evolution of the virus.

There are also more future steps that would build upon this repository that I have not thought about, but these are the ones that I have. 

## Personal Reflection
What started as a whim during the add/drop period at the beginning of the semester has somehow turned into this project! Before this class, I didn't really know what an HPC was, how to fully use my terminal to control my computer, how to use wildcards in Bash scripts, or much about Git/GitHub. I had taken Intro to Programming and Data Structures, but the HPC seemed very far away. This class and this project have really pushed my limits in how I use a computer and AI tools. If you had told me three years ago, when I entered college, that I would be using a "high-performance computer" or doing this much coding, I don't think I would have believed you.

This project started with an idea of comparing HIV and SIV as I worked in an HIV lab this summer looking at how HIV antibodies show up in immunoassays and how these immunoassays might potentially be used instead of viral-load testing. Viral-load testing is expensive and requires processing blood samples for peripheral blood mononuclear cells (PBMCs) and plasma. It ended up morphing more into a genomics project using data from NCBI, but that is where the initial HIV idea came from.

I learned a lot as I was completing this project. This class was the first time I had heard of Conda (not the snake!), let alone used it to control the tool versions I am using. I learned to use GitHub to store my work (this project is its own repository!) where others can view and access the project I am working on. (You are probably looking at this on GitHub!) I spent a lot of time figuring out what I was doing for this project, and that is evident in the GitHub pushes, the prompt action log, and this README document.

There were also struggles in this project that are evident purely in the repository. I had reached my space limit on sciclone so I was not able to log in via VS Code to work on this project at one point. I had to troubleshoot what was taking so long and ultimately get rid of 30 GB of temporary git files that were sitting on my home directory from in class when I was attempting to push large directories and it failing. (I've definitely learned my lesson here!)

I am glad that I decided to take this class this semester! Although I might not regularly use a supercomputer, I definitely learned many skills that will be relevant in future classes and work.