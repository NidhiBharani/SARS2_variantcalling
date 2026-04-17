# SAVAGE Viral Quasispecies Assembly Pipeline

SAVAGE (**S**train **A**ware **V**irAl **GE**nome assembly) reconstructs the individual haplotypes of a viral quasispecies from next-generation sequencing data. It was designed for intra-host virus populations (particularly HIV and Hepatitis C), and is applied here to SARS-CoV-2 to resolve co-circulating strains in a sequencing sample.

**Version:** 0.4.0 (released July 17, 2017)  
**Author:** Jasmijn Baaijens (j.a.baaijens@cwi.nl)  
**Repository location:** `savage/repo/`

---

## Table of Contents

1. [Biological Background](#biological-background)
2. [Algorithm Overview](#algorithm-overview)
3. [Assembly Modes](#assembly-modes)
4. [Input Requirements](#input-requirements)
5. [Configuration](#configuration)
6. [Snakemake Workflow](#snakemake-workflow)
7. [Stage-by-Stage Detail](#stage-by-stage-detail)
   - [Pre-processing](#pre-processing)
   - [Stage A — Error Correction and Initial Contigs](#stage-a--error-correction-and-initial-contigs)
   - [Stage B — Iterative Contig Extension](#stage-b--iterative-contig-extension)
   - [Stage C — Master Strain Assembly](#stage-c--master-strain-assembly)
8. [Frequency Estimation](#frequency-estimation)
9. [Strain Count Estimation](#strain-count-estimation)
10. [Sample Data in This Workspace](#sample-data-in-this-workspace)
11. [Output Files](#output-files)
12. [Key Parameters](#key-parameters)
13. [Dependencies](#dependencies)

---

## Biological Background

A **viral quasispecies** is the cloud of genetically diverse but closely related variants that co-exist within a single host. Due to error-prone viral replication and strong selective pressures, different strains may accumulate different mutations. Standard reference-based assembly collapses this diversity into a single consensus; SAVAGE instead separates out the individual haplotype sequences.

```mermaid
graph LR
    subgraph host [Single infected host]
        S1[Strain 1\noriginal lineage]
        S2[Strain 2\nmutation A]
        S3[Strain 3\nmutations A+B]
    end
    SEQ[Sequencing reads\nmixed pool] -- assembly --> SAVAGE
    S1 & S2 & S3 --> SEQ
    SAVAGE --> H1[Haplotype 1 FASTA]
    SAVAGE --> H2[Haplotype 2 FASTA]
    SAVAGE --> H3[Haplotype 3 FASTA]
```

---

## Algorithm Overview

SAVAGE builds an **overlap graph** where nodes represent reads or contigs and edges connect sequences with statistically significant suffix-prefix overlaps. Maximal cliques in this graph represent groups of reads that are consistent with the same haplotypic sequence. Error correction is performed by majority-voting within cliques, and assembly proceeds by merging nodes along edges.

```mermaid
flowchart TD
    A[Input reads\nsingle + paired-end FASTQ] --> B[Pre-processing\nSplit into patches\nOptional BWA alignment]
    B --> C[Overlap computation\nrust-overlaps de novo\nor SAM-based ref-guided]
    C --> D[Overlap graph\nnodes=reads, edges=overlaps]
    D --> E[Stage A\nMaximal clique enumeration\nquick-cliques\nError correction + initial contigs]
    E --> F[Stage B\nIterative extension\nBLAST overlaps\nLonger contigs]
    F --> G[Stage C\nMaster strain assembly\nMerge near-identical contigs\nFinal haplotypes]
    G --> H[contigs_stage_c.fasta\nFinal haplotype sequences]
    G --> I[Frequency estimation\nKallisto or subread-based]
```

---

## Assembly Modes

| Mode | Flag | Overlap Method | Speed | Accuracy |
|------|------|----------------|-------|---------|
| Reference-guided (SAVAGE-ref) | `DE_NOVO: False` | BWA MEM → SAM overlaps | Faster | Slightly lower |
| De novo (SAVAGE-de-novo) | `DE_NOVO: True` | rust-overlaps suffix-prefix | Slower | Higher |

**Reference-guided** mode aligns reads to a provided reference FASTA (NC_045512.2 in this workspace), extracts overlaps from the SAM file, and uses these to build the overlap graph. This mode is preferable when a high-quality reference is available and processing time matters.

**De novo** mode computes all-vs-all suffix-prefix overlaps using the `rust-overlaps` tool and does not require a reference. This produces slightly better results but is computationally heavier.

---

## Input Requirements

SAVAGE accepts **Illumina MiSeq** short reads, expected to be pre-processed by **PEAR** (for merging self-overlapping paired-end reads into single-end reads).

| Input type | Flag | Description |
|------------|------|-------------|
| Single-end reads | `-s` / `--input_s` | Merged paired-end output from PEAR, or actual single-end reads |
| Paired-end reads /1 | `-p1` / `--input_p1` | Forward reads in **forward orientation** |
| Paired-end reads /2 | `-p2` / `--input_p2` | Reverse reads also in **forward orientation** (not reverse-complement) |

> **Important:** SAVAGE paired-end input uses **forward-forward** orientation (as output by PEAR), not the standard forward-reverse. Use `--revcomp` to convert if your reads are in forward-reverse.

**Quality requirements:**
- Adapter sequences must be trimmed (e.g., with `cutadapt`)
- Low-quality bases must be removed before running SAVAGE

---

## Configuration

All parameters are set in `savage_config.yaml`. The most critical settings are:

```yaml
# ── Executable ────────────────────────────────────
SAVAGE_EXE: '~/git_repos/savage/savage'

# ── Input files ───────────────────────────────────
SINGLES_FILE: "input_fas/singles.fastq"    # PEAR-merged or single-end reads
PAIRED1_FILE: "input_fas/paired1.fastq"    # /1 paired reads (forward orientation)
PAIRED2_FILE: "input_fas/paired2.fastq"    # /2 paired reads (forward orientation)

# ── Mode ──────────────────────────────────────────
DE_NOVO: False                    # True = de novo, False = reference-guided
REF: "/path/to/NC_045512.2.fasta" # Required for reference-guided mode

# ── Core parameters ───────────────────────────────
MIN_OVERLAP_LEN: 200    # ~60% of average read length; critical for accuracy
SPLIT_NUM: 10           # Coverage / SPLIT_NUM should be 500–1000x
NUM_THREADS: 8

# ── Advanced ──────────────────────────────────────
MERGE_CONTIGS: 0.0      # Max mismatch rate for merging in stage c
CONTIG_LEN_STAGE_C: 100 # Min contig length for stage c input
OVERLAP_LEN_STAGE_C: 100
REMOVE_BRANCHES: 1      # 1=recommended; 0=keep branches (may over-assemble)
DIPLOID: 0              # Set to 1 for diploid genomes only

# ── Frequency estimation ──────────────────────────
KALLISTO: 1             # 1=Kallisto mode (recommended); 0=quick mode
KALLISTO_PATH: "/path/to/kallisto/"
MIN_LEN_FREQ_EST: 1000  # Min contig length for frequency estimation
FORWARD: "original_fas/forward.fastq"
REVERSE: "original_fas/reverse.fastq"
```

### Parameter Selection Guide

```mermaid
flowchart TD
    Q1{Coverage > 1000x?} -- Yes --> SP[Increase SPLIT_NUM\nso Coverage/SPLIT_NUM\nis 500-1000]
    Q1 -- No --> SP2[SPLIT_NUM = 1 or small]
    Q2{Have reference?} -- Yes --> REF[DE_NOVO: False\nProvide REF path]
    Q2 -- No --> DN[DE_NOVO: True]
    Q3{Read length?} --> MOL[MIN_OVERLAP_LEN\n= ~60% of avg read len\ne.g. 150bp reads → M=90]
```

---

## Snakemake Workflow

SAVAGE provides a `Snakefile` for managing the multi-stage pipeline with Snakemake. This handles dependency tracking, parallelism, and benchmarking automatically.

```mermaid
flowchart TD
    CONFIG[savage_config.yaml] --> SNAKE[Snakemake\nSnakefile]
    SNAKE --> R1[savage_preprocessing\nrule]
    SNAKE --> R2[savage_overlaps\nrule]
    SNAKE --> R3[savage_stage_a\nrule]
    SNAKE --> R4[savage_stage_b\nrule]
    SNAKE --> R5[savage_stage_c\nrule]
    SNAKE --> R6[frequency_estimation\nrule]

    R1 --> O1[stage_a/patch*/input_fas/]
    R2 --> O2[stage_a/patch*/original_overlaps.txt]
    R3 --> O3[contigs_stage_a.fasta\nstage_a/singles.fastq\nstage_a/subreads.txt]
    R4 --> O4[contigs_stage_b.fasta\nstage_b/singles.fastq]
    R5 --> O5[contigs_stage_c.fasta]
    R6 --> O6[frequencies_stage_*.txt]
```

**Running with Snakemake:**

```bash
cd /path/to/workdir
cp /path/to/savage_config.yaml .
snakemake --cores 8
```

**Running without Snakemake (direct):**

```bash
savage -s singles.fastq -p1 paired1.fastq -p2 paired2.fastq \
    --split 10 \
    --min_overlap_len 200 \
    --num_threads 8 \
    --ref NC_045512.2.fasta
```

---

## Stage-by-Stage Detail

### Pre-processing

SAVAGE splits the input reads into `SPLIT_NUM` overlapping patches to handle high-coverage datasets (>1000x). For reference-guided mode, reads are aligned to the reference and SAM files are created for each patch.

```bash
savage -s singles.fastq -p1 paired1.fastq -p2 paired2.fastq \
    --split 10 \
    --no_overlaps --no_stage_a --no_stage_b --no_stage_c \
    --min_overlap_len 200 \
    --num_threads 8 \
    --ref NC_045512.2.fasta
```

**Outputs:** `stage_a/patch{0..N}/input_fas/{singles,paired1,paired2}.fastq` and `.sam` files.

---

### Stage A — Error Correction and Initial Contigs

Stage A is the most critical step: it builds the overlap graph, performs error correction via **maximal clique enumeration** (using the `quick-cliques` library), and produces the initial set of contigs.

```mermaid
flowchart TD
    READS[Reads per patch] --> OG[Build overlap graph\nread nodes, overlap edges]
    OG --> CE[Enumerate maximal cliques\nquick-cliques binary]
    CE --> EC[Error correction\nmajority vote within cliques]
    EC --> MN[Merge nodes along\nunambiguous edges]
    MN --> IC[Initial contigs\ncontigs_stage_a.fasta]
```

**Key parameter:** `--min_clique_size 4` — minimum number of reads in a clique for error correction (default 4).

**Output:**
- `contigs_stage_a.fasta` — initial contigs from all patches
- `stage_a/singles.fastq` — unconsumed single-end reads
- `stage_a/subreads.txt` — read-to-contig mapping

---

### Stage B — Iterative Contig Extension

Stage B takes the Stage A contigs and extends them by computing pairwise overlaps using BLAST, then iteratively merging contigs with sufficient overlap.

```bash
savage --split 10 \
    --no_overlaps --no_stage_a --no_stage_c \
    --min_overlap_len 200 \
    --num_threads 8
```

**Output:**
- `contigs_stage_b.fasta` — extended contigs
- `stage_b/singles.fastq`
- `stage_b/subreads.txt`
- `benchmarks/stage_b.time.txt`

---

### Stage C — Master Strain Assembly

Stage C merges Stage B contigs that are nearly identical (within `MERGE_CONTIGS` mismatch rate) to produce master strain sequences. This is the final assembly stage.

```mermaid
flowchart TD
    CB[contigs_stage_b.fasta] --> FLT[Filter short contigs\nCONTIG_LEN_STAGE_C = 100 bp]
    FLT --> OVL[Compute overlaps\nBLAST, min_overlap = 100 bp]
    OVL --> MRG[Merge near-identical contigs\nMERGE_CONTIGS mismatch threshold]
    MRG --> CC[contigs_stage_c.fasta\nFinal haplotypes]
    CC --> DIPLOID{DIPLOID mode?}
    DIPLOID -- Yes --> DP[Final diploid merge\n2-haplotype assumption]
    DIPLOID -- No --> DONE[Final output]
```

**Advanced parameters:**
- `--merge_contigs 0.0` — max mismatch rate for merging (0.0 = exact matches only)
- `--overlap_len_stage_c 100` — minimum overlap for Stage C
- `--contig_len_stage_c 100` — minimum contig length for Stage C input
- `--keep_branches` — allow merging along branching edges (may produce chimeric contigs)

---

## Frequency Estimation

SAVAGE estimates the relative frequency (abundance) of each assembled haplotype using two methods:

### Kallisto Mode (recommended)

Uses pseudo-alignment of original reads against assembled contigs to estimate transcript-per-million (TPM) counts, then normalises by effective contig length.

```bash
python freq_est.py \
    -c contigs_stage_c.fasta \
    --kallisto \
    --kallisto_path /path/to/kallisto \
    -l 450 \      # estimated average fragment size
    -d 80 \       # standard deviation of fragment size
    -f original_fas/forward.fastq \
    -r original_fas/reverse.fastq \
    -m 1000       # minimum contig length
```

### Quick Mode

Uses the subread-to-contig mapping from SAVAGE assembly (subreads.txt) to estimate frequency from read counts, corrected for contig length.

```bash
python freq_est.py \
    -c contigs_stage_c.fasta \
    -s stage_c/subreads.txt \
    -k <correction_term>  # = fragment_size - 2*(read_len - min_overlap_len)
```

---

## Strain Count Estimation

`estimate_strain_count.py` computes a **lower bound** on the number of co-circulating strains from contig alignments to the reference, using the clique-cover approach.

```mermaid
flowchart TD
    REF[Reference FASTA\nNC_045512.2.fasta] --> SC[estimate_strain_count.py]
    SAM[Contig SAM alignment\nREF_aln.sam] --> SC
    SC --> G[Build overlap conflict graph\ncontigs that cannot be\non the same haplotype]
    G --> QC[quick-cliques\nMaximal clique enumeration]
    QC --> CLQ[strain_count/cliques2.txt\nstrain_count/cliques3.txt]
    CLQ --> LB[Lower bound on\nstrain count]
```

```bash
python estimate_strain_count.py \
    --sam REF_aln.sam \
    --ref NC_045512.2.fasta \
    --verbose
```

**Output files in `strain_count/`:**
- `cliques2.txt` — cliques of size 2 (pairs of incompatible contigs)
- `cliques3.txt` — cliques of size 3 (triples of incompatible contigs)

---

## Sample Data in This Workspace

### `savage/` — Sample SRR17676821

```
savage/
├── NC_045512.2.fasta           ← Reference (BWA indexed)
├── REF_aln.bam / .sam          ← Reference reads alignment
├── SRR17676821_aln.bam         ← Sample reads aligned to reference
├── SRR17676821_aln.fasta       ← Assembled haplotypes
├── SRR17676821/
│   ├── SRR17676821.fastq.gz    ← Raw reads
│   ├── SRR17676821_clipped.fasta.gz
│   ├── SRR17676821_filtered.fasta.gz
│   └── SRR17676821_filtered_clipped.fasta.gz
└── strain_count/
    ├── cliques2.txt
    └── cliques3.txt
```

### `savage2/` — Samples SRR15943706, SRR15943708, SRR15943719

```
savage2/
├── NC_045512.2.fasta           ← Reference (BWA indexed)
├── SRR15943706.bam             ← Pre-aligned BAM
├── SRR15943708.bam             ← Pre-aligned BAM
├── SRR15943719_R1.fastq        ← Paired-end reads
├── SRR15943719_R2.fastq
├── SRR15943719.sam             ← Alignment output
└── savage/                     ← SAVAGE source code
```

---

## Output Files

| File | Stage | Description |
|------|-------|-------------|
| `contigs_stage_a.fasta` | A | Initial contigs after error correction |
| `contigs_stage_b.fasta` | B | Extended contigs |
| `contigs_stage_c.fasta` | C | Final haplotype sequences |
| `frequencies_stage_a.txt` | A | Frequency estimates for stage A contigs |
| `frequencies_stage_b.txt` | B | Frequency estimates for stage B contigs |
| `frequencies_stage_c.txt` | C | Frequency estimates for final haplotypes |
| `stage_*/singles.fastq` | Each | Unconsumed reads after each stage |
| `stage_*/subreads.txt` | Each | Read-to-contig provenance mapping |
| `benchmarks/*.txt` | All | Snakemake benchmark timing files |
| `benchmarks/*.time.txt` | All | `/usr/bin/time -v` memory/time reports |

---

## Key Parameters

| Parameter | Default | Effect |
|-----------|---------|--------|
| `--split N` | required | Divide data into N patches (set so coverage/N ≈ 500–1000x) |
| `--min_overlap_len M` | estimated | Minimum read overlap length; ~60% of average read length |
| `--num_threads T` | 1 | Parallelism for overlap computation and assembly |
| `--ref FASTA` | — | Reference for guided mode; full absolute path required |
| `--revcomp` | off | Convert /2 reads from reverse to forward orientation |
| `--merge_contigs F` | 0.0 | Max mismatch rate for merging contigs in stage C |
| `--min_clique_size K` | 4 | Minimum reads per clique for error correction |
| `--keep_branches` | off | Allow merging along branching edges |
| `--diploid` | off | Enable 2-haplotype final merge |
| `--count_strains` | off | Run strain count estimation (requires reference) |
| `--no_filtering` | off | Disable Kallisto-based contig filtering |

---

## Dependencies

| Dependency | Purpose |
|------------|---------|
| Python 2.6+ (not 3.x) | SAVAGE wrapper scripts |
| g++ with OpenMP | Compile C++ ViralQuasispecies binary |
| boost (timer, system, program_options) | C++ compilation |
| [rust-overlaps](https://github.com/jbaaijens/rust-overlaps) | De novo suffix-prefix overlap computation |
| [quick-cliques](https://github.com/darrenstrash/quick-cliques) | Maximal clique enumeration |
| [BWA MEM](http://bio-bwa.sourceforge.net/) | Reference-guided alignment |
| [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/) | Overlap computation in stages b & c |
| [PEAR](http://sco.h-its.org/exelixis/web/software/pear/) | Pre-processing: paired-end read merging |
| [cutadapt](https://pypi.org/project/cutadapt/) | Adapter trimming |
| [Kallisto](https://pachterlab.github.io/kallisto/) | Frequency estimation (optional but recommended) |
| Snakemake ≤6.8.0 | Workflow management |

**Installation via Bioconda (recommended):**

```bash
conda config --add channels r
conda config --add channels defaults
conda config --add channels conda-forge
conda config --add channels bioconda
conda install savage
```
