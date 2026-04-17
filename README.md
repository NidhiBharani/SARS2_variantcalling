# SARS-CoV-2 Variant Calling Pipeline

A comprehensive bioinformatics workspace for SARS-CoV-2 (COVID-19) genomic analysis, covering variant calling, viral quasispecies assembly, and lineage classification.

---

## Table of Contents

1. [Overview](#overview)
2. [Workspace Structure](#workspace-structure)
3. [Overall Pipeline](#overall-pipeline)
4. [Modules](#modules)
   - [DeepVariant — Variant Calling](#deepvariant--variant-calling)
   - [SAVAGE — Viral Haplotype Assembly](#savage--viral-haplotype-assembly)
   - [Pangolin — Lineage Classification](#pangolin--lineage-classification)
   - [Quick-Cliques — Maximal Clique Enumeration](#quick-cliques--maximal-clique-enumeration)
5. [Datasets and Samples](#datasets-and-samples)
6. [Data Provenance](#data-provenance)
7. [File Formats](#file-formats)
8. [Tool Dependencies](#tool-dependencies)
9. [Detailed Documentation](#detailed-documentation)

---

## Overview

This workspace implements a multi-stage analytical pipeline for characterising SARS-CoV-2 genomic diversity. The three core objectives are:

| Objective | Tool | Output |
|-----------|------|--------|
| Short-read variant calling | DeepVariant (deep learning) | VCF files |
| Viral quasispecies (haplotype) reconstruction | SAVAGE | Haplotype FASTA |
| Lineage / clade assignment | Pangolin | Lineage report CSV |

The reference genome used throughout is **NC_045512.2** (Wuhan-Hu-1, GenBank MN908947), the canonical SARS-CoV-2 reference (~29,903 bp).

---

## Workspace Structure

```
SARS2_variantcalling/
├── README.md                      ← This file
├── docs/                          ← Detailed module documentation
│   ├── deepvariant_pipeline.md
│   ├── savage_pipeline.md
│   ├── pangolin_pipeline.md
│   └── tools_reference.md
│
├── run_SARS2/                     ← DeepVariant variant calling
│   ├── SARS2_ref.fasta            ← Bowtie2-indexed SARS-CoV-2 reference
│   ├── SARS2_BWA_ref_material/    ← BWA-indexed reference files
│   ├── terminal_commands          ← Recorded Docker/DeepVariant commands
│   ├── SEQUENCES.txt              ← Sample accession list
│   └── SRR11954102/               ← Per-sample working directory
│       ├── *.fastq                ← Raw Illumina reads (paired-end)
│       ├── *.bam / *.sam          ← Alignment files
│       ├── test_set/              ← TFRecord examples for DeepVariant
│       ├── candidates/            ← Intermediate TFRecord output
│       ├── no_training_calls/     ← Call-variants output (no checkpoint)
│       ├── log/                   ← call_variants log
│       └── output.vcf             ← Final variant calls
│
├── savage/                        ← SAVAGE quasispecies assembly (sample SRR17676821)
│   ├── NC_045512.2.fasta          ← BWA-indexed reference
│   ├── REF_aln.bam / .sam         ← Reference-guided alignment
│   ├── SRR17676821_aln.bam        ← Sample alignment
│   ├── SRR17676821_aln.fasta      ← Assembled haplotypes
│   ├── strain_count/              ← Strain count clique files
│   ├── SRR17676821/               ← Raw reads and pre-processed FASTA
│   └── repo/                      ← SAVAGE v0.4.0 source code
│       ├── savage.py              ← Main entry point
│       ├── Snakefile              ← Snakemake workflow
│       ├── savage_config.yaml     ← Configuration file
│       ├── estimate_strain_count.py
│       ├── scripts/               ← Helper scripts
│       └── src/                   ← C++ source (ViralQuasispecies binary)
│
├── savage2/                       ← SAVAGE run for additional samples
│   ├── NC_045512.2.fasta
│   ├── SRR15943706.bam
│   ├── SRR15943708.bam
│   ├── SRR15943719_R1/R2.fastq
│   └── savage/                    ← SAVAGE source (symlinked/copied)
│
├── pangolin/                      ← Pangolin lineage classification
│   ├── lineage_report.csv         ← Combined lineage output
│   ├── ERR10737659/               ← Sample-specific FASTA + report
│   ├── SRR15943696/               ← Sample-specific FASTA + report
│   └── pangolin/                  ← Pangolin v4+ source code
│
└── quick-cliques/                 ← Maximal clique enumeration library
    ├── src/                       ← C++11 implementations
    └── bin/                       ← Compiled qc binary
```

---

## Overall Pipeline

```mermaid
flowchart TD
    A[Raw Illumina FASTQ Reads] --> B{Alignment}
    B -- BWA MEM / Bowtie2 --> C[Sorted BAM]
    C --> D{Analysis Branch}

    D -->|Variant Calling| E[DeepVariant Pipeline]
    D -->|Haplotype Assembly| F[SAVAGE Pipeline]
    D -->|Lineage Typing| G[Pangolin Pipeline]

    E --> E1[make_examples\nTFRecord pileup images]
    E1 --> E2[call_variants\nInception-v3 CNN inference]
    E2 --> E3[postprocess_variants\nVCF output]

    F --> F1[Pre-processing\nPEAR merging + splitting]
    F1 --> F2[Stage A\nError correction +\ninitial contigs]
    F2 --> F3[Stage B\nIterative contig extension]
    F3 --> F4[Stage C\nMaster strain assembly]
    F4 --> F5[Haplotype FASTA\nFrequency estimates]

    G --> G1[minimap2 alignment\nto SARS-CoV-2 ref]
    G1 --> G2[UShER / scorpio\nlineage placement]
    G2 --> G3[lineage_report.csv\nPango lineage assignment]

    E3 --> H[Variant Annotation]
    F5 --> I[Strain Count Estimation]
    G3 --> J[Epidemiological Classification]
```

---

## Modules

### DeepVariant — Variant Calling

**Location:** `run_SARS2/`  
**Documentation:** [docs/deepvariant_pipeline.md](docs/deepvariant_pipeline.md)

DeepVariant is a deep-learning variant caller from Google that re-frames variant calling as an image classification problem. Each candidate genomic locus is rendered as a pileup image and classified by an Inception-v3 convolutional neural network.

**Three-step process:**

```mermaid
flowchart LR
    BAM[Sorted BAM] --> ME[make_examples\nDocker step 1]
    ME --> TF[TFRecord examples\ntest_set.no_label.tfrecord]
    TF --> CV[call_variants\nnvidia-docker step 2]
    CV --> CVO[Candidate VCF output\nsample.tfrecord]
    CVO --> PV[postprocess_variants\nDocker step 3]
    PV --> VCF[output.vcf]
```

**Key parameters used:**
- `--mode calling` — inference mode (not training)
- `--checkpoint /opt/models/wgs/model.ckpt` — WGS pretrained model
- `--sample_name SARS2_SRR11954102`
- TFRecord sharding: `@64` shards for parallelism

---

### SAVAGE — Viral Haplotype Assembly

**Location:** `savage/`, `savage2/`  
**Documentation:** [docs/savage_pipeline.md](docs/savage_pipeline.md)

SAVAGE (**S**train **A**ware **V**irAl **GE**nome assembly) reconstructs individual haplotypes from a viral quasispecies without requiring a high-quality reference genome. It uses an overlap graph approach with maximal clique enumeration for error correction.

**Two modes:**
- **SAVAGE-ref**: Reference-guided (faster, uses BWA MEM alignment)
- **SAVAGE-de-novo**: De novo assembly (more accurate, uses rust-overlaps)

**Three assembly stages:**

```mermaid
flowchart TD
    IN[Input FASTQ\nsingle-end and/or paired-end] --> PRE[Pre-processing\nPEAR merging\nData splitting into patches]
    PRE --> OVL[Overlap Computation\nrust-overlaps de novo\nor BWA MEM ref-guided]
    OVL --> SA[Stage A\nError correction via\nmaximal clique enumeration\nInitial contig formation\ncontigs_stage_a.fasta]
    SA --> SB[Stage B\nIterative contig extension\nBlast-based overlaps\ncontigs_stage_b.fasta]
    SB --> SC[Stage C\nMaster strain assembly\nMerge similar contigs\ncontigs_stage_c.fasta]
    SC --> FREQ[Frequency Estimation\nKallisto or built-in\nfrequencies_stage_c.txt]
    SC --> STR[Strain Count\nestimate_strain_count.py\nquick-cliques enumeration]
```

---

### Pangolin — Lineage Classification

**Location:** `pangolin/`  
**Documentation:** [docs/pangolin_pipeline.md](docs/pangolin_pipeline.md)

Pangolin (**P**hylogenetic **A**ssignment of **N**amed **G**lobal **O**utbreak **LIN**eages) assigns SARS-CoV-2 sequences to Pango lineages (e.g., B.1.1.7 Alpha, BA.2 Omicron).

**Pipeline:**

```mermaid
flowchart LR
    FASTA[Consensus FASTA\nfrom SAVAGE or assembly] --> MM[minimap2\nalignment to\nNC_045512.2]
    MM --> GO[gofasta\nUCSC faToVcf\nmutation calling]
    GO --> SC[scorpio\nconstellation\nmatching]
    SC --> US[UShER\nphylogenetic\nplacement]
    US --> LR[lineage_report.csv\nlineage + QC metrics]
```

**Output columns:** `taxon`, `lineage`, `SH-alrt`, `UFbootstrap`, `lineages_version`, `status`, `note`

---

### Quick-Cliques — Maximal Clique Enumeration

**Location:** `quick-cliques/`  
**Documentation:** [docs/tools_reference.md](docs/tools_reference.md)

An efficient C++11 library implementing four algorithms for listing all maximal cliques in sparse graphs. Used by SAVAGE's `estimate_strain_count.py` to compute a lower bound on the number of co-circulating viral strains.

**Algorithms:** Tomita, adjlist, degeneracy, hybrid

---

## Datasets and Samples

| Sample Accession | Source | Pipeline Used | Notes |
|-----------------|--------|---------------|-------|
| SRR11954102 | NCBI SRA | DeepVariant | Paired-end Illumina, BWA + Bowtie2 alignment |
| SRR14114808 | NCBI SRA | Alignment | BAM available in run_SARS2/ |
| SRR15025472 | NCBI SRA | Alignment | BAM available in run_SARS2/ |
| SRR15943690 | NCBI SRA | SAVAGE (external) | Referenced in SAM header; processed via V-pipe |
| SRR15943696 | NCBI SRA | Pangolin + SAVAGE | Lineage classification |
| SRR15943706 | NCBI SRA | SAVAGE (savage2) | Additional sample |
| SRR15943708 | NCBI SRA | SAVAGE (savage2) | Additional sample |
| SRR15943719 | NCBI SRA | SAVAGE (savage2) | Paired-end R1/R2 |
| SRR17676821 | NCBI SRA | SAVAGE | Quasispecies assembly, ref-guided; originally downloaded from AWS S3 |
| ERR10737659 | ENA | Pangolin | European sample, 251 bp paired-end reads |
| USA_MA_Broad_CRSP_01150_2021 | Broad Institute CRSP | Alignment | Massachusetts 2021 sample; cleaned BAM |

---

## Data Provenance

> **Note:** No explicit download scripts or provenance log files are recorded in this repository. The provenance below is reconstructed from accession numbers encoded in filenames and metadata embedded in SAM/BAM headers.

### Sequencing Read Archives

All NCBI SRA accessions can be downloaded with `fasterq-dump` from the [SRA Toolkit](https://github.com/ncbi/sra-tools):

```bash
fasterq-dump --split-files <ACCESSION>
```

| Accession | Archive | Direct Link | Read Length | Used In |
|-----------|---------|-------------|-------------|---------|
| SRR11954102 | NCBI SRA | https://www.ncbi.nlm.nih.gov/sra/SRR11954102 | Paired-end Illumina | `run_SARS2/` (DeepVariant) |
| SRR14114808 | NCBI SRA | https://www.ncbi.nlm.nih.gov/sra/SRR14114808 | — | `run_SARS2/` |
| SRR15025472 | NCBI SRA | https://www.ncbi.nlm.nih.gov/sra/SRR15025472 | — | `run_SARS2/` |
| SRR15943690 | NCBI SRA | https://www.ncbi.nlm.nih.gov/sra/SRR15943690 | Paired-end | `savage/REF_aln.sam` (via V-pipe) |
| SRR15943696 | NCBI SRA | https://www.ncbi.nlm.nih.gov/sra/SRR15943696 | — | `pangolin/` |
| SRR15943706 | NCBI SRA | https://www.ncbi.nlm.nih.gov/sra/SRR15943706 | — | `savage2/` |
| SRR15943708 | NCBI SRA | https://www.ncbi.nlm.nih.gov/sra/SRR15943708 | — | `savage2/` |
| SRR15943719 | NCBI SRA | https://www.ncbi.nlm.nih.gov/sra/SRR15943719 | Paired-end | `savage2/` |
| SRR17676821 | NCBI SRA | https://www.ncbi.nlm.nih.gov/sra/SRR17676821 | 150 bp paired-end | `savage/` |
| ERR10737659 | ENA | https://www.ebi.ac.uk/ena/browser/view/ERR10737659 | 251 bp paired-end | `pangolin/ERR10737659/` |

### Reference Genomes

| Accession | Description | Used In |
|-----------|-------------|---------|
| MN908947.3 | SARS-CoV-2 isolate Wuhan-Hu-1, complete genome (GenBank) | `run_SARS2/SARS2_ref.fasta` |
| NC_045512.2 | SARS-CoV-2 isolate Wuhan-Hu-1, complete genome (RefSeq) | `savage/`, `savage2/`, `pangolin/` |

Both accessions represent the same Wuhan-Hu-1 reference sequence. MN908947.3 (GenBank) is used for the DeepVariant pipeline; NC_045512.2 (RefSeq) is the canonical reference for SAVAGE and Pangolin.

### Sample-Specific Notes

**SRR17676821 (savage/)**  
SAM `@PG` header records that this sample was originally aligned via:
```
bwa mem NC_045512.2.fasta ./SRR17676821/aws/SGR-PRR_S3_L001_R1_001.fastq ./SRR17676821/aws/SGR-PRR_S3_L001_R2_001.fastq
```
The path `SRR17676821/aws/` and sample name `SGR-PRR_S3` indicate the FASTQ files were retrieved from an AWS S3 bucket before being deposited to SRA.

**savage/REF_aln.sam (SRR15943690)**  
The reference alignment SAM in `savage/` was originally generated by the [V-pipe](https://github.com/cbg-ethz/V-pipe) workflow (user `prakhar`, path `/home/prakhar/vpipe/`), aligned with BWA MEM 0.7.17 and filtered/sorted with samtools 1.10. The accession in the alignment header is **SRR15943690**, which differs from the SRR17676821 FASTQ files also present in `savage/` — the REF_aln.sam was likely imported from a separate run.

**USA_MA_Broad_CRSP_01150_2021 (run_SARS2/)**  
Sample naming pattern `USA_MA_Broad_CRSP_01150_2021.l000013225203_D12.H52YHDRXY` indicates:
- **USA_MA** — United States, Massachusetts
- **Broad_CRSP** — Broad Institute Clinical Research Sequencing Platform
- **2021** — collection year 2021
- **H52YHDRXY** — Illumina NovaSeq flow cell ID

**pangolin/lineage_report.csv (Illumina MiSeq raw reads)**  
The reads in `pangolin/lineage_report.csv` have headers of the form `M01949:24:000000000-G9RLM:...` indicating:
- Instrument: Illumina MiSeq serial **M01949**
- Run: 24
- Flowcell: **000000000-G9RLM**
- Read length: 141–151 bp (paired-end)

All entries in this report show `status: fail` because raw short reads (150 bp) were fed directly to Pangolin, which expects assembled consensus sequences. See [docs/pangolin_pipeline.md](docs/pangolin_pipeline.md) for the correct input format.

---

## File Formats

| Extension | Description |
|-----------|-------------|
| `.fastq` / `.fastq.gz` | Raw sequencing reads (FASTQ format) |
| `.fasta` / `.fasta.gz` | Reference genome or assembled sequences |
| `.bam` | Binary Alignment Map — sorted aligned reads |
| `.bam.bai` | BAM index file |
| `.sam` | Text-format alignment (SAM) |
| `.vcf` | Variant Call Format — SNPs and indels |
| `.vcf.gz` | Block-gzip compressed VCF |
| `.vcf.gz.tbi` | Tabix index for gzipped VCF |
| `.bt2` | Bowtie2 index files (1–4, rev.1, rev.2) |
| `.amb/.ann/.bwt/.pac/.sa` | BWA index files |
| `.fai` | FASTA index (samtools faidx) |
| `.tfrecord.gz` | TensorFlow record — DeepVariant pileup images |
| `.csv` | Comma-separated values (e.g., lineage reports) |

---

## Tool Dependencies

| Tool | Version | Purpose |
|------|---------|---------|
| DeepVariant | (Docker) | Deep-learning variant caller |
| BWA MEM | ≥0.7 | Reference-guided read alignment |
| Bowtie2 | ≥2.4 | Reference-guided read alignment (alternative) |
| Samtools | ≥1.9 | BAM sorting, indexing, view |
| SAVAGE | 0.4.0 | Viral quasispecies assembly |
| Snakemake | ≤6.8.0 | Workflow management for SAVAGE |
| Pangolin | ≥4.0 | SARS-CoV-2 lineage assignment |
| minimap2 | ≥2.16 | Long-read / contig alignment |
| BLAST+ | ncbi-blast | Overlap computation in SAVAGE stages b/c |
| Kallisto | optional | Frequency estimation for haplotypes |
| PEAR | — | Paired-end read merging |
| quick-cliques | 2.0beta | Maximal clique enumeration |
| rust-overlaps | — | Suffix-prefix overlap computation |
| Docker / nvidia-docker | — | Containerised DeepVariant execution |
| Python | 2.6–2.x / 3.7+ | SAVAGE scripts / Pangolin |
| TensorFlow | 1.x | DeepVariant inference backend |

---

## Detailed Documentation

- [DeepVariant Pipeline](docs/deepvariant_pipeline.md) — Step-by-step variant calling commands and workflow
- [SAVAGE Pipeline](docs/savage_pipeline.md) — Quasispecies assembly, configuration, and strain counting
- [Pangolin Pipeline](docs/pangolin_pipeline.md) — Lineage assignment workflow and output interpretation
- [Tools Reference](docs/tools_reference.md) — Quick-cliques, file formats, and auxiliary scripts
