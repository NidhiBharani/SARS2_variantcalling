# Pangolin Lineage Classification Pipeline

**Pangolin** (**P**hylogenetic **A**ssignment of **N**amed **G**lobal **O**utbreak **LIN**eages) is the standard tool for assigning SARS-CoV-2 sequences to the Pango nomenclature system, which classifies viral variants into named lineages (e.g., B.1.1.7 [Alpha], BA.1 [Omicron BA.1], XBB [Omicron XBB]).

**Repository location:** `pangolin/pangolin/`  
**Conda environment:** `pangolin/pangolin/environment.yml`

---

## Table of Contents

1. [Background — Pango Nomenclature](#background--pango-nomenclature)
2. [Analysis Engines](#analysis-engines)
3. [Pipeline Overview](#pipeline-overview)
4. [Input Requirements](#input-requirements)
5. [Running Pangolin](#running-pangolin)
6. [Key Command-Line Options](#key-command-line-options)
7. [Output Format](#output-format)
8. [Output Interpretation](#output-interpretation)
9. [Sample Data in This Workspace](#sample-data-in-this-workspace)
10. [Quality Control Thresholds](#quality-control-thresholds)
11. [Installation and Dependencies](#installation-and-dependencies)
12. [Updating Lineage Data](#updating-lineage-data)

---

## Background — Pango Nomenclature

The **Pango lineage system** provides a hierarchical naming system for SARS-CoV-2 variants. Each lineage represents a genetically distinct clade descended from a parent lineage. Aliases (e.g., BA = B.1.1.529) are used to avoid excessively long names.

```mermaid
graph TD
    ROOT[B\nOriginal Wuhan lineage] --> A[A\nEarly clade]
    ROOT --> B1[B.1\nEarly European expansion]
    B1 --> B117[B.1.1.7\nAlpha VOC]
    B1 --> B1351[B.1.351\nBeta VOC]
    B1 --> P1[P.1\nGamma VOC]
    B1 --> B1617[B.1.617.2\nDelta VOC]
    B1 --> B11529[B.1.1.529\n= BA = Omicron VOC]
    B11529 --> BA1[BA.1\nOmicron BA.1]
    B11529 --> BA2[BA.2\nOmicron BA.2]
    B11529 --> BA5[BA.5\nOmicron BA.5]
    BA2 --> XBB[XBB\nOmicron XBB recombinant]
```

---

## Analysis Engines

Pangolin supports multiple analysis engines that can be selected via `--analysis-mode`:

| Mode | Engine | Speed | Accuracy | Best for |
|------|--------|-------|---------|---------|
| `usher` (default) | UShER phylogenetic placement | Medium | Highest | Production use |
| `accurate` | Same as `usher` | Medium | Highest | Alias for usher |
| `pangolearn` | Machine learning model | Fastest | High | Large batches |
| `fast` | Same as pangolearn | Fastest | High | Alias for pangolearn |
| `scorpio` | Constellation matching only | Very fast | VOCs only | VOC screening |

```mermaid
flowchart TD
    INPUT[Query FASTA sequences] --> QC{QC Filter}
    QC -- length >= 25000 bp\nN's < 30% --> PASS[Pass QC]
    QC -- fail --> FAIL[Assign None\nstatus=fail]

    PASS --> ALIGN[minimap2\nAlignment to\nNC_045512.2 reference]
    ALIGN --> GOFA[gofasta\nUCSC faToVcf\nMutation extraction]
    GOFA --> SCORP[scorpio\nConstellation matching\nVOC/VUI detection]
    
    SCORP --> ENGINE{Analysis engine}
    ENGINE -- usher mode --> USHER[UShER\nMutation Annotated Tree\nphylogenetic placement]
    ENGINE -- pangolearn mode --> PL[pangoLEARN\nML classification\nDecision tree]
    
    USHER --> REPORT[lineage_report.csv]
    PL --> REPORT
    SCORP --> REPORT
```

---

## Pipeline Overview

```mermaid
sequenceDiagram
    participant User
    participant Pangolin
    participant minimap2
    participant scorpio
    participant UShER

    User->>Pangolin: pangolin sequences.fasta
    Pangolin->>Pangolin: QC check (length, N content)
    Pangolin->>minimap2: Align query to NC_045512.2
    minimap2-->>Pangolin: SAM alignment
    Pangolin->>Pangolin: gofasta / faToVcf — extract mutations
    Pangolin->>scorpio: Check VOC/VUI constellations
    scorpio-->>Pangolin: VOC calls (Omicron, Delta, etc.)
    Pangolin->>UShER: Place on phylogenetic tree
    UShER-->>Pangolin: Lineage placement + bootstrap
    Pangolin->>User: lineage_report.csv
```

---

## Input Requirements

Pangolin accepts **consensus FASTA** sequences — one or more complete or near-complete SARS-CoV-2 genome sequences. These can come from:

- Direct sequencing and consensus calling (e.g., iVar, medaka, Clair3)
- SAVAGE-assembled haplotype sequences (`contigs_stage_c.fasta` or `SRR*_aln.fasta`)
- Any assembled FASTA with sufficient genome coverage

**Minimum requirements:**
- Sequence length ≥ 25,000 bp (default; configurable with `--min-length`)
- Proportion of N (ambiguous) bases < 30% (default; configurable with `--max-ambig`)

---

## Running Pangolin

**Basic usage:**

```bash
pangolin sequences.fasta
```

**Specifying output directory and file:**

```bash
pangolin sequences.fasta \
    --outdir /path/to/output/ \
    --outfile lineage_report.csv
```

**UShER mode with multiple threads:**

```bash
pangolin sequences.fasta \
    --analysis-mode usher \
    --threads 8 \
    --outfile lineage_report.csv
```

**With expanded lineage aliases:**

```bash
pangolin sequences.fasta \
    --expanded-lineage \
    --outfile lineage_report.csv
```

**On the SAVAGE-assembled haplotypes (reference):**

```bash
# From savage/ directory
pangolin SRR17676821_aln.fasta \
    --outdir ../pangolin/SRR17676821/ \
    --outfile lineage_report.csv
```

---

## Key Command-Line Options

### Input/Output

| Option | Default | Description |
|--------|---------|-------------|
| `query` | required | Query FASTA file path |
| `-o / --outdir` | `./` | Output directory |
| `--outfile` | `lineage_report.csv` | Output filename |
| `--alignment` | off | Also output MSA FASTA |
| `--expanded-lineage` | off | Include full un-aliased lineage name |

### Analysis

| Option | Default | Description |
|--------|---------|-------------|
| `--analysis-mode` | `usher` | Analysis engine: usher/accurate/pangolearn/fast/scorpio |
| `--max-ambig` | 0.3 | Max proportion of Ns allowed (0–1) |
| `--min-length` | 25000 | Min sequence length for assignment |
| `--skip-scorpio` | off | Skip constellation-based VOC checking |
| `--skip-designation-cache` | off | Dev option: skip cached assignments |
| `-t / --threads` | 1 | Parallel threads |

### Data

| Option | Description |
|--------|-------------|
| `--update` | Update pangolin + all data packages |
| `--update-data` | Update only data packages (pangolin-data, constellations, scorpio) |
| `--usher-tree` | Custom UShER protobuf tree file |
| `-d / --datadir` | Custom data directory |

---

## Output Format

Pangolin produces a **CSV report** (`lineage_report.csv`) with one row per input sequence.

### Column Descriptions

| Column | Description |
|--------|-------------|
| `taxon` | Sequence identifier from the FASTA header |
| `lineage` | Assigned Pango lineage (e.g., `BA.2`, `B.1.1.7`) or `None` if failed QC |
| `SH-alrt` | Shimodaira–Hasegawa approximate likelihood ratio test support (%) |
| `UFbootstrap` | Ultrafast bootstrap support value (%) |
| `lineages_version` | Date/version of the pangolin-data lineage definitions used |
| `status` | `passed_qc` or `fail` |
| `note` | Reason for failure (e.g., `seq_len:150` means too short) |

### Interpreting Status

| Status | Meaning |
|--------|---------|
| `passed_qc` | Sequence met minimum length and N-content thresholds |
| `fail` | Sequence failed QC; `note` explains the reason |

### Example Output

```csv
taxon,lineage,SH-alrt,UFbootstrap,lineages_version,status,note
sample_1,BA.2.75,97.3,98,2022-10-01,passed_qc,
sample_2,B.1.1.7,85.1,89,2022-10-01,passed_qc,
short_read_1,None,0,0,2022-10-01,fail,seq_len:150
```

---

## Output Interpretation

```mermaid
flowchart TD
    STATUS{status?}
    STATUS -- passed_qc --> LINEAGE{lineage assigned?}
    STATUS -- fail --> FAILNOTE[Check 'note' column:\nseq_len = too short\nhigh_n = too many Ns]

    LINEAGE -- None --> NOVEL[Possibly novel lineage\nor poor sequence quality]
    LINEAGE -- assigned --> VOC{Is it a VOC/VUI?}

    VOC -- Yes\nAlpha/Beta/Delta/Omicron --> EPID[Check clinical/epidemiological\nsignificance]
    VOC -- No --> TRACK[Track in surveillance\ndatabase]
```

**Common lineage categories:**

| Lineage | WHO Name | Period |
|---------|---------|--------|
| B.1.1.7 | Alpha | Late 2020 – 2021 |
| B.1.351 | Beta | Late 2020 – 2021 |
| P.1 | Gamma | Late 2020 – 2021 |
| B.1.617.2 | Delta | Mid 2021 – 2022 |
| BA.1 | Omicron BA.1 | Late 2021 – 2022 |
| BA.2 | Omicron BA.2 | 2022 |
| BA.4 / BA.5 | Omicron BA.4/5 | 2022 |
| XBB | Omicron XBB | 2022–2023 |

---

## Sample Data in This Workspace

### `pangolin/lineage_report.csv`

Top-level lineage report, appears to be run on raw sequencing reads (from Illumina MiSeq instrument `M01949`). The report shows all sequences as `fail` with `seq_len` notes, indicating that individual reads (not assembled genomes) were fed to pangolin — pangolin requires assembled consensus genomes, not raw short reads.

**Lesson:** Always input assembled FASTA consensus sequences or SAVAGE haplotype assemblies, not raw FASTQ reads.

### `pangolin/ERR10737659/`

```
ERR10737659/
├── ERR10737659.fasta        ← Input consensus FASTA
└── lineage_report.csv       ← Lineage assignment (empty — no QC-passing sequences)
```

### `pangolin/SRR15943696/`

```
SRR15943696/
├── SRR15943696_REF_aln.bam  ← Reference-aligned BAM
├── SRR15943696_REF_aln.fasta ← Consensus/assembled FASTA
└── SRR15943696_REF_aln.sam  ← SAM alignment
```

---

## Quality Control Thresholds

```mermaid
flowchart LR
    SEQ[Input sequence] --> L{Length\n≥ 25,000 bp?}
    L -- No --> FAIL1[status=fail\nnote=seq_len:N]
    L -- Yes --> N{N content\n< 30%?}
    N -- No --> FAIL2[status=fail\nnote=high_n:X%]
    N -- Yes --> ASSIGN[Proceed to\nlineage assignment]
```

**Recommendations for passing QC:**
- Use assembled genomes ≥ 25,000 bp (SARS-CoV-2 genome is ~29,903 bp)
- Ensure good sequencing depth (≥20x) to minimise N-calling
- Use iVar, medaka, or Clair3 for consensus generation before pangolin

---

## Installation and Dependencies

**Via Conda (recommended):**

```bash
conda env create -f environment.yml
conda activate pangolin
```

The `environment.yml` specifies:

```yaml
name: pangolin
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - biopython>=1.74
  - minimap2>=2.16
  - pip=19.3.1
  - python>=3.7
  - snakemake-minimal<=6.8.0
  - gofasta
  - ucsc-fatovcf>=426
  - usher>=0.5.4
  - git-lfs
  - pip:
    - git+https://github.com/cov-lineages/pangolin-data.git    # Lineage definitions
    - git+https://github.com/cov-lineages/scorpio.git           # Constellation matching
    - git+https://github.com/cov-lineages/constellations.git    # VOC constellations
```

**Component roles:**

| Package | Role |
|---------|------|
| `minimap2` | Fast sequence alignment to reference |
| `gofasta` | Processing minimap2 output for pangolin |
| `ucsc-fatovcf` | Convert FASTA alignment to VCF mutations |
| `usher` | Phylogenetic placement on Mutation Annotated Tree |
| `scorpio` | Rule-based VOC/VUI calling via constellations |
| `constellations` | Mutation constellations defining VOCs |
| `pangolin-data` | UShER tree, pangoLEARN model, alias JSON |
| `biopython` | FASTA I/O |
| `snakemake-minimal` | Internal workflow management |

---

## Updating Lineage Data

Pangolin lineage definitions change frequently as new variants emerge. Always use up-to-date data for surveillance work.

```bash
# Update pangolin + all data
pangolin --update

# Update only lineage data (faster)
pangolin --update-data

# Check all versions
pangolin --all-versions
```
