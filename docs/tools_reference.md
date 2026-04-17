# Tools Reference

This document provides reference information for all tools, helper scripts, and file formats used in the SARS-CoV-2 variant calling workspace.

---

## Table of Contents

1. [Quick-Cliques](#quick-cliques)
2. [Sequence Alignment Tools](#sequence-alignment-tools)
3. [SAVAGE Helper Scripts](#savage-helper-scripts)
4. [Samtools Operations](#samtools-operations)
5. [File Formats Reference](#file-formats-reference)
6. [Data Flow Diagrams](#data-flow-diagrams)
7. [Common Workflows](#common-workflows)

---

## Quick-Cliques

**Location:** `quick-cliques/`  
**Version:** 2.0 beta  
**Language:** C++11  
**License:** GPL v3

Quick-Cliques is an efficient library for enumerating **all maximal cliques** in sparse undirected graphs. It is used by SAVAGE's `estimate_strain_count.py` to compute a lower bound on the number of co-circulating viral strains.

### Mathematical Background

A **maximal clique** is a complete subgraph (every pair of vertices connected) that cannot be extended by adding another vertex. In SAVAGE's usage:

- **Nodes** = assembled contigs
- **Edges** = two contigs whose genome positions overlap (they cannot both be distinct strains)
- **Maximal cliques** = sets of mutually incompatible contigs → lower bound on strain count

```mermaid
graph TD
    subgraph overlap_graph [Contig Overlap Graph]
        C1((Contig 1)) --- C2((Contig 2))
        C1 --- C3((Contig 3))
        C2 --- C3((Contig 3))
        C4((Contig 4)) --- C2
    end

    subgraph cliques [Maximal Cliques]
        K1[Clique 1\nC1, C2, C3]
        K2[Clique 2\nC2, C4]
    end

    overlap_graph --> cliques
    K1 --> LB[Lower bound\non strain count = 3]
```

### Algorithms

| Algorithm | Flag | Reference | Best for |
|-----------|------|-----------|---------|
| Tomita | `--algorithm=tomita` | Tomita et al. 2006 | Dense graphs |
| Adjacency list | `--algorithm=adjlist` | — | Sparse graphs |
| Degeneracy | `--algorithm=degeneracy` | Eppstein et al. 2013 | Large sparse real-world graphs |
| Hybrid | `--algorithm=hybrid` | Eppstein & Strash 2011 | Default, near-optimal |

### Building

```bash
cd quick-cliques
make
# Binary at: bin/qc
```

### Usage

```bash
./bin/qc \
    --input-file=<graph_file> \
    --algorithm=<tomita|adjlist|degeneracy|hybrid>
```

### Input Graph Formats

**Unweighted METIS format:**
```
<# vertices> <# edges> 1
<adjacency list for vertex 1>
<adjacency list for vertex 2>
...
```

**Edge list format:**
```
<vertex_u> <vertex_v>
<vertex_u> <vertex_v>
...
```

### Output

Cliques printed to stdout. Format depends on compile-time defines in `makefile`:

- `PRINT_CLIQUES_ONE_BY_ONE`: one clique per line, space-separated vertex IDs
- `PRINT_CLIQUES_TOMITA_STYLE`: recursion tree format (numbers, `c`, `b`)

### Implementation Files

| File | Description |
|------|-------------|
| `src/main.cpp` | Entry point and argument parsing |
| `src/TomitaAlgorithm.cpp/.h` | Tomita et al. (2006) BK variant |
| `src/AdjacencyListAlgorithm.cpp/.h` | Adjacency-list BK implementation |
| `src/DegeneracyAlgorithm.cpp/.h` | Degeneracy-ordering optimisation |
| `src/HybridAlgorithm.cpp/.h` | Hybrid approach |
| `src/DegeneracyTools.cpp/.h` | Graph degeneracy computation |
| `src/CliqueTools.cpp/.h` | Clique manipulation utilities |
| `src/MemoryManager.cpp/.h` | Memory pool management |

---

## Sequence Alignment Tools

### BWA MEM

**Purpose:** Reference-guided short-read alignment for SAVAGE (reference-guided mode) and DeepVariant.

```bash
# Index reference
bwa index NC_045512.2.fasta

# Align paired-end reads
bwa mem NC_045512.2.fasta reads_R1.fastq reads_R2.fastq > alignment.sam

# Convert, sort, index
samtools view -bS alignment.sam | samtools sort -o alignment.bam
samtools index alignment.bam
```

**Index files produced:**
- `.amb` — text, ambiguous base information
- `.ann` — text, sequence names and annotations
- `.bwt` — binary BWT-transformed reference
- `.pac` — binary packed reference sequence
- `.sa` — binary suffix array

### Bowtie2

**Purpose:** Alternative aligner used for DeepVariant BAM preparation.

```bash
# Index reference
bowtie2-build SARS2_ref.fasta SARS2_ref

# Align paired-end reads
bowtie2 -x SARS2_ref \
    -1 sample_R1.fastq \
    -2 sample_R2.fastq \
    -S alignment.sam

# Sort and index
samtools sort alignment.sam -o alignment_sorted.bam
samtools index alignment_sorted.bam
```

**Index files produced:** `.bt2` (6 files: `.1.bt2`, `.2.bt2`, `.3.bt2`, `.4.bt2`, `.rev.1.bt2`, `.rev.2.bt2`)

---

## SAVAGE Helper Scripts

All scripts are in `savage/repo/scripts/`. All require Python 2.6+ (not Python 3).

### `fastq2fasta.py`

Converts a FASTQ file to FASTA format.

```bash
python fastq2fasta.py input.fastq output.fasta
```

Every 4th line group (header, sequence, `+`, quality) → 2-line FASTA (header, sequence).

---

### `sam2overlaps.py`

Extracts suffix-prefix overlaps from a SAM alignment file for use in SAVAGE overlap graph construction. Used in reference-guided mode.

```bash
python sam2overlaps.py \
    --sam_s singles.sam \
    --sam_p paired.sam \
    --ref NC_045512.2.fasta \
    --out overlaps.txt \
    --min_overlap_len 200
```

| Argument | Description |
|----------|-------------|
| `--sam_s` | SAM file for single-end reads |
| `--sam_p` | SAM file for paired-end reads |
| `--ref` | Reference FASTA |
| `--out` | Output overlaps file |
| `--min_overlap_len` | Minimum overlap length |

---

### `pipeline_per_stage.py`

Internal pipeline script called by `savage.py` to orchestrate each assembly stage. Invokes the `ViralQuasispecies` C++ binary with appropriate parameters.

```bash
python pipeline_per_stage.py \
    --stage a \
    --fastq input_fas/ \
    --overlaps original_overlaps.txt \
    --min_overlap_len 200 \
    --num_threads 8 \
    --max_tip_len 150 \
    --remove_branches true
```

| Argument | Description |
|----------|-------------|
| `--stage` | Assembly stage: `a`, `b`, or `c` |
| `--fastq` | Directory containing input FASTQ files |
| `--overlaps` | Path to overlaps file |
| `--min_overlap_len` | Minimum overlap length |
| `--edge_threshold` | Overlap score threshold (default 0.995) |
| `--merge_contigs` | Mismatch threshold for contig merging |
| `--use_subreads` | Use subread provenance from previous stage |
| `--remove_branches` | Remove branching edges from graph |
| `--diploid` | Enable diploid assembly mode |
| `--max_tip_len` | Maximum tip extension length |
| `--clique_size_EC` | Min clique size for error correction |

---

### `blast2overlaps.py`

Converts BLAST output to SAVAGE overlap format. Used internally for stages B and C when de-novo mode uses BLAST for overlap computation.

---

### `minimap2sfo.py`

Converts minimap2 output to SFO (Suffix-prefix overlaps Format). An alternative to `sam2overlaps.py` for long-read or contig alignment.

---

### `analyze_overlaps.py`

Diagnostic script for analysing the overlap graph statistics (degree distribution, component sizes, etc.).

---

### `combine_contigs.py`

Combines contig FASTA files from multiple SAVAGE patches into a single output file for downstream analysis.

---

### `rename_fas.py`

Renames sequences in a FASTA/FASTQ file, typically used for normalising read IDs between pipeline stages.

---

### `random_split_fastq.py`

Randomly splits a FASTQ file into subsets. Used for testing or creating sub-samples at specific coverage levels.

---

## Samtools Operations

Samtools is used throughout the pipeline for BAM file manipulation.

```mermaid
flowchart LR
    SAM[.sam file] -- samtools view -bS --> BAM[.bam file]
    BAM -- samtools sort --> SBAM[sorted .bam]
    SBAM -- samtools index --> IDX[.bam.bai index]
    SBAM -- samtools view --> FILTER[Filtered BAM\ne.g. mapped only]
    REF[reference.fasta] -- samtools faidx --> FAI[.fai FASTA index]
```

**Common commands:**

```bash
# View SAM/BAM
samtools view alignment.bam | head

# Convert SAM → BAM
samtools view -bS alignment.sam > alignment.bam

# Sort BAM
samtools sort alignment.bam -o alignment_sorted.bam

# Index BAM
samtools index alignment_sorted.bam

# Filter mapped reads only
samtools view -F 4 -b alignment.bam > mapped.bam

# Index FASTA
samtools faidx reference.fasta

# Alignment statistics
samtools flagstat alignment.bam

# Coverage depth
samtools depth alignment.bam | awk '{sum += $3} END {print "Mean depth:", sum/NR}'
```

---

## File Formats Reference

### FASTQ Format

```
@SRR11954102.1 read description
ACGTACGTACGT...    ← nucleotide sequence
+                  ← separator
IIIIIIIIIIII...    ← Phred quality scores (ASCII encoded)
```

Phred quality score: $Q = -10 \log_{10}(P_{\text{error}})$. ASCII offset 33 (Illumina 1.8+).

### FASTA Format

```
>NC_045512.2 Severe acute respiratory syndrome coronavirus 2 isolate Wuhan-Hu-1
ATTAAAGGTTTATACCTTCCCAGGTAACAAACCAACCAACTTTCGATCTCTTGTAGATCTGTTCTCTAAA...
```

### SAM Format

```
[header lines starting with @]
READ_ID  FLAG  REF  POS  MAPQ  CIGAR  RNEXT  PNEXT  TLEN  SEQ  QUAL  [TAGS]
```

Key FLAG bits:

| Bit | Value | Meaning |
|-----|-------|---------|
| 0x1 | 1 | Read is paired |
| 0x4 | 4 | Read unmapped |
| 0x10 | 16 | Read on reverse strand |
| 0x100 | 256 | Not primary alignment |

### VCF Format

```
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
#CHROM  POS    ID  REF  ALT  QUAL  FILTER  INFO            FORMAT            SAMPLE
NC_045512.2  23403  .   A    G    60.0  PASS    DP=143;AF=0.97  GT:GQ:DP:AD  1/1:60:143:0,139
```

Common INFO fields in DeepVariant output:

| Field | Description |
|-------|-------------|
| `DP` | Total read depth at position |
| `AF` | Allele frequency |
| `MQ` | Mapping quality |

Common FORMAT fields:

| Field | Description |
|-------|-------------|
| `GT` | Genotype (0/0=hom ref, 0/1=het, 1/1=hom alt) |
| `GQ` | Genotype quality (Phred-scaled) |
| `DP` | Read depth |
| `AD` | Allelic depth (ref,alt) |
| `VAF` | Variant allele fraction |
| `PL` | Phred-scaled genotype likelihoods |

### CSV Lineage Report (Pangolin)

```csv
taxon,lineage,SH-alrt,UFbootstrap,lineages_version,status,note
sample,BA.2,97.3,98,2022-10-01,passed_qc,
```

### TFRecord Format (DeepVariant)

Binary Protocol Buffer format used by TensorFlow. Each record encodes:
- Pileup image tensor (height × width × channels)
- Reference sequence context
- Variant candidate metadata

---

## Data Flow Diagrams

### Complete Workspace Data Flow

```mermaid
flowchart TD
    SRA[NCBI SRA / ENA\nRaw sequencing data] --> DL[Download FASTQ\nfasterq-dump / fastq-dump]
    DL --> QC[Quality control\ncutadapt / trimmomatic\nAdapter removal]

    QC --> BWA[BWA MEM\nbwa mem]
    QC --> BT2[Bowtie2\nbowtie2]
    QC --> PEAR[PEAR merging\nfor SAVAGE input]

    BWA --> BAM1[BAM file]
    BT2 --> BAM2[Sorted indexed BAM]

    BAM2 --> DV1[DeepVariant\nmake_examples]
    DV1 --> DV2[call_variants\nnvidia-docker]
    DV2 --> DV3[postprocess_variants]
    DV3 --> VCF[output.vcf]

    PEAR --> SAV[SAVAGE\nassembly pipeline]
    SAV --> HAPLOTYPES[contigs_stage_c.fasta\nhaplotype sequences]
    HAPLOTYPES --> FREQ[Frequency estimates]
    HAPLOTYPES --> STR[Strain count]

    HAPLOTYPES --> PANGO[Pangolin\nlineage assignment]
    PANGO --> CSV[lineage_report.csv]

    BAM1 --> STRAIN[Strain count estimation\nestimate_strain_count.py]
    STRAIN --> QC2[quick-cliques]
    QC2 --> LB[Lower bound on\nstrain count]
```

### Reference Genome Index Files

```mermaid
graph LR
    REF[NC_045512.2.fasta\nor SARS2_ref.fasta] --> SI[samtools faidx\n→ .fai]
    REF --> BI[bwa index\n→ .amb .ann .bwt .pac .sa]
    REF --> B2I[bowtie2-build\n→ .1.bt2 .2.bt2 .3.bt2\n.4.bt2 .rev.1.bt2 .rev.2.bt2]
```

---

## Common Workflows

### Download Sample from NCBI SRA

```bash
# Install SRA tools
conda install -c bioconda sra-tools

# Download paired-end reads
fasterq-dump --split-files SRR11954102 -O ./SRR11954102/
```

### Full BWA + DeepVariant Variant Calling

```bash
REF=SARS2_ref.fasta
SAMPLE=SRR11954102
OUTDIR=${SAMPLE}/

# 1. Index reference (once)
bwa index $REF
samtools faidx $REF

# 2. Align
bwa mem $REF ${SAMPLE}_1.fastq ${SAMPLE}_2.fastq \
    | samtools view -bS - \
    | samtools sort -o ${OUTDIR}/${SAMPLE}_sorted.bam
samtools index ${OUTDIR}/${SAMPLE}_sorted.bam

# 3. make_examples
docker run -v $HOME:$HOME IMAGE \
    /opt/deepvariant/bin/make_examples \
    --mode calling \
    --ref $REF \
    --reads ${OUTDIR}/${SAMPLE}_sorted.bam \
    --examples ${OUTDIR}/test_set.tfrecord@64.gz \
    --sample_name $SAMPLE

# 4. call_variants (GPU)
nvidia-docker run -v $HOME:$HOME IMAGE \
    /opt/deepvariant/bin/call_variants \
    --outfile ${OUTDIR}/candidates.tfrecord \
    --examples ${OUTDIR}/test_set.tfrecord@64.gz \
    --checkpoint /opt/models/wgs/model.ckpt

# 5. postprocess_variants
docker run -v $HOME:$HOME IMAGE \
    /opt/deepvariant/bin/postprocess_variants \
    --infile ${OUTDIR}/candidates.tfrecord \
    --outfile ${OUTDIR}/output.vcf \
    --ref $REF
```

### Full SAVAGE Haplotype Assembly (Reference-Guided)

```bash
REF=NC_045512.2.fasta
SAMPLE=SRR17676821
WORKDIR=${SAMPLE}_savage/

mkdir -p $WORKDIR
cp savage_config.yaml $WORKDIR/
cd $WORKDIR

# Edit savage_config.yaml: set REF, SINGLES_FILE, SPLIT_NUM, etc.

# Run via Snakemake
snakemake --cores 8

# Or run directly
savage \
    -s singles.fastq \
    -p1 paired1.fastq \
    -p2 paired2.fastq \
    --split 10 \
    --min_overlap_len 200 \
    --num_threads 8 \
    --ref $REF
```

### Pangolin Lineage Assignment

```bash
# Activate environment
conda activate pangolin

# Update lineage data first
pangolin --update-data

# Run on SAVAGE output
pangolin contigs_stage_c.fasta \
    --outdir pangolin_output/ \
    --outfile lineage_report.csv \
    --threads 4

# View results
cat pangolin_output/lineage_report.csv
```

### Strain Count Estimation

```bash
# Align SAVAGE contigs to reference
bwa mem NC_045512.2.fasta contigs_stage_c.fasta \
    | samtools view -bS - \
    | samtools sort -o REF_aln.bam
samtools index REF_aln.bam
samtools view REF_aln.bam > REF_aln.sam

# Estimate strain count
cd savage/repo/
python estimate_strain_count.py \
    --sam ../../REF_aln.sam \
    --ref ../../NC_045512.2.fasta \
    --verbose

# Results in strain_count/cliques*.txt
```
