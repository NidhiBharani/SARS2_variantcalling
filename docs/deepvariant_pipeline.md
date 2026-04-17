# DeepVariant Variant Calling Pipeline

DeepVariant is a deep-learning–based variant caller developed by Google. Rather than using hand-crafted heuristics, it encodes each candidate variant locus as a pileup image and uses an **Inception-v3 convolutional neural network** to classify each site as homozygous reference, heterozygous, or homozygous alternate.

---

## Table of Contents

1. [Background](#background)
2. [Reference Genome Preparation](#reference-genome-preparation)
3. [Read Alignment](#read-alignment)
4. [DeepVariant Three-Step Workflow](#deepvariant-three-step-workflow)
   - [Step 1 — make_examples](#step-1--make_examples)
   - [Step 2 — call_variants](#step-2--call_variants)
   - [Step 3 — postprocess_variants](#step-3--postprocess_variants)
5. [Docker Execution](#docker-execution)
6. [Output Files](#output-files)
7. [Troubleshooting](#troubleshooting)
8. [Full Command Reference](#full-command-reference)

---

## Background

Traditional variant callers (GATK HaplotypeCaller, FreeBayes, etc.) apply statistical models built on prior biological assumptions. DeepVariant treats variant calling as a computer-vision image classification task:

- Each candidate position is rendered as a **pileup image** (height = reads, width = genomic window, depth = base/quality/strand channels).
- The image is fed to an **Inception-v3** CNN trained on ground-truth variant datasets.
- The network outputs posterior probabilities for three genotype classes.

This approach is especially powerful for non-standard organisms (like viruses) where classical model assumptions may not hold.

---

## Reference Genome Preparation

The SARS-CoV-2 reference sequence **NC_045512.2** (Wuhan-Hu-1) is indexed for both BWA and Bowtie2.

```
run_SARS2/
├── SARS2_ref.fasta          ← Reference FASTA (29,903 bp)
├── SARS2_ref.fasta.fai      ← Samtools FASTA index
├── SARS2_ref.1.bt2          ┐
├── SARS2_ref.2.bt2          │ Bowtie2 index
├── SARS2_ref.3.bt2          │
├── SARS2_ref.4.bt2          │
├── SARS2_ref.rev.1.bt2      │
├── SARS2_ref.rev.2.bt2      ┘
└── SARS2_BWA_ref_material/  ← BWA index (.amb .ann .bwt .pac .sa)
```

**Indexing commands (reference):**

```bash
# Samtools FASTA index
samtools faidx SARS2_ref.fasta

# BWA index
bwa index SARS2_ref.fasta

# Bowtie2 index
bowtie2-build SARS2_ref.fasta SARS2_ref
```

---

## Read Alignment

Sample **SRR11954102** uses both BWA MEM and Bowtie2 alignments. The sorted, indexed BAM is the input to DeepVariant.

```mermaid
flowchart TD
    R1[SRR11954102_1.fastq] --> ALN
    R2[SRR11954102_2.fastq] --> ALN
    ALN{Alignment\nMethod}
    ALN -- BWA MEM --> BWA[SRR11954102_bwa_mem.sam\n→ SRR11954102_bwa_mem.bam]
    ALN -- Bowtie2 --> BM[SRR11954102_bm_mapped.bam]
    BWA --> SORT[samtools sort]
    BM --> SORT2[samtools sort]
    SORT2 --> SORTED[SRR11954102_bm_mapped_sorted.bam]
    SORTED --> IDX[samtools index\n.bam.bai]
    IDX --> DV[DeepVariant input]
```

**Alignment commands (reference):**

```bash
# BWA MEM alignment
bwa mem SARS2_ref.fasta SRR11954102_1.fastq SRR11954102_2.fastq \
    > SRR11954102_bwa_mem.sam
samtools view -bS SRR11954102_bwa_mem.sam > SRR11954102_bwa_mem.bam

# Bowtie2 alignment
bowtie2 -x SARS2_ref -1 SRR11954102_1.fastq -2 SRR11954102_2.fastq \
    | samtools view -bS - > SRR11954102_bm_mapped.bam

# Sort and index
samtools sort SRR11954102_bm_mapped.bam -o SRR11954102_bm_mapped_sorted.bam
samtools index SRR11954102_bm_mapped_sorted.bam
```

---

## DeepVariant Three-Step Workflow

```mermaid
flowchart LR
    subgraph step1 [Step 1 · make_examples]
        ME_IN[Sorted BAM\n+ Reference FASTA] --> ME[make_examples\nPileup image generation\nCPU · Docker]
        ME --> TF[TFRecord shards\ntest_set.no_label.tfrecord@64.gz]
    end

    subgraph step2 [Step 2 · call_variants]
        TF2[TFRecord shards] --> CV[call_variants\nInception-v3 CNN inference\nGPU · nvidia-docker]
        CV --> CVO[Candidate output\nsample.tfrecord]
    end

    subgraph step3 [Step 3 · postprocess_variants]
        CVO2[Candidate TFRecord] --> PV[postprocess_variants\nGenotype calling\nCPU · Docker]
        PV --> VCF[output.vcf]
    end

    step1 --> step2 --> step3
```

### Step 1 — make_examples

Scans the BAM file and generates candidate variant pileup images encoded as TFRecord protobuf files. The `@64` suffix shards the output into 64 parallel files for downstream GPU parallelism.

```bash
docker run -v /home/nidhi:/home/nidhi \
    5389cc0325da \
    /opt/deepvariant/bin/make_examples \
    --mode calling \
    --ref    "/home/nidhi/Documents/SARS2_variantcalling/run_SARS2/SARS2_ref.fasta" \
    --reads  "/home/nidhi/Documents/SARS2_variantcalling/run_SARS2/SRR11954102/SRR11954102_bm_mapped_sorted.bam" \
    --examples "/home/nidhi/Documents/SARS2_variantcalling/run_SARS2/SRR11954102/test_set/test_set.no_label.tfrecord@64.gz" \
    --task 0 \
    --sample_name "SARS2_SRR11954102"
```

| Parameter | Description |
|-----------|-------------|
| `--mode calling` | Inference mode (not training) |
| `--ref` | Path to FASTA reference |
| `--reads` | Path to sorted, indexed BAM |
| `--examples` | Output path; `@64` = 64 shards |
| `--task 0` | Shard index when running in parallel |
| `--sample_name` | Label embedded in VCF output |

**Output:**
```
test_set/
└── test_set.no_label.tfrecord-00000-of-00064.gz   (+ 63 more shards)
```

### Step 2 — call_variants

Runs CNN inference on the TFRecord pileup images using the pretrained WGS model checkpoint. Requires GPU support via `nvidia-docker`.

```bash
nvidia-docker run -v /home/nidhi:/home/nidhi \
    5389cc0325da \
    /opt/deepvariant/bin/call_variants \
    --outfile   "/home/nidhi/Documents/SARS2_variantcalling/run_SARS2/SRR11954102/candidates/sample.tf" \
    --examples  "/home/nidhi/Documents/SARS2_variantcalling/run_SARS2/SRR11954102/test_set/test_set.no_label.tfrecord@64.gz" \
    --checkpoint /opt/models/wgs/model.ckpt
```

| Parameter | Description |
|-----------|-------------|
| `--outfile` | Output TFRecord with genotype posteriors |
| `--examples` | Input sharded TFRecord from make_examples |
| `--checkpoint` | Path to CNN model checkpoint (WGS model) |

**Note:** The log at `log/test_set.call_variants.log` shows the model was initialised with **random parameters** (no checkpoint was loaded), which means this was an exploratory/testing run. For real analysis, a valid model checkpoint is required.

### Step 3 — postprocess_variants

Converts the CNN posterior probabilities into a standard VCF file, applying the QUAL score, genotype likelihoods (GL), and genotype quality (GQ) fields.

```bash
docker run -v /home/nidhi:/home/nidhi \
    5389cc0325da \
    /opt/deepvariant/bin/postprocess_variants \
    --infile  "/home/nidhi/Documents/SARS2_variantcalling/run_SARS2/SRR11954102/candidates/sample.tfrecord" \
    --outfile "/home/nidhi/Documents/SARS2_variantcalling/run_SARS2/SRR11954102/output.vcf" \
    --ref     "/home/nidhi/Documents/SARS2_variantcalling/run_SARS2/SARS2_ref.fasta"
```

---

## Docker Execution

All three DeepVariant steps are run inside the Docker image `5389cc0325da`. The host filesystem is bind-mounted with `-v /home/nidhi:/home/nidhi` so the container can read input files and write output files.

```mermaid
graph TD
    HOST[Host Filesystem\n/home/nidhi/...] <-->|bind mount -v| DOCKER[Docker Container\nImage: 5389cc0325da\n/opt/deepvariant/bin/]
    DOCKER --> ME[make_examples]
    DOCKER --> CV[call_variants]
    DOCKER --> PV[postprocess_variants]
    GPU[GPU / nvidia-docker] --> CV
```

**Interactive shell for debugging:**
```bash
docker run -it -v /home/nidhi:/home/nidhi 5389cc0325da /bin/bash
```

---

## Output Files

```
SRR11954102/
├── test_set/
│   └── test_set.no_label.tfrecord-00000-of-00064.gz   ← pileup images
├── no_training_calls/
│   └── test_set.cvo.tfrecord.gz                        ← raw CNN predictions
├── candidates/
│   └── sample.tfrecord                                 ← candidate genotypes
├── log/
│   └── test_set.call_variants.log                      ← inference log
├── output.vcf                                          ← final variant calls
└── output.visual_report.html                           ← DeepVariant HTML report
```

### VCF Output Format

The `output.vcf` file follows VCF v4.2 specification:

| Column | Description |
|--------|-------------|
| CHROM | Chromosome / contig (NC_045512.2) |
| POS | 1-based genomic position |
| REF | Reference allele |
| ALT | Alternate allele(s) |
| QUAL | Phred-scaled quality score |
| FILTER | PASS or filter tags |
| INFO | Depth (DP), allele frequency (AF), etc. |
| FORMAT | GT:GQ:DP:AD:VAF:PL |

---

## Troubleshooting

| Issue | Cause | Solution |
|-------|-------|---------|
| `call_variants` exits with checkpoint error | No valid model checkpoint | Provide `--checkpoint` pointing to a downloaded DeepVariant model |
| Random parameters message in log | Model initialised without checkpoint | Ensure `model.ckpt` files exist at the checkpoint path |
| TFRecord file not found | `make_examples` did not complete | Check `--task` range covers all shards |
| `nvidia-docker` not found | Missing GPU runtime | Install nvidia-container-toolkit |

---

## Full Command Reference

```bash
# ── Step 0: Index reference ──────────────────────────────────────────────
samtools faidx SARS2_ref.fasta
bwa index SARS2_ref.fasta
bowtie2-build SARS2_ref.fasta SARS2_ref

# ── Step 0: Align reads ──────────────────────────────────────────────────
bowtie2 -x SARS2_ref \
    -1 SRR11954102_1.fastq -2 SRR11954102_2.fastq \
    | samtools view -bS - \
    | samtools sort -o SRR11954102_bm_mapped_sorted.bam
samtools index SRR11954102_bm_mapped_sorted.bam

# ── Step 1: make_examples ────────────────────────────────────────────────
docker run -v /home/nidhi:/home/nidhi 5389cc0325da \
    /opt/deepvariant/bin/make_examples \
    --mode calling \
    --ref SARS2_ref.fasta \
    --reads SRR11954102_bm_mapped_sorted.bam \
    --examples test_set/test_set.no_label.tfrecord@64.gz \
    --task 0 \
    --sample_name SARS2_SRR11954102

# ── Step 2: call_variants ────────────────────────────────────────────────
nvidia-docker run -v /home/nidhi:/home/nidhi 5389cc0325da \
    /opt/deepvariant/bin/call_variants \
    --outfile candidates/sample.tf \
    --examples test_set/test_set.no_label.tfrecord@64.gz \
    --checkpoint /opt/models/wgs/model.ckpt

# ── Step 3: postprocess_variants ─────────────────────────────────────────
docker run -v /home/nidhi:/home/nidhi 5389cc0325da \
    /opt/deepvariant/bin/postprocess_variants \
    --infile candidates/sample.tfrecord \
    --outfile output.vcf \
    --ref SARS2_ref.fasta
```
