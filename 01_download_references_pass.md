# Step 1 — Download Reference Files

**Pipeline:** GDC GATK4 MuTect2 Somatic Variant Calling  
**Source docs:** [GDC DNA-Seq WGS](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/DNA_Seq_WGS/) · [GDC Reference Files](https://gdc.cancer.gov/about-data/gdc-data-processing/gdc-reference-files)

---

## Why do we need these files?

Before calling any variants we need a set of **fixed reference resources** that
every step in the pipeline will point to. They are:

| File | Used by | Purpose |
|------|---------|---------|
| `GRCh38.d1.vd1.fa` | All steps | The human reference genome (GRCh38 + decoys + virus sequences) |
| `GRCh38.d1.vd1.fa.img` | `FilterAlignmentArtifacts` | A pre-built BWA-mem index image for fast read re-alignment |
| GATK indices (`.dict`, `.fai`) | All GATK tools | Sequence dictionary and FASTA index |
| `af-only-gnomad-common-biallelic.grch38.main.vcf.gz` | `GetPileupSummaries` | Common germline variants used to estimate contamination |
| `af-only-gnomad.hg38.vcf.gz` | `Mutect2` | Full gnomAD allele frequencies used as germline prior |
| `gatk4_mutect2_4136_pon.vcf` | `Mutect2` | Panel-of-Normals — learns sequencing/mapping artefacts |

> **Note:** The GDC uses **GRCh38.d1.vd1** — this is GRCh38 *plus* known viral
> decoy sequences (`vd1`) added to catch reads that would otherwise map
> ambiguously and create false variant calls.

---

## Prerequisites

```bash
# Tools you need installed
wget --version      # or curl
gatk --version      # GATK 4.x   (https://github.com/broadinstitute/gatk/releases)
md5sum --version    # usually pre-installed on Linux; use 'md5 -q' on macOS
```

Set up your working directory once:

```bash
# Adjust this path to wherever you want to store reference files
REF_DIR="/Volumes/CrucialX6/cancer_bioinfi/mutect/reference_files"
mkdir -p "$REF_DIR"
cd "$REF_DIR"
```

---

## File 1 — Reference FASTA (GRCh38.d1.vd1)

**Source:** GDC API (public, no login required)  
**Size:** ~875 MB (compressed tar)

```bash
# Download
wget -c -O GRCh38.d1.vd1.fa.tar.gz \
    "https://api.gdc.cancer.gov/data/254f697d-310d-4d7d-a27b-27fbf767a834"

# Verify integrity
echo "3ffbcfe2d05d43206f57f81ebb251dc9  GRCh38.d1.vd1.fa.tar.gz" | md5sum -c

# Extract
tar -xzf GRCh38.d1.vd1.fa.tar.gz
# → produces GRCh38.d1.vd1.fa (and possibly .fa.fai)
```

What you get: a multi-sequence FASTA containing:

- Human chromosomes (chr1..22, X, Y, M) — from NCBI GCA_000001405.15
- Unplaced/unlocalized contigs
- EBV + other virus decoy sequences

---

## File 2 — GATK Index Files (.dict + .fai)

These two small files are essential companions to the FASTA. Think of the
reference genome as a **very long book** with 3 billion characters spread
across 25 chapters (chromosomes). Without any index, every tool that needed
to find chromosome 7 would have to read the entire book from page 1 every
single time — painfully slow. The `.fai` and `.dict` solve two related but
distinct problems.

---

### `.fai` — The Page-Number Index (FASTA Index)

**What problem does it solve?**

A FASTA file is just a plain text file. There is no internal structure that
lets a program jump to chromosome 7 directly. Without `.fai`, a tool like
`samtools` or GATK would have to read through the **entire file from byte 0**
every time it needed a chromosome — that's hundreds of MB of sequential reads
just to get to the chromosome you want. For a pipeline that accesses the
reference thousands of times across millions of reads, this would be
catastrophically slow.

**What does it contain?**

The `.fai` records the **exact byte position** in the FASTA file where each
chromosome starts, along with some line-length metadata:

```
#name      length        byte_offset   bases/line   bytes/line
chr1       248956422     52            60            61
chr2       242193529     253404903     60            61
chr3       198295559     504827550     60            61
...
```

- **`name`** — chromosome name (must match exactly what is in your BAM/VCF)
- **`length`** — total number of bases in that chromosome
- **`byte_offset`** — where to seek in the file to start reading that chromosome
- **`bases/line`** — how many bases per line in the FASTA
- **`bytes/line`** — same but including the newline character

Armed with this table, `samtools`, GATK, and `bcftools` can seek directly to
any chromosome in **microseconds**, regardless of file size.

**What happens without it?**

Every major bioinformatics tool will refuse to run and print an error like:

```
Error: File 'GRCh38.d1.vd1.fa' does not have a .fai index.
Run 'samtools faidx GRCh38.d1.vd1.fa' to create one.
```

---

### `.dict` — The Sequence Dictionary (Formal Chromosome Registry)

**What problem does it solve?**

Different sequencing centers, aligners, and VCF callers sometimes use slightly
different chromosome naming conventions. Common mismatches include:

| Style A (UCSC) | Style B (Ensembl/NCBI) |
|----------------|------------------------|
| `chr1` | `1` |
| `chrX` | `X` |
| `chrM` | `MT` |

If your tumor BAM was aligned with `chr1` naming but your reference `.dict`
listed `1`, a variant caller would silently fail to match reads to reference
positions, producing **wrong or empty results** — potentially with no error
message. The `.dict` is GATK's way of catching this class of bugs early.

**What does it contain?**

It is a SAM-format header file. Each `@SQ` line registers one chromosome:

```
@HD    VN:1.6
@SQ    SN:chr1    LN:248956422    M5:6aef897c3d6ff0c78aff06ac189178dd    UR:GRCh38.d1.vd1.fa
@SQ    SN:chr2    LN:242193529    M5:f98db672eb0993dcfdabafe2a882905c    UR:GRCh38.d1.vd1.fa
@SQ    SN:chrX    LN:156040895    M5:2b3a55ff7f58eb308420c8a9b11cac50    UR:GRCh38.d1.vd1.fa
```

- **`SN`** — sequence name (chromosome name) — must appear identically in BAM and VCF headers
- **`LN`** — sequence length in bases
- **`M5`** — MD5 checksum of the chromosome sequence — proves files came from the same reference build
- **`UR`** — URI of the source FASTA

Before GATK runs any tool, it reads the `.dict` and cross-checks it against
the headers of every BAM and VCF you provide. If chromosome names or lengths
don't match, GATK stops immediately with a clear error, protecting you from
running a whole pipeline only to get garbage output at the end.

**Real example of what it catches:**

```bash
# BAM header says:   @SQ SN:1   LN:248956422
# .dict says:        @SQ SN:chr1 LN:248956422

# GATK will throw:
# ERROR: Input files have incompatible reference sequences.
# The contig order in the BAM does not match the reference dictionary.
```

This kind of mismatch is one of the most common errors beginners encounter — the
`.dict` makes it detectable in seconds rather than hours of debugging.

---

### Summary

| File | Analogy | Enables | What happens without it |
|------|---------|---------|------------------------|
| `.fai` | Page numbers in a book | Direct random access to any chromosome by byte position | Tools refuse to run; would need to scan entire FASTA each time |
| `.dict` | Official chromosome registry | Cross-file consistency checks between BAM, VCF, and reference | Silent wrong results or late-stage cryptic errors from name mismatches |

---

## File 3 — Reference Image (.img) and Indexing (Tutorial Optimization)

The `.img` file is a BWA-mem index packed into a single file.  
`FilterAlignmentArtifacts` (Step 5) uses it to re-align suspect reads on the fly.

> **💡 Tutorial Optimization: Using Chromosome 1 Only**  
> Building the BWA-MEM index for the entire 3GB genome takes over an hour and up to 10GB of RAM. For this tutorial, we will extract just **chr1** from the reference and build the indices and image only for that chromosome to save time and memory.

Instead of downloading pre-computed indices, we will generate them locally for our specific `chr1` subset. Execute the following commands:

```bash
# 1. Extract chr1 from the main reference FASTA
samtools faidx GRCh38.d1.vd1.fa chr1 > chr1.fa

# 2. Create the FASTA index (.fai) and Sequence Dictionary (.dict) for chr1
samtools faidx chr1.fa
gatk CreateSequenceDictionary -R chr1.fa

# 3. Create the standard BWA index for chr1
bwa index chr1.fa

# 4. Build the final BWA-MEM .img file from the chr1 FASTA and index
gatk BwaMemIndexImageCreator \
    -I chr1.fa \
    -O chr1.fa.img
```

---

## What is a VCF file?

Before downloading these files it helps to understand the format, because both
Files 4 and 5 are VCFs.

**VCF (Variant Call Format)** is the standard plain-text file format for
storing DNA variants — SNPs, indels, structural changes — anywhere in the genome.
Every row records one variant site.

```
##fileformat=VCFv4.2                            ← metadata/header lines (start with ##)
##INFO=<ID=AF,Number=A,Type=Float,...>          ← definition of INFO fields
#CHROM  POS       ID   REF  ALT  QUAL  FILTER  INFO
chr1    925952    .    G    A    .     .        AF=0.00012
chr1    931279    .    T    C    .     .        AF=0.023
chr1    935222    .    C    T    .     .        AF=0.41
```

| Column | What it means |
|--------|--------------|
| `CHROM` | Chromosome name |
| `POS` | 1-based position on that chromosome |
| `ID` | rsID if known, `.` otherwise |
| `REF` | Reference base(s) at this position |
| `ALT` | Alternate allele(s) observed |
| `QUAL` | Phred-scaled quality score |
| `FILTER` | `PASS` or names of failed filters |
| `INFO` | Key=value annotations — this is where `AF` lives |

The `.gz` extension means the file is bgzip-compressed (block gzip), which
allows random access. The accompanying `.tbi` file is a tabix index — analogous
to `.fai` for FASTAs — so tools can jump directly to any genomic region without
reading the whole VCF.

---

## What is gnomAD?

**gnomAD** (Genome Aggregation Database) compiles sequencing data from
**125,000+ healthy individuals** across many ancestries. For every genomic
position where variation was observed, it records the **allele frequency (AF)**:
what fraction of the population carries the alternate allele.

- `AF=0.001` → rare variant, seen in 0.1% of people
- `AF=0.41`  → common variant, seen in 41% of people

This matters for somatic variant calling because a mutation found in 41% of the
healthy population is almost certainly a **germline SNP**, not a tumour-specific
somatic mutation. Mutect2 uses these frequencies to avoid reporting germline
variants as somatic.

The full gnomAD VCF is huge — it has dozens of annotations per site (ancestry-
specific AFs, homozygote counts, coverage histograms, etc.). For Mutect2 only
the `AF` tag is needed, so the Broad pre-processed it to keep only that field,
producing the much smaller **AF-only** files used here.

---

## File 4 — Common Variant Reference (for contamination estimation)

**File:** `af-only-gnomad-common-biallelic.grch38.main.vcf.gz`  
**Source:** Broad Institute GATK best-practices GCS bucket (public)  
**Used by:** `GetPileupSummaries` → `CalculateContamination` (Step 3)

```bash
# VCF
wget -c -O af-only-gnomad-common-biallelic.grch38.main.vcf.gz \
    "https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad-common-biallelic.grch38.main.vcf.gz"

# Tabix index
wget -c -O af-only-gnomad-common-biallelic.grch38.main.vcf.gz.tbi \
    "https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad-common-biallelic.grch38.main.vcf.gz.tbi"
```

**What is it?**

This is the GDC-style common-variant contamination resource: a highly filtered subset of gnomAD containing only sites where:

- The variant is **biallelic** (exactly one REF and one ALT — no multi-allelic sites)
- The population AF is **> 5%** (common in the general population)

**Why only common biallelic sites?**

`GetPileupSummaries` works by counting how many reads support REF vs ALT at
thousands of known variant sites across the genome. It then hands that table
to `CalculateContamination`, which uses the ratio to estimate what fraction of
your tumour sample's DNA came from a contaminant.

This only works reliably at sites where:

1. You **expect** to see the ALT allele (because it's common in the population)
2. You can clearly distinguish the two alleles (biallelic = only two possibilities)

Rare variants are uninformative: if you see an ALT read at a site with AF=0.001,
you can't tell if it came from a real variant or from contamination. Common
variants give a clean signal.

---

## File 4b — Chromosomal Intervals (for strict GDC WGS contamination)

**File:** `gdc_wgs_chromosomal_intervals.bed`  
**Used by:** `GetPileupSummaries` via `-L`

The GDC WGS contamination step uses **chromosomal-level intervals** separately from the common-variant VCF. In this repo we materialize that as a BED file covering `chr1-22`, `chrX`, `chrY`, and `chrM`.

```bash
grep -E '^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)[[:space:]]' GRCh38.d1.vd1.fa.fai \
    | awk 'BEGIN{OFS="\t"} {print $1,0,$2}' \
    > gdc_wgs_chromosomal_intervals.bed
```

---

## File 5 — Germline Resource (full gnomAD AF-only)

**File:** `af-only-gnomad.hg38.vcf.gz`  
**Source:** Broad Institute GATK best-practices GCS bucket (public)  
**Used by:** `Mutect2` (Step 3)

```bash
# VCF (~3 GB)
wget -c -O af-only-gnomad.hg38.vcf.gz \
    "https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz"

# Tabix index
wget -c -O af-only-gnomad.hg38.vcf.gz.tbi \
    "https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz.tbi"
```

**What is it?**

gnomAD lifted to hg38, stripped to only the `AF` field. It covers the full
genome (not just common sites) because Mutect2 needs population frequency
information for **every candidate variant it considers**, rare or common.

**How does Mutect2 use it?**

When Mutect2 sees a candidate variant it calculates two probabilities:

1. **P(somatic)** — probability this is a real tumour mutation
2. **P(germline)** — probability this is just a germline SNP the patient was born with

The gnomAD AF feeds into P(germline). At a site with `AF=0.3` (seen in 30% of
people), it is highly likely to be germline; at a site with `AF=0.000001`, the
prior shifts strongly toward somatic. Without this file, Mutect2 would have no
population context and would produce far more false positives.

---

### Summary: how the two gnomAD files differ

| File | AF threshold | Used by | Role |
|------|-------------|---------|------|
| `af-only-gnomad-common-biallelic.grch38.main.vcf.gz` | Common biallelic sites | `GetPileupSummaries` | Count REF/ALT reads at common germline SNP sites → estimate contamination |
| `af-only-gnomad.hg38.vcf.gz` | All AFs (full gnomAD) | `Mutect2` | Germline prior → distinguish somatic from inherited variants |

---

## File 6 — Panel of Normals (PoN) ⚠️ Controlled Access

**File:** `gatk4_mutect2_4136_pon.vcf.tar`  
**Source:** GDC (requires dbGaP authorisation)  
**UUID:** `6c4c4a48-3589-4fc0-b1fd-ce56e88c06e4`  
**Size:** ~92 MB

---

### What is a Panel of Normals?

Even in **perfectly normal tissue** with no cancer, sequencing is not perfect.
PCR amplification, sequencing chemistry, and read alignment all introduce
systematic errors — and critically, these errors tend to **appear at the same
genomic positions repeatedly** because they are caused by local sequence
features (GC-rich regions, repetitive elements, hairpin structures), not by
biology.

Examples of artefacts that recur at the same sites:

- Oxidative damage (8-oxo-G) causing G→T errors — common in FFPE samples
- End-repair artefacts introducing false C→T transitions
- Misalignment in repetitive regions (e.g., tandem repeats) causing apparent indels
- Strand slippage artefacts in homopolymer runs

If you called Mutect2 with only the gnomAD germline resource, it would have no
way to know that position chr3:45,000,123 is a known PCR hotspot that always
produces a fake T→C call. It would report it as a somatic mutation.

**The Panel of Normals fixes this** by telling Mutect2: *"I have seen this site
called as a variant in many healthy normal samples — so it cannot be a real
somatic mutation; suppress it."*

---

### How is the GDC PoN built?

The GDC PoN was constructed following the GATK best-practices workflow:

1. **Normal samples only** — 4,136 blood/normal tissue samples from TCGA were
   selected (no tumour samples).
2. **Each normal was run through Mutect2 in tumour-only mode** — this generates
   a raw VCF of apparent "mutations" even though there is no tumour; these are
   all artefacts or germline variants.
3. **Sites called in ≥ 2 normals were retained** — a site recurring in multiple
   independent normal samples is almost certainly an artefact or common germline
   variant, not biology.
4. **The individual VCFs were merged** using `CreateSomaticPanelOfNormals` into
   a single PoN VCF, recording at each site the number of normals that had a call
   there.

The resulting VCF looks like a normal variant file, but each row represents a
**site to be blacklisted**, not a real somatic variant:

```
#CHROM  POS       ID  REF  ALT  ...  INFO
chr1    1234567   .   C    T    ...  POPAF=2.699        ← seen in many normals
chr1    9876543   .   G    A    ...  POPAF=1.301
```

`POPAF` = population allele frequency estimate in the panel (log10 scale).

---

### Why does Mutect2 need both gnomAD AND a PoN?

They solve **different problems**:

| Resource | Filters | Problem it solves |
|----------|---------|-------------------|
| `af-only-gnomad.hg38.vcf.gz` | Germline SNPs common in the population | Stops reporting inherited variants as somatic |
| PoN `gatk4_mutect2_4136_pon.vcf` | Technical artefacts specific to the sequencing platform | Stops reporting recurrent PCR/alignment errors as somatic |

gnomAD knows nothing about your sequencer. The PoN knows nothing about population
genetics. Together they cover both failure modes.

---

### Why is it controlled access?

The PoN was built from **TCGA patient normal samples**. Even though the signal
extracted is technical (artefact sites), the underlying raw data is human clinical
sequencing data with associated patient identifiers. US regulations (HIPAA + NIH
policy) require dbGaP authorisation before you can access any file derived from
this data.

> You do **not** need dbGaP access to run the pipeline on your own data — you
> could build your own PoN from your local normal samples. The GDC PoN is just
> the one pre-built for you from TCGA-matched normals.

---

### How to download the GDC PoN

**Step 1 — Get a GDC token**

Log in at [https://portal.gdc.cancer.gov](https://portal.gdc.cancer.gov) with
your NIH/eRA Commons account (requires approved dbGaP access), then:

- Click your username → **Download Token**
- Save it as `gdc-user-token.txt`

**Step 2 — Install gdc-client**

```bash
# macOS (download from GDC)
curl -O https://gdc.cancer.gov/files/public/file/gdc-client_v1.6.1_OSX_x64.zip
unzip gdc-client_v1.6.1_OSX_x64.zip
chmod +x gdc-client
sudo mv gdc-client /usr/local/bin/
```

**Step 3 — Download with your token**

```bash
gdc-client download 6c4c4a48-3589-4fc0-b1fd-ce56e88c06e4 \
    -t /path/to/gdc-user-token.txt \
    -d "$REF_DIR"
# → downloads into $REF_DIR/6c4c4a48-3589-4fc0-b1fd-ce56e88c06e4/
```

**Step 4 — Extract**

```bash
cd "$REF_DIR/6c4c4a48-3589-4fc0-b1fd-ce56e88c06e4"
tar -xvf gatk4_mutect2_4136_pon.vcf.tar
# → produces gatk4_mutect2_4136_pon.vcf (and index files)

# Verify file integrity
echo "725d891e02ca93edaabac8b09322439e  gatk4_mutect2_4136_pon.vcf.tar" | md5sum -c
```

**Step 5 — Move to your reference directory**

```bash
mv gatk4_mutect2_4136_pon.vcf* "$REF_DIR/"
```

---

## Verify Your Directory

After all downloads and extractions, your `reference_files/` folder should
contain at minimum:

```
reference_files/
├── GRCh38.d1.vd1.fa                                     # Reference FASTA
├── GRCh38.d1.vd1.fa.fai                                 # FASTA index
├── GRCh38.d1.vd1.dict                                   # Sequence dictionary
├── chr1.fa                                              # Chromosome 1 subset FASTA
├── chr1.fa.img                                          # BWA-mem image (chr1 only)
├── af-only-gnomad-common-biallelic.grch38.main.vcf.gz   # Common variants
├── af-only-gnomad-common-biallelic.grch38.main.vcf.gz.tbi
├── af-only-gnomad.hg38.vcf.gz                           # Germline resource
├── af-only-gnomad.hg38.vcf.gz.tbi
└── gatk4_mutect2_4136_pon.vcf                           # Panel of Normals (PoN)
```

Quick sanity check:

```bash
ls -lh "$REF_DIR"

# Confirm the FASTA is indexed properly
gatk ValidateSamFile \
    --REFERENCE_SEQUENCE "$REF_DIR/GRCh38.d1.vd1.fa" \
    --MODE SUMMARY
# If no errors are printed, the reference is ready to use.
```

---

---

## Next Step

➡️ [Step 2 — Calculate Contamination](02_calculate_contamination.md)
