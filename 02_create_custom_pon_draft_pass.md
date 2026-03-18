# Creating a Custom Panel of Normals (PoN)

While the GDC provides a pre-computed Panel of Normals (`gatk4_mutect2_4136_pon.vcf`) for Mutect2, downloading it requires a dbGaP authorization token because it is built from protected TCGA patient data.

If you do not have dbGaP access, or if you want to use a PoN made from sequencing data that matches your own lab's exact sequencing protocols, you can build a custom PoN locally.

This draft follows the **replicate-based tutorial workflow** and is intended to match the file layout used by the rest of this tutorial.

> [!NOTE]
> **Practical guidance:** A real production PoN should be built from many independent normal samples sequenced on the same platform as your tumors, ideally 40+ when possible. This tutorial uses **2 artificial replicates** created from one normal BAM only to demonstrate the commands on a laptop.

---

## Workflow Overview: Real-World vs. Tutorial

To make this tutorial runnable in minutes rather than weeks, we simulate a multi-sample PoN by downsampling one normal BAM into two artificial replicates.

### Real-World Production PoN

In a real clinical or research setting, you would process many distinct normal biological samples. No downsampling or sample renaming is needed.

![Real-World Production PoN Workflow](images/workflows/real_world_pon_workflow.drawio.svg)

**View Workflow:** [real_world_pon_workflow.drawio](diagrams/real_world_pon_workflow.drawio)

### This Tutorial's Accelerated Workflow

Because we only have one public normal BAM for this tutorial, we create two downsampled replicates and rename their sample IDs so they can be imported together into GenomicsDB.

![Tutorial Accelerated PoN Workflow](images/workflows/tutorial_pon_workflow.drawio.svg)

**View Workflow:** [tutorial_pon_workflow.drawio](diagrams/tutorial_pon_workflow.drawio)

---

## Before You Start

This step assumes Step 1 already prepared:

- `reference_files/chr1.fa`
- `reference_files/chr1.fa.fai`
- `reference_files/chr1.dict`

Set up the working directories once:

```bash
BASE_DIR="/Volumes/CrucialX6/cancer_bioinfi/mutect"
DATA_DIR="$BASE_DIR/data"
REF_DIR="$BASE_DIR/reference_files"

mkdir -p "$DATA_DIR"
cd "$DATA_DIR"
```

---

## 1. Download the Tutorial BAM Slices

We will use the **HCC1143 normal and tumor cell line data** provided by the Broad Institute.

Because the full BAMs are very large, we download only a small slice of chromosome 1 (`chr1:1-10000000`) directly from the public storage bucket.

> **Why download the tumor slice here if this step is about the PoN?**
> The tumor BAM is **not** used to build the PoN itself, but later tutorial steps reuse the same `hcc1143_T_slice.bam` file. Downloading both slices here keeps the dataset consistent across the walkthrough.

```bash
NORMAL_BAM="https://storage.googleapis.com/gatk-best-practices/somatic-hg38/hcc1143_N_clean.bam"
TUMOR_BAM="https://storage.googleapis.com/gatk-best-practices/somatic-hg38/hcc1143_T_clean.bam"
REGION="chr1:1-10000000"

echo "Slicing Normal BAM..."
samtools view -h -o hcc1143_N_slice.bam "$NORMAL_BAM" "$REGION"
samtools index hcc1143_N_slice.bam

echo "Slicing Tumor BAM for later tutorial steps..."
samtools view -h -o hcc1143_T_slice.bam "$TUMOR_BAM" "$REGION"
samtools index hcc1143_T_slice.bam
```

---

## 2. Create Artificial Normal Replicates

We now downsample the normal slice twice to create two pseudo-independent normal inputs. These are not biologically independent samples; they are just a lightweight stand-in so the PoN workflow can be demonstrated.

```bash
# Create two downsampled normal replicate BAMs
samtools view -s 44.5 -b hcc1143_N_slice.bam > normal_rep1_raw.bam
samtools view -s 45.5 -b hcc1143_N_slice.bam > normal_rep2_raw.bam

# Rename the internal sample names so GenomicsDB sees them as separate samples
gatk AddOrReplaceReadGroups \
    -I normal_rep1_raw.bam \
    -O normal_rep1.bam \
    -RGID 1 -RGLB lib1 -RGPL illumina -RGPU unit1 -RGSM normal_rep1

gatk AddOrReplaceReadGroups \
    -I normal_rep2_raw.bam \
    -O normal_rep2.bam \
    -RGID 2 -RGLB lib2 -RGPL illumina -RGPU unit2 -RGSM normal_rep2

samtools index normal_rep1.bam
samtools index normal_rep2.bam
```

> **Why rename the samples?**
> Both downsampled BAMs came from the same original normal and therefore start with the same internal `SM` tag. GenomicsDB expects each sample name to be unique, so we assign `normal_rep1` and `normal_rep2`.

---

## 3. Run Mutect2 in Tumor-Only Mode on Each Normal

To build a PoN, we run `Mutect2` on each normal BAM **as if it were a tumor**. Any recurrent calls observed across these normals become evidence for systematic artifacts or recurrent germline/background sites.

```bash
gatk Mutect2 \
    -R "$REF_DIR/chr1.fa" \
    -I normal_rep1.bam \
    -max-mnp-distance 0 \
    -L chr1:1-10000000 \
    -O normal_rep1_for_pon.vcf.gz

gatk Mutect2 \
    -R "$REF_DIR/chr1.fa" \
    -I normal_rep2.bam \
    -max-mnp-distance 0 \
    -L chr1:1-10000000 \
    -O normal_rep2_for_pon.vcf.gz
```

Important details:

- `-max-mnp-distance 0` prevents Mutect2 from collapsing nearby SNVs into multi-nucleotide polymorphisms during PoN generation.
- `-L chr1:1-10000000` keeps the tutorial limited to the same chr1 slice used throughout the walkthrough.
- In a real workflow, you would repeat this for many true normal samples instead of just two artificial replicates.

---

## 4. Import the Normal VCFs into GenomicsDB

Next, we merge the per-normal VCFs into a GenomicsDB workspace.

```bash
PON_DB="$DATA_DIR/pon_db"

# GenomicsDBImport fails if the output directory already exists
rm -rf "$PON_DB"

gatk GenomicsDBImport \
    -R "$REF_DIR/chr1.fa" \
    -L chr1:1-10000000 \
    --genomicsdb-workspace-path "$PON_DB" \
    -V normal_rep1_for_pon.vcf.gz \
    -V normal_rep2_for_pon.vcf.gz
```

If you had 40 real normals, you would add one `-V sample_for_pon.vcf.gz` line per sample.

---

## 5. Create the Final PoN VCF

Now we collapse the GenomicsDB workspace into the final PoN file used later by tumor-normal `Mutect2`.

```bash
gatk CreateSomaticPanelOfNormals \
    -R "$REF_DIR/chr1.fa" \
    -V gendb://"$PON_DB" \
    -O custom_tutorial_pon.vcf.gz
```

This produces:

- `custom_tutorial_pon.vcf.gz`
- `custom_tutorial_pon.vcf.gz.tbi`

Later, the main tumor-normal calling step uses this exact file with:

```bash
-pon data/custom_tutorial_pon.vcf.gz
```

---

## 6. Verify the Output

### Verification

You can inspect the resulting file to ensure variant sites were recorded:

```bash
gzcat custom_tutorial_pon.vcf.gz | grep -v "^#" | head -5
```

> **Visualizing the final output:** When successfully loaded and visualized downstream, the PoN data provides crucial filtration context. Below is an example screenshot of the expected Panel of Normals output visualization:
>
> ![Panel of Normals Output](images/screenshots/pon.png)
>
> **Understanding the Output (Example: `chr1 14464`):**
>
> - **`#CHROM`, `POS`, `REF`, `ALT`:** The genomic coordinates and the specific allele change observed across our normal replicates. For position `14464`, we saw an `A` allele turning into a `T` allele.
> - **`INFO` Column (BETA & FRACTION):** This is the core of the PoN. Unlike standard VCFs that just say "this variant exists," a PoN provides a statistical model for the *noise profile* at this specific site. Mutect2 uses a beta-binomial model to distinguish true somatic mutations from systemic background noise.
>   - **`FRACTION`:** Represents the proportion of independent normal samples in the panel that exhibited this variant. For `chr1:14464`, `FRACTION=1.00` means 100% (both our replicates) had this alt allele. In a real PoN with 40 samples, a fraction of `0.05` would mean the variant was found in 2 out of 40 normals. A higher fraction means the variant is heavily recurrent in healthy tissue or is a very common technical artifact.
>   - **`BETA = <alpha>,<beta>`:** These are the two parameters of the Beta distribution modeling the alt allele fraction background noise. For `chr1:14464`, `BETA=88.66,44.33`. The `alpha` (88.66) roughly corresponds to the total number of reads supporting the *alternate* (artifactual/germline `T`) allele across all normals. The `beta` (44.33) roughly corresponds to the total number of reads supporting the *reference* (`A`) allele. When Mutect2 evaluates a tumor sample, if it sees a `T` at this site, it checks this 88:44 ratio to gauge: "Is the number of `T` reads in this tumor simply what we'd expect from the background noise/germline variation modeled in the PoN?" If yes, the variant gets filtered.

---

## What This Step Produces for Later Steps

After this step, the important file is:

```text
data/custom_tutorial_pon.vcf.gz
```

The later tumor-normal `Mutect2` step uses this PoN to suppress recurrent technical artifacts and background sites.

---

## Next Step

➡️ [Step 3 — Calculate Contamination](03_calculate_contamination.md)
