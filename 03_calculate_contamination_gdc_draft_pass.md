# Step 3: Calculate Contamination

One of the unique challenges with somatic variant calling is cross-sample contamination. If a small amount of DNA from another sample mixed into your tumor sample during sequencing preparation, Mutect2 needs to know about it. Otherwise, low-level contaminating germline alleles can look like somatic mutations.

This draft follows the **GDC DNA-Seq WGS contamination workflow directly**:

1. Run `GetPileupSummaries` on the normal BAM.
2. Run `GetPileupSummaries` on the tumor BAM.
3. Run `CalculateContamination` using the tumor pileups matched to the normal pileups.

> [!NOTE]
> Make sure `gatk` is already on your `PATH`. The commands below follow the GDC WGS structure with `-R`, a common-variant resource for `-V`, and a separate chromosomal interval file for `-L`.

---

## Workflow Overview

![GDC Contamination Workflow](images/workflows/03_gdc_contamination_workflow.drawio.svg)

📄 **[View GDC Contamination Workflow Diagram](diagrams/03_gdc_contamination_workflow.drawio)**

This step uses the original matched pair again, not the simulated PoN replicates from Step 2:

- `data/hcc1143_N_slice.bam`
- `data/hcc1143_T_slice.bam`

It also depends on three reference-side inputs:

- `reference_files/GRCh38.d1.vd1.fa`
- `reference_files/af-only-gnomad-common-biallelic.grch38.main.vcf.gz`
- `reference_files/gdc_wgs_chromosomal_intervals.bed`

### How to get the BED file

Build it directly from the reference index:

```bash
grep -E '^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)[[:space:]]' reference_files/GRCh38.d1.vd1.fa.fai \
    | awk 'BEGIN{OFS="\t"} {print $1,0,$2}' \
    > reference_files/gdc_wgs_chromosomal_intervals.bed
```

This produces one BED interval per chromosome for `chr1-22`, `chrX`, `chrY`, and `chrM`.

---

## 1. Get Pileup Summaries

`GetPileupSummaries` counts REF and ALT reads at known common germline SNP sites. In the strict GDC WGS layout:

- `-R` is the full reference genome
- `-V` is the common-variant contamination resource
- `-L` is a separate set of chromosomal intervals

### For the Normal Sample

```bash
gatk GetPileupSummaries \
    -R reference_files/GRCh38.d1.vd1.fa \
    -I data/hcc1143_N_slice.bam \
    -V reference_files/af-only-gnomad-common-biallelic.grch38.main.vcf.gz \
    -L reference_files/gdc_wgs_chromosomal_intervals.bed \
    -O data/normal_pileups.table
```

### For the Tumor Sample

```bash
gatk GetPileupSummaries \
    -R reference_files/GRCh38.d1.vd1.fa \
    -I data/hcc1143_T_slice.bam \
    -V reference_files/af-only-gnomad-common-biallelic.grch38.main.vcf.gz \
    -L reference_files/gdc_wgs_chromosomal_intervals.bed \
    -O data/tumor_pileups.table
```

> [!TIP]
> This contamination step is built on **common germline SNPs**, not somatic variants. That is intentional: contamination is measured by comparing expected allele behavior at known population polymorphisms.

---

## 2. Calculate Contamination

Once we have the pileup summaries for both samples, we pass them into CalculateContamination. This tool compares the allele frequencies at those common sites between the matched normal and the tumor to estimate how much cross-sample mixing occurred.

```bash
gatk CalculateContamination \
    -I data/tumor_pileups.table \
    -matched data/normal_pileups.table \
    -O data/contamination.table \
    --tumor-segmentation data/tumor_segments.table
```

### Outputs Generated

1. `data/contamination.table`
2. `data/tumor_segments.table`

3. **`contamination.table`**: Contains the estimated contamination fraction. This is the critical file passed to Mutect2's filtering step.
4. **`tumor_segments.table`**: Contains estimates of minor allele fractions across genome segments, which is useful if you are running multi-sample filtering or related copy-number workflows.

### Verification

You can inspect the contamination fraction by running:

```bash
cat data/contamination.table
```

If your samples are clean, the `contamination` column will be `0.0` or extremely close to it.

```text
sample          contamination          error
HCC1143_tumor   0.001646597388825861   0.0033195105917013723
```

### Deconstructing the Output

1. **`sample` (`HCC1143_tumor`)**:  
   This is just the sample label inherited from the tumor BAM header.

2. **`contamination` (`0.00164...`)**:  
   A value of `0.0016` means that approximately **0.16%** of the reads in the tumor BAM appear to be from cross-sample contamination.

3. **`error` (`0.00331...`)**:  
   The margin of error (standard error) for the contamination estimate.

When we run **Mutect2** and its subsequent **FilterMutectCalls** tool, we will pass this exact table in as an argument. If Mutect2 finds a "mutation" in the tumor that only has a 0.16% allele frequency, the filter will look at this table and say: *"Ah, that's exactly our contamination rate. That's probably just a germline variant from the contaminating DNA, not a real somatic tumor mutation!"* and it will filter it out.

### What about `tumor_segments.table`?

While `contamination.table` gives us a single global number for the whole sample, the segmentation table breaks the genome down into chunks (segments) based on their **Minor Allele Fraction (MAF)**.

This matters because tumors often have copy-number changes. A region with allelic imbalance does not behave the same way as a clean diploid region, so `CalculateContamination` records those shifts in `tumor_segments.table`.

Like the contamination table, this file is also passed directly into `FilterMutectCalls`. The filter uses these segmental MAF shifts to further refine its math when deciding if a variant's observed allele frequency makes sense for the local copy number state of that specific genomic region.
