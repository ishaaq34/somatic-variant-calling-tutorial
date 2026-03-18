# Step 4: Mutect2 Somatic Variant Calling

This is the core of the GATK Somatic workflow. Mutect2 evaluates pileups of reads across the tumor and normal samples simultaneously to identify true somatic mutations (variants that exist in the tumor but not the normal genome).

To do this accurately, Mutect2 incorporates all the reference files and preparatory data we've gathered so far.

> [!NOTE]
> Ensure your Conda environment containing `gatk4` is active (`conda activate mutect2_env`) before running.

---

## 1. The Mutect2 Command

To understand how Mutect2 integrates the various reference files and inputs, you can view the flow diagram below. Open the `mutect2_workflow.drawio` file using Draw.io to see the input-output relationships for this step:

![Mutect2 Workflow](images/workflows/mutect2_workflow.drawio.svg)

We run Mutect2 in **somatic mode** by providing both the tumor (`-I tumor.bam`) and the matched normal (`-I normal.bam`) inputs.

```bash
gatk Mutect2 \
    -R reference_files/GRCh38.d1.vd1.fa \
    -I data/hcc1143_T_slice.bam \
    -I data/hcc1143_N_slice.bam \
    -normal-sample hcc1143_N \
    -pon data/custom_tutorial_pon.vcf.gz \
    --germline-resource reference_files/af-only-gnomad.hg38.vcf.gz \
    -L chr1:1-10000000 \
    -O data/mutect2_unfiltered.vcf.gz \
    --bam-output data/mutect2_reassembly.bam \
    --f1r2-tar-gz data/f1r2.tar.gz
```

### Deconstructing the Flags

- **`-I` (Inputs):** You pass both BAM files here. Mutect2 can handle any number of inputs.
- **`-normal-sample`:** Because Mutect2 receives two BAMs, it needs to know which one is the Normal to use it as the baseline. This name must exactly match the Sample Name (`SM` tag) in the BAM header's `@RG` line.
- **`-pon` (Panel of Normals):** The `custom_tutorial_pon.vcf.gz` we built earlier. Mutect2 checks this to ignore common sequencing artifacts and mapping errors.
- **`--germline-resource`:** The population allele frequencies from `af-only-gnomad`. This helps Mutect2 decide if a variant seen in the tumor is likely just a common inherited germline trait that slipped through the normal sample's coverage.
- **`-L` (Intervals):** Restricts the analysis to our specific 10MB tutorial slice to save time.
- **`-O` (Output):** The generated VCF file. Note that this is the **unfiltered** raw variant output; Mutect2 calls everything it sees aggressively. True filtering happens in the next step.
- **`--bam-output`:** A reassembly BAM containing the local realignments Mutect2 performs internally around variant sites. **This file is required by the final `FilterAlignmentArtifacts` tool** to rigorously check those mappings for edge-case errors.
- **`--f1r2-tar-gz`:** Mutect2 tracks read orientations (F1R2 vs F2R1) during calling and saves the statistics here. This file is required downstream by `LearnReadOrientationModel` to filter out strand-bias sequencing artifacts (like oxidative damage during library prep).

---

## 2. Inspecting the Outputs

Once complete, Mutect2 generates three important files. You can inspect each of them briefly to verify their contents:

### 1. `mutect2_unfiltered.vcf.gz` (The Raw Calls)

If you view the contents, you will notice that almost every variant in the VCF has its `FILTER` column set to `.`, meaning it has not yet been passed through the machine learning filter (`FilterMutectCalls`).

```bash
gzcat data/mutect2_unfiltered.vcf.gz | grep -v "^#" | head -n 5
```

### 2. `mutect2_reassembly.bam` (The Realigned Reads)

Mutect2 performs "local reassembly" around candidate mutations to fix bad mappings from the original aligner. This BAM file is essentially a subset of reads that Mutect2 physically reconstructed into distinct mutant and reference haplotypes.

**Utility:** The primary utility of this file is for the downstream `FilterAlignmentArtifacts` tool. Mutect2 is highly sensitive but can be fooled by mapping errors (e.g. homologous regions). By saving its internally assembled haplotypes into this BAM, we can later map these specific *contigs* back against a BWA-MEM index to verify if the mutation is real, or just an artifact of the sequencer getting confused by repetitive sequences.

You can peek into the BAM just like any other using `samtools`:

```bash
samtools view data/mutect2_reassembly.bam | head -n 5
```

### 3. `f1r2.tar.gz` (Read Orientation Data)

During calling, Mutect2 tracked the physical orientation of the reads (F1R2 vs F2R1) that supported the mutations. This tarball contains counts of these orientations, which are critical for filtering out sequencing artifacts (like 8-oxoguanine damage) in the next step.

You can verify the contents of the tarball without extracting it:

```bash
tar -tf data/f1r2.tar.gz
```

These three files are now ready to be passed into the filtering stages!

---

## 3. Deconstructing the Unfiltered VCF (Deep Dive)

A Mutect2 VCF is notoriously complex. Let's break down exactly what the caller has recorded using two key screenshots of a variant call.

### Understanding the INFO Column

The `INFO` column contains site-level metadata and the statistical evidence Mutect2 used to make the call.

![INFO Column Detail](images/screenshots/info.png)

Key parameters to look for in an unfiltered Mutect2 VCF `INFO` column include:

- **`DP` (Depth):** The total filtered depth of reads at this position across all samples. In the screenshot, `DP=59`.
- **`TLOD` (Tumor LOD):** The Log Odds ratio that the variant exists in the tumor versus being a sequencing error. Higher is better. Mutect2 aggressively calls anything with a TLOD > 5.3 (or 3.0 for active regions) before filtering. Here, the evidence is extremely strong (`TLOD=21.27`).
- **`NLOD` (Normal LOD):** The Log Odds ratio that the variant is *not* present in the normal sample (i.e. we are confident it is not germline). The screenshot shows `NLOD=3.56`.
- **`POPAF` (Population Allele Frequency):** The highest population frequency of this allele found in the `--germline-resource` (gnomAD). If this is high, the variant is almost certainly an inherited germline trait, not a somatic cancer mutation. Here, `POPAF=0.599`, meaning ~60% of the population has this variant, heavily implying it is germline rather than somatic.
- **`MBQ` (Median Base Quality):** The median quality score of the bases supporting the reference vs variant. If the variant `MBQ` is very low compared to the reference, it's likely a sequencing artifact. In the screenshot, `MBQ=31,30`, meaning the base qualities for both the reference and variant alleles are excellent (scores of 31 and 30).

### Understanding the FORMAT and SAMPLE Columns

The `FORMAT` column defines the metric keys, and the subsequent **Sample columns** provide the actual data for those metrics, sample-by-sample (Tumor vs Normal).

![FORMAT and SAMPLE Columns Detail](images/screenshots/format_sample.png)

Most VCFs have `GT` (Genotype) and `AD` (Allele Depth). Mutect2 tracks significantly more to enable downstream machine-learning filtering:

- **`GT` (Genotype):** Usually `0/0` for Normal (reference) and `0/1` for Tumor (heterozygous mutation). Here, we clearly see `0/0` for the first sample (Normal) and `0/1` for the second (Tumor).
- **`AD` (Allele Depth):** Formatted as `REF,ALT`. For the Tumor sample in the screenshot, it is `12,10`, meaning 12 reads support the reference allele and 10 support the mutant allele.
- **`AF` (Allele Fraction):** The proportion of variant reads (Tumor burden/Variant Allele Frequency). For the Tumor, `AF` is `0.478`, meaning ~48% of the reads show the mutation.
- **`F1R2` & `F2R1`**: The count of reads supporting the variant on the forward vs. reverse strands. Used heavily by `LearnReadOrientationModel` to eliminate sequencing artifacts. In the Tumor sample, `F1R2` is `9,6` and `F2R1` is `2,4` (reference vs. variant counts per strand).
