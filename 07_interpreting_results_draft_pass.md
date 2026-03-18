# Step 7: Interpreting Your Results

Now that we have a clean, high-confidence somatic VCF (`mutect2_final_filtered.vcf.gz`), the pipeline is technically complete. But a VCF file sitting on disk doesn't cure cancer — you need to **interpret** the mutations you found.

This capstone step covers three essential post-pipeline tasks:

1. **Extracting and summarizing** the final somatic calls.
2. **Annotating** the variants with gene names and functional impact using the **OpenCRAVAT Web Portal** (a stable graphical interface built for cancer pipelines).
3. **Classifying** the clinical significance of these variants using the **AMP/ASCO/CAP Framework**.
4. **Visualizing** the mutations in their genomic context using IGV (Integrative Genomics Viewer).

> [!NOTE]
> Ensure your Conda environment containing `gatk4` is active (`conda activate mutect2_env`) before running.

---

## 1. Extracting the Final Somatic Calls

First, let's see exactly what survived our entire filtering gauntlet. We extract only the `PASS` variants from the final VCF:

```bash
# Count the total number of PASS variants
zgrep -v '^#' data/mutect2_final_filtered.vcf.gz | cut -f7 | grep -c '^PASS$'
```

In our tutorial dataset (chr1:1-10000000 of HCC1143), we have **5 high-confidence somatic mutations**.

To get a human-readable summary of these variants, you can use either a quick `bcftools` command or export a reusable table with GATK.

```bash
# Option A: quick terminal summary
bcftools query -s HCC1143_tumor \
  -f '%CHROM:%POS\t%REF>%ALT\tTumor_AF=[%AF]\n' \
  data/mutect2_final_filtered.vcf.gz
```

This produces a clean summary:

```text
chr1:3022845    G>T     Tumor_AF=0.054
chr1:6451988    C>T     Tumor_AF=0.619
chr1:6464461    C>A     Tumor_AF=0.500
chr1:6464645    C>A     Tumor_AF=0.431
chr1:9573394    G>A     Tumor_AF=0.394
```

If you want a reusable TSV file instead of a terminal summary, you can also run:

```bash
# Option B: export a table file
gatk VariantsToTable \
  -V data/mutect2_final_filtered.vcf.gz \
  -F CHROM \
  -F POS \
  -F REF \
  -F ALT \
  -GF AF \
  -O data/final_variants_table.tsv
```

This creates a table with the variant coordinates plus genotype-level allele-frequency columns for the samples in the VCF, including `HCC1143_normal.AF` and `HCC1143_tumor.AF`.

### Understanding the Allele Fractions

The **Tumor Allele Fraction (AF)** tells you what proportion of sequencing reads at that position carried the mutant allele:

- **`chr1:3022845 G>T` (AF=0.054):** Only 5.4% of reads carry this mutation. This is a **sub-clonal** variant — it exists in a small minority of tumor cells. It could represent a late-arising mutation in a minor sub-population, or it could be at the edge of our detection threshold.
- **`chr1:6451988 C>T` (AF=0.619):** A whopping 61.9% of reads carry this mutation. This is a **clonal** variant — it is present in the majority of tumor cells. This is likely an early "driver" or "trunk" mutation that occurred before the tumor diversified.
- **`chr1:6464461` and `chr1:6464645`:** These two mutations are only ~200bp apart on chromosome 1, both with AFs around 0.43–0.50. Their proximity and similar allele fractions suggest they may be **linked mutations** — possibly on the same haplotype or in the same gene.

> [!TIP]
> **Clinical Relevance:** In clinical oncology, clonal mutations (high AF) are generally prioritized for targeted therapy because they are present in most tumor cells. Sub-clonal mutations (low AF) may drive resistance to treatment later.

---

## 2. Annotating Variants: Web Portals vs. Local Tools

Raw genomic coordinates like `chr1:6451988 C>T` are not clinically useful on their own. We need to know: *What gene is this in? Does it change the protein? Is it known in cancer databases?*

To answer this, clinical bioinformaticians generally use one of two methods: a visual web portal (for manual review) or a local command-line tool (for automated pipelines).

### Option A: The Web Portal (OpenCRAVAT)

Instead of fighting with complex local databases, many analysts rely on **OpenCRAVAT** ([run.opencravat.org](https://run.opencravat.org/)), a highly robust, NCI-funded web portal specifically designed for interpreting cancer variants. Because OpenCRAVAT natively understands VCF files, there is **zero formatting required**:

1. Open your web browser and go to [https://run.opencravat.org/](https://run.opencravat.org/)
2. Drag and drop your **`data/mutect2_final_filtered.vcf.gz`** file directly into the upload box.
3. On the right side under "Annotators", ensure basics like **ClinVar**, **COSMIC**, and **gnomAD** are selected.
4. Click **Annotate** and view your results in a highly interactive graphical spreadsheet.

### Option B: The Local Pipeline (SnpEff)

For high-throughput pipelines, or isolated hardware environments where patient genomic data cannot legally leave the local server, you must use a local command-line tool like **SnpEff**.

Because SnpEff runs completely offline, you must first download its massive database:

```bash
# 1. Download the Human Genome annotation database (Can take >1 hour depending on network)
snpEff download -v GRCh38.p14

# 2. Run SnpEff locally!
# We increase java memory (-Xmx8g) because the database is extremely large
snpEff -Xmx8g ann GRCh38.p14 data/mutect2_final_filtered.vcf.gz > data/annotated.vcf
```

When this command finishes, open `data/annotated.vcf`. You will see that SnpEff natively baked a massive new `ANN=` field into the `INFO` column of your VCF, allowing any downstream pipeline script to automatically read the exact protein changes (`p.Glu124Ter`, etc) without ever opening a web browser!

If you want a more human-readable summary table from that annotated VCF, you can use **SnpSift** to extract the most useful fields:

```bash
SnpSift extractFields data/annotated.vcf \
  CHROM POS REF ALT \
  "ANN[0].IMPACT" \
  "ANN[0].GENE" \
  "ANN[0].EFFECT" \
  "ANN[0].HGVS_C" \
  "ANN[0].HGVS_P" \
  > data/annotated_readable.tsv
```

This creates a simplified TSV such as:

```text
CHROM  POS      REF ALT IMPACT   GENE      EFFECT                               HGVS_C      HGVS_P
chr1   3022845  G   T   MODIFIER ACTRT2    3_prime_UTR_variant                  c.*25G>T
chr1   6451988  C   T   LOW      ESPN      synonymous_variant                   c.2154C>T   p.Leu718Leu
chr1   6464461  C   A   LOW      TNFRSF25  splice_region_variant&intron_variant c.464-8G>T
chr1   6464645  C   A   HIGH     TNFRSF25  stop_gained                          c.370G>T    p.Glu124*
chr1   9573394  G   A   MODERATE SLC25A33  missense_variant                     c.464G>A    p.Arg155Gln
```

### Option C: Convert the Final VCF to MAF for `maftools` (`vcf2maf`)

If your downstream goal is to use tools such as **`maftools`**, the standard workflow is to convert the final filtered Mutect VCF into **MAF** format using **`vcf2maf`** from MSKCC:

🔗 **[https://github.com/mskcc/vcf2maf](https://github.com/mskcc/vcf2maf)**

In this workflow, you start from the final filtered VCF, not from `annotated.vcf`, because `vcf2maf` runs **VEP** internally to generate the MAF annotations it needs.

```bash
perl vcf2maf.pl \
  --input-vcf data/mutect2_final_filtered.vcf \
  --output-maf data/mutect2_final_filtered.maf \
  --tumor-id HCC1143_tumor \
  --normal-id HCC1143_normal \
  --ncbi-build GRCh38 \
  --ref-fasta reference_files/GRCh38.d1.vd1.fa \
  --vep-path /opt/anaconda3/envs/mutect2_env/bin
```

If VEP is not in a standard location, you can also provide:

```bash
  --vep-path /path/to/vep \
  --vep-data /path/to/vep_cache
```

So the practical split is:

- `annotated.vcf`: useful for reading the existing SnpEff-based annotations already generated in this tutorial
- `vcf2maf`: useful when you want a standard MAF file for downstream tools such as `maftools`

---

### Interpreting the Annotations

The interpretation below is based on the richer transcript-level annotations stored in `data/annotated.vcf`.

> [!NOTE]
> The file `data/variant_annotations.tsv` is a simplified export. It is useful for quick summaries, but it may not preserve the most informative transcript-specific annotation for every variant. When the TSV and annotated VCF disagree, prefer `data/annotated.vcf`.

Once finished, OpenCRAVAT provides a highly interactive graphical spreadsheet of your variants.

![OpenCRAVAT Results Table](images/screenshots/opencravat_results.png)

Using the specific data generated from our Mutect2 pipeline, we can see exactly how the 5 somatic variants impact the genome:

1. **`chr1:3022845 G>T` (ACTRT2)**
   - **Sequence Ontology:** `3_prime_UTR_variant`
   - *Interpretation:* This mutation occurs in the untranslated region after the gene. It doesn't change the protein sequence directly, but UTR mutations can sometimes affect how much protein is produced.

2. **`chr1:6451988 C>T` (ESPN)**
   - **Sequence Ontology:** `synonymous_variant`
   - **Protein Change:** `p.Leu739=`
   - *Interpretation:* The DNA changed, but the resulting amino acid (Leucine) remained exactly the same (`=`). This is a "silent" mutation.

3. **`chr1:6464461 C>A` (TNFRSF25)**
   - **Sequence Ontology:** `splice_region_variant` + `intron_variant`
   - *Interpretation:* This mutation lands in the intronic region of the Death Receptor 3 gene (`TNFRSF25`), but it is close enough to exon boundaries to be flagged as a splice-region variant. That makes it more interesting than a deep intronic change, although it is still less immediately compelling than the nearby stop-gain.

4. **`chr1:6464645 C>A` (TNFRSF25)**
   - **Sequence Ontology:** `stop_gained`
   - **Protein Change:** `p.Glu124Ter`
   - *Interpretation:* **High Impact!** The normal Glutamic Acid (`Glu`) at position 124 has been forcefully mutated into a termination/stop codon (`Ter`). This truncates the `TNFRSF25` protein early, likely destroying its function. This is a classic "loss-of-function" tumor suppressor mutation!

5. **`chr1:9573394 G>A` (SLC25A33)**
   - **Sequence Ontology:** `missense_variant`
   - **Protein Change:** `p.Arg155Gln`
   - *Interpretation:* **Moderate Impact.** An Arginine (`Arg`) has been swapped for a Glutamine (`Gln`). This changes the physical structure of the protein. We would check ClinVar to see if this specific swap is known to drive cancer.

### Evaluating Somatic Confidence (Depth & Allele Frequency)

![OpenCRAVAT Statistics Results](images/screenshots/opencravat_results2.png)

If you scroll to the right side of the OpenCRAVAT report, you will notice something incredibly powerful: OpenCRAVAT parsed the **custom Mutect2 FORMAT fields** straight out of our VCF!

Alongside the `Gene` and `Protein_Change`, we can also see our exact sequencing statistics for each variant:

- **`DP` (Depth of Coverage):** For example, our `TNFRSF25` stop-gain mutation has a DP of **41x**. This means 41 distinct sequencing reads covered this exact position, giving us extremely high confidence that this is a real mutation and not a low-coverage machine error.
- **`AF` (Allele Frequency):** This column shows what percentage of the tumor cells carry the mutation (e.g., 0.12 or 12%). This helps oncologists understand if the mutation is "clonal" (driving the whole tumor) or "subclonal" (only present in a small offshoot population).
- **`CONTQ` & `F1R2`:** The table even carries over our sophisticated Contamination and Read Orientation stats from Steps 3 and 5!

Because these technical metrics are displayed side-by-side with the clinical impact, clinical bioinformaticians can instantly distinguish between a *high-impact but low-quality artifact* versus a *true actionable somatic driver* without ever opening the raw VCF again.

You can download this fully annotated table as an Excel or TSV file to share with oncologists or add to the patient record.

---

## 3. Classifying Variants (AMP/ASCO/CAP Framework)

Now that you know the *functional impact* (e.g., a stop-gained or missense mutation in one of the genes above), you need to determine its **clinical actionability**.

The standard framework for classifying **somatic (tumor-acquired) mutations** is the **AMP/ASCO/CAP Framework**:

| Tier | Level | Classification | What it means |
|------|-------|---------------|---------------|
| **I** | A | **Strong clinical significance** | FDA-approved therapy exists for this mutation in this tumor type (e.g., *BRAF V600E* in melanoma → vemurafenib) |
| **I** | B | **Strong clinical significance** | Well-powered studies show response, but in a different tumor type or an expert guideline |
| **II** | C | **Potential clinical significance** | FDA-approved therapy for a different tumor type, or investigational therapy with clinical evidence |
| **II** | D | **Potential clinical significance** | Preclinical evidence or limited clinical data supports actionability |
| **III** | — | **Unknown significance** | Not enough evidence to determine clinical relevance |
| **IV** | — | **Benign/Likely Benign** | Common polymorphism, no known oncogenic role |

### How to Apply This to Our 5 Variants — Practical Workflow

Here is the step-by-step process a clinical bioinformatician follows:

**Step 1: Check the Functional Impact**
You just completed this step using OpenCRAVAT. We saw that our **`chr1:6464645 C>A`** variant causes a `stop_gained` (truncation) in the **`TNFRSF25`** gene. Since `TNFRSF25` acts in cell death signaling (apoptosis), destroying it could realistically help a cancer cell survive.

**Step 2: Query Knowledge Databases**
Next, a bioinformatician cross-references that specific mutation against community databases to see if it's a known driver:

| Database | URL | What it tells you |
|----------|-----|-------------------|
| **ClinVar** | [ncbi.nlm.nih.gov/clinvar](https://www.ncbi.nlm.nih.gov/clinvar/) | Known pathogenic/benign classifications |
| **COSMIC** | [cancer.sanger.ac.uk/cosmic](https://cancer.sanger.ac.uk/cosmic) | Somatic mutation frequency across cancer types |
| **OncoKB / CIViC** | [oncokb.org](https://www.oncokb.org/) / [civicdb.org](https://civicdb.org/) | Clinical evidence for targeted therapies (e.g., is there an FDA-approved drug for this?) |
| **gnomAD** | [gnomad.broadinstitute.org](https://gnomad.broadinstitute.org/) | Population frequency (if it's common in healthy people, it's not driving cancer) |

**Step 3: Assign the Tier**
Let's apply the framework to our `TNFRSF25` variant:

1. **Check gnomAD:** Is this `stop_gained` variant common in healthy populations? *No, it is extremely rare.* (Leaves Tier IV out)
2. **Check COSMIC:** Has this specific mutation been seen in other cancers? *Yes, truncating mutations in TNFRSF-family genes are documented.*
3. **Check OncoKB / CIViC:** Is there an FDA-approved drug that specifically targets `TNFRSF25` loss-of-function in breast cancer? *Currently, no direct targeted therapy exists.*

**Conclusion:** Because there is strong evidence that this mutation breaks the protein, but no direct FDA-approved drug to target it yet, we would classify this *TNFRSF25* mutation as **Tier II (Potential Clinical Significance) or Tier III (Unknown Significance)** depending on the most recent emerging clinical trials.

By following this workflow, your raw VCF list turns into an actionable, priority-ranked clinical report used by oncologists for precision medicine.

---

## 4. Visualizing Mutations in IGV

The **Integrative Genomics Viewer (IGV)** allows you to visually inspect each somatic mutation in the context of its surrounding reads. This is an essential quality-control step — you can see for yourself whether the variant has genuine read support or looks suspicious.

### Installing IGV

Download IGV from the Broad Institute:

📥 **[https://igv.org/doc/desktop/#DownloadPage/](https://igv.org/doc/desktop/#DownloadPage/)**

### Loading Your Data

1. **Set the Reference Genome**: In IGV, go to `Genomes` → `Load Genome from Server` → select **Human (GRCh38/hg38)**.
2. **Load the Tumor BAM**: Go to `File` → `Load from File` → select `data/hcc1143_T_slice.bam`.
3. **Load the Normal BAM**: Repeat for `data/hcc1143_N_slice.bam`.
4. **Load the VCF**: Go to `File` → `Load from File` → select `data/mutect2_final_filtered.vcf.gz`.

### Navigating to a Variant

In the IGV search bar at the top, type a genomic coordinate from our summary, for example:

```

chr1:6451988

```

Press Enter. IGV will zoom into that exact position.

### What to Look For

When inspecting a somatic variant in IGV, check the following:

- **Variant reads in the Tumor track**: You should see a clear cluster of colored bases (mismatches) at the variant position. For `chr1:6451988 C>T` (AF=0.619), you should see the majority of reads showing a `T` (colored differently from the reference `C`).
- **No variant reads in the Normal track**: The matched normal BAM at the same position should show almost entirely reference bases. If you see the variant in both tumor and normal at similar frequencies, it may be a germline variant that escaped filtering.
- **Read quality**: Check that the variant is supported by reads from both strands (forward and reverse), has proper mate pairs, and doesn't cluster suspiciously at read ends.
- **Surrounding context**: Look for things like repetitive sequences, homopolymer runs, or mapping quality issues (gray-colored reads indicate low MAPQ).

> [!TIP]
> **Pro tip:** Right-click the BAM track in IGV and select `Color alignments by` → `Read strand` to quickly check for strand bias. If all variant-supporting reads come from only one strand, it might be an artifact that our orientation bias model missed.

---

## Summary: The Full Pipeline at a Glance

You have now completed the entire GDC Somatic Variant Calling pipeline, from raw BAM files to annotated, clinically interpretable somatic mutations:

| Step | Tool | Input | Output |
|------|------|-------|--------|
| 1 | `samtools` | Source BAMs | Sliced BAMs + Reference Files |
| 2 | `gatk Mutect2` (tumor-only) | Normal BAMs | Panel of Normals (PoN) |
| 3 | `gatk GetPileupSummaries` + `CalculateContamination` | Tumor + Normal BAMs | Contamination Table + Tumor Segments |
| 4 | `gatk Mutect2` (tumor-normal) | Tumor BAM, Normal BAM, PoN, gnomAD | Unfiltered VCF + f1r2 stats + Reassembly BAM |
| 5 | `gatk LearnReadOrientationModel` + `FilterMutectCalls` | Unfiltered VCF + Models | Filtered VCF + `filtering.stats` |
| 6 | `gatk FilterAlignmentArtifacts` | Filtered VCF + Reassembly BAM + BWA Index | Final Filtered VCF |
| **7** | **OpenCRAVAT** + **Knowledge Bases** + **IGV** | **Final Filtered VCF** | **Annotated/Classified Table** + **Visual Validation** |

---

🎉 **Congratulations!** You have successfully taken raw sequencing data through the entire somatic variant calling pipeline and produced annotated, clinically interpretable somatic mutations. These results are now ready for downstream analysis such as mutational signature profiling, pathway enrichment analysis, or clinical reporting.
