# Step 5: Filter Mutect2 Calls

Mutect2 is designed to be highly sensitive. In the previous step, it called almost any alternate allele it could find. It is the job of `FilterMutectCalls` to take those raw calls and sort the true somatic mutations from the sequencing artifacts and germline variants.

This step utilizes two crucial pieces of external information we generated previously:

1. The cross-sample **contamination** estimate (`contamination.table`) and regional **copy-number** state (`tumor_segments.table`).
2. The read **orientation bias** model to filter out library preparation artifacts like oxidative damage (8-oxoguanine).

> [!NOTE]
> Ensure your Conda environment containing `gatk4` is active (`conda activate mutect2_env`) before running.

---

## Workflow Overview

To understand how the machine learning filters integrate the metadata from our previous steps, you can view the flow diagram below. Open the `filter_mutect2_workflow.drawio` file using Draw.io to see the inputs and dependencies:

![Filtering Workflow](images/workflows/filter_mutect2_workflow.drawio.svg)

📄 **[View Filtering Workflow Diagram](diagrams/filter_mutect2_workflow.drawio)**

---

## 1. Learn Read Orientation Model

During the Mutect2 step, we used the `--f1r2-tar-gz` flag to instruct the engine to track whether the reads supporting an alternate allele were predominantly sequenced on the Forward-Reverse (F1R2) strand or the Reverse-Forward (F2R1) strand.

If a mutation only exists on one DNA strand, it is almost certainly a chemical artifact introduced during library preparation, not a true biological mutation. We build a model of these biases using the `LearnReadOrientationModel` tool.

```bash
gatk LearnReadOrientationModel \
    -I data/f1r2.tar.gz \
    -O data/read-orientation-model.tar.gz
```

This generates `read-orientation-model.tar.gz` which we pass into the filter below.

---

## 2. Filter Mutect Calls

Now we run the main sophisticated filter. This tool uses machine learning (a random forest model) to evaluate the probability that each variant in the VCF is a true somatic mutation. It incorporates all our prior models.

```bash
gatk FilterMutectCalls \
    -R reference_files/GRCh38.d1.vd1.fa \
    -V data/mutect2_unfiltered.vcf.gz \
    --contamination-table data/contamination.table \
    --tumor-segmentation data/tumor_segments.table \
    --ob-priors data/read-orientation-model.tar.gz \
    -O data/mutect2_filtered.vcf.gz \
    --filtering-stats data/filtering.stats
```

### Deconstructing the Flags

- **`-V`**: The raw, unfiltered VCF generated in Step 4.
- **`-R`**: The reference genome.
- **`--contamination-table`**: Prevents the tool from calling the low-level 0.16% cross-sample contamination as somatic mutations.
- **`--tumor-segmentation`**: Helps the tool adjust its expected allele fraction based on regional copy number amplifications/deletions.
- **`--ob-priors`**: Prevents the tool from calling strand-bias sequencing artifacts.
- **`-O`**: The final filtered VCF.
- **`--filtering-stats`**: A text file summarizing exactly how many variants passed the filter, and how many were caught by each specific artifact model.

## Inspecting the Output

Once complete, `FilterMutectCalls` will populate the `FILTER` column in the VCF.

- True somatic mutations will have the value `PASS`.
- Artifacts will have values indicating why they failed, such as `orientation`, `contamination`, `germline`, `weak_evidence`, `panel_of_normals`, etc.

You can rapidly count how many variants passed the filter using:

```bash
gzcat data/mutect2_filtered.vcf.gz | grep -c "PASS"
```

---

### Deconstructing the Outputs

The filtering steps generate three important files:

#### 1. `read-orientation-model.tar.gz`

This is a binary archive containing mathematical models (specifically, maximum likelihood parameters) describing the strand bias landscape of your sequencing run. While it's not meant to be read directly by humans, it tells the downstream filter exactly what fraction of mutations (e.g., C>A transversions) are suspiciously occurring on only one strand (like the F1R2 strand).

#### 2. `filtering.stats`

This is a readable text file that summarizes exactly how the models performed. It provides a summary of the machine-learning model's internal parameters and its predicted performance limits, essentially telling you the "cost" of applying each filter.

##### 1. Metadata and Prior Probabilities

The top portion of the file (lines starting with `#<METADATA>`) contains the initial assumptions and parameters the model learned from the data:

- **Log Priors (`Ln prior...`)**: These are mathematically expressed (natural log) baseline expectations of how frequently different types of mutations should naturally occur. For instance, single nucleotide variants (SNVs) have a higher prior (`-11.43`) compared to insertions or deletions (`-20.72`), meaning the model naturally expects to see more SNVs than indels.
- **Beta-Binomial Clusters**: The model identifies two groups of mutations based on allele fractions: a `Background` cluster (often representing low-level noise or minor sub-clones) and a `High-AF` cluster (true, high allele-fraction clonal mutations).
- **Overall Performance**:
  - `threshold=0.319`: The mathematical cutoff the model used to decide if a variant passes or fails.
  - `fdr=0.0`: The model predicts its False Discovery Rate is 0%, meaning it is highly confident that variants marked as `PASS` are true.
  - `sensitivity=0.827`: The model estimates an 82.7% sensitivity, meaning it expects to successfully catch about 82.7% of the real somatic mutations present in the sample while filtering out the rest to maintain that 0% FDR.

##### 2. The Filter Statistics Table

The bottom table estimates how many *true somatic variants* you are accidentally throwing away because of the strictness of each individual filter.

```text
filter FP FDR FN FNR
weak_evidence 0.0 0.0 0.12 0.02
strand_bias 0.0 0.0 0.0 0.0
contamination 0.0 0.0 0.05 0.01
normal_artifact 0.0 0.0 0.02 0.0
orientation 0.0 0.0 0.04 0.01
slippage 0.0 0.0 0.0 0.0
germline 0.0 0.0 0.0 0.0
```

**Columns Explained:**

- **FP / FDR** *(False Positives / False Discovery Rate)*: Predicted number/rate of artifacts that accidentally slipped past this filter. Here, these are all `0.0`, indicating the filters successfully blocked their respective artifact types.
- **FN** *(False Negative)*: The estimated absolute number of true biological mutations that were accidentally failed by this rule.
- **FNR** *(False Negative Rate)*: The percentage of true mutations accidentally failed by this rule.

**Understanding Your Filters:**

- `weak_evidence`: Evaluates whether there is enough read depth and quality to confidently call the variant. It is the strictest filter in our run, responsible for a 2% False Negative Rate (`FNR=0.02`). It accidentally threw out an estimated `0.12` true variants because their read support was too weak.
- `contamination`: Uses the cross-sample contamination table. It accidentally caught an estimated `0.05` true variants (`1%` FNR), mistaking them for contamination.
- `orientation`: Uses the F1R2 strand bias orientation model. It had a `1%` FNR, meaning very few true variants were accidentally discarded for looking like library preparation artifacts.
- `strand_bias`, `slippage`, `germline`: These filters performed optimally, predicting 0 False Negatives and 0 False Positives.

#### 3. `mutect2_filtered.vcf.gz`

This is your actual data. Once `FilterMutectCalls` completes, it evaluates every variant and writes its decision into the `FILTER` column.

![VCF FILTER Column Detail](images/screenshots/3.filter.png)

In the screenshot above, you can see the results of the filtering model active in the 7th column (`FILTER`):

- **A Failed Variant:** The second variant did not pass. The model evaluated the parameters and flagged it with `contamination;germline;weak_evidence`. This means the model realized the allele fraction matched the 0.16% cross-contamination rate in our `contamination.table`, that it is a known germline variant from the population dataset, and that the read support overall was too weak to be confident.
- **A Passed Variant:** The third variant successfully passed all filters! It has `PASS` in the `FILTER` column. This means it has sufficient read depth, high quality mapping, is not an orientation artifact, does not match our Panel of Normals, and is highly likely to be a true somatic mutation unique to this tumor.

### Reviewing the Filtered INFO Column

If you look further to the right in the VCF (the 8th column, `INFO`), you will see new metadata fields appended by the filtering tool that were not present in the raw Mutect2 output. This is the exact statistical evidence the model used to make its PASS/FAIL decision.

![Filtered VCF INFO Column](images/screenshots/4.info-afterfilter.png)

Key new parameters appended to the `INFO` string include:

- **`AS_FilterStatus`:** A comma-separated list of the filtering statuses for each alternate allele at this site. In the screenshot, this is `AS_FilterStatus=weak_evidence`, matching the main `FILTER` column.
- **`AS_SB_TABLE`:** Allele-specific strand bias read counts (Forward REF, Reverse REF, Forward ALT, Reverse ALT). This is the hard data evaluated by the orientation bias machine learning model (`ob-priors`).
- **`CONTQ`:** The Phred-scaled quality score that the allele is **not** due to cross-sample contamination. Higher is better. Here `CONTQ=93`, indicating very strong confidence that the variant is endogenous, despite failing other filters.
- **`DP` (Depth):** The total read depth at this position. The screenshot shows `DP=27`.
- **`ECNT`:** Number of events (mutations) in this active region.
- **`MBQ` (Median Base Quality):** The median quality score of the reads supporting the reference vs variant. `MBQ=35,35`, so the sequencing quality itself was perfect.
- **`MFRL` (Median Fragment Length):** The median length of the DNA fragments supporting the alleles.
- **`MMQ` (Median Mapping Quality):** How confidently the aligner placed these reads. `MMQ=60,60` is the maximum possible score using BWA.
- **`MPOS`:** Median distance from the end of the read.
- **`POPAF`:** The population allele frequency in gnomAD. Here it is `POPAF=1.58`, which strongly implies a germline trait.
- **`TLOD`:** The Tumor log odds ratio. Here it is down to `TLOD=3.46`, which combined with the `POPAF` score caused the `weak_evidence` failure flag.
