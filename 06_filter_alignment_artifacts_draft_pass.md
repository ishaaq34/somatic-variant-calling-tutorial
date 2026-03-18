# Step 6: Filter Alignment Artifacts

The final step in our Somatic Variant Calling pipeline is `FilterAlignmentArtifacts`.

Its job is exactly what it sounds like: it searches the `mutect2_filtered.vcf.gz` for variants that look mathematically solid but are actually caused by mapping artifacts. A common example is a read that actually belongs to a completely different gene or homologous region of the genome but mapped poorly and got "stuck" over our tumor's locus.

To do this, the tool requires the `-bam-output` (reassembly BAM) we generated during our Mutect2 run, and it uses BWA-MEM internally to re-assess the validity of those alignments.

> [!NOTE]
> Ensure your Conda environment containing `gatk4` is active (`conda activate mutect2_env`) before running.

---

## 1. Filter Alignment Artifacts

We pass the VCF, the reference genome, the recently created reassembly BAM, and **crucially**, the BWA-MEM index image (`chr1.fa.img`) that we built back in Step 1.

This tutorial step uses the reduced `chr1.fa` and `chr1.fa.img` assets rather than the full `GRCh38.d1.vd1.fa` reference, because the entire tutorial is restricted to the `chr1:1-10000000` slice.

```bash
gatk FilterAlignmentArtifacts \
    -R reference_files/chr1.fa \
    -V data/mutect2_filtered.vcf.gz \
    -I data/mutect2_reassembly.bam \
    --bwa-mem-index-image reference_files/chr1.fa.img \
    -O data/mutect2_final_filtered.vcf.gz
```

### Deconstructing the Flags

- **`-V`**: Our previously filtered VCF file.
- **`-R`**: The `chr1.fa` tutorial reference used by this final alignment check.
- **`-I`**: The "reassembly BAM". This contains the reads exactly as Mutect2 aligned them locally during the variant calling step.
- **`--bwa-mem-index-image`**: The compressed `.img` BWA index. The GATK tool loads this directly into memory to rapidly re-verify the alignments of the suspect reads.
- **`-O`**: The final, squeaky-clean output VCF.

## Inspecting the Output

Once complete, `mutect2_final_filtered.vcf.gz` is ready for analysis.

In this tutorial dataset, the final file contains **5 surviving variants**, and all **5 are `PASS`** after the alignment-artifact check.

### How the Filter Works Under the Hood

When Mutect2 initially calls variants, it only aligns reads locally to the active region it is processing. This is fast, but it can be tricked by homologous regions or pseudogenes. A read that actually belongs on Chromosome 5 might map poorly, but just well enough to the local active region on Chromosome 1 to simulate a mutation.

`FilterAlignmentArtifacts` solves this by taking the raw read sequences from the `mutect2_reassembly.bam` and passing them through the `chr1.fa.img` BWA-MEM index. This forces the read to be aligned against the *entire* reference genome.

- If the read maps equally well or better to a completely different location, its support for our variant is rescinded.
- If a variant loses too much read support this way, it fails the filter.

### VCF Output Annotations

If the tool identifies a variant as an alignment artifact, it will append `alignment` to the variant's `FILTER` column. In this tutorial run, none of the final surviving variants carry that flag, but the header of the final VCF still defines the filter because it is part of the tool's output schema.

![Final Filtering Outputs](images/screenshots/6.final_filtering.png)

In the screenshot above, you can see several variants that successfully made it through the alignment filter:

1. **The Passed Variants**: Every variant visible here successfully passed (`PASS`). If you look at their `INFO` columns, you'll see metrics like `ALIGN_DIFF=31` and `NALIGNS=2`, or `ALIGN_DIFF=5` and `NALIGNS=2`, or `NALIGNS=1`. In all these cases, there were very few alternative alignments (or none at all), and the primary alignment was vastly superior to any alternatives. These are highly confident somatic variants.

2. *(Example)* **A Failed Variant**: If there *had* been an alignment artifact in this window, it would be flagged with `alignment` in the Filter column. Its `INFO` column might look something like `ALIGN_DIFF=4` and `NALIGNS=12`. This means there were 12 other valid places in the genome these reads could have mapped to, and the score difference between this spot and the next best spot was very small (4). The filter would catch this as an ambiguous read mapping and reject it.

You can count how many high-confidence somatic mutations survived this final gauntlet with a variant-only command:

```bash
zgrep -v '^#' data/mutect2_final_filtered.vcf.gz | cut -f7 | grep -c '^PASS$'
```

Congratulations! You have successfully completed the GDC Somatic Variant Calling Pipeline!
