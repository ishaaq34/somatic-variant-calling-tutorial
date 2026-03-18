# Somatic Variant Analysis — GATK4 MuTect2

> A hands-on, reproducible implementation of the NCI GDC somatic variant calling pipeline using GATK4 MuTect2 on paired tumour–normal whole-genome sequencing data.

---

## Overview

This repository documents a complete somatic mutation detection workflow, from raw BAM files to functionally annotated variants. The pipeline mirrors the [GDC DNA-Seq WGS Variant Calling Workflow](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/DNA_Seq_WGS/) — the reference standard used in TCGA and large-scale cancer genomics studies.

**Key features:**

- Paired tumour–normal MuTect2 calling with custom Panel of Normals (PON)
- Multi-layer filtering: statistical, contamination, strand-bias, and alignment-artifact filters
- Functional annotation with SnpEff and VCF to MAF conversion for downstream oncology analysis
- Each step is fully narrated — *what* the tool does and *why* it is needed

---

## Pipeline Overview

The full interactive pipeline diagram is available in [`mutect2_pipeline.drawio`](mutect2_pipeline.drawio) — open with [draw.io](https://app.diagrams.net/) and click any step node to jump to the tutorial.

![MuTect2 Somatic Variant Calling Pipeline](images/workflows/mutect2_pipeline-GDC%20Mutect2%20Somatic%20Pipeline.drawio.svg)

---

## Repository Contents

| File | Description |
| --- | --- |
| [PREFACE.md](PREFACE.md) | Background, motivation and learning objectives |
| [01_download_references_pass.md](01_download_references_pass.md) | Download GDC reference FASTA, gnomAD VCFs |
| [02_create_custom_pon_draft_pass.md](02_create_custom_pon_draft_pass.md) | Build Panel of Normals from normal-sample BAMs |
| [03_calculate_contamination_gdc_draft_pass.md](03_calculate_contamination_gdc_draft_pass.md) | Quantify cross-sample contamination |
| [04_mutect2_calling_pass.md](04_mutect2_calling_pass.md) | Run Mutect2 in tumour-normal mode |
| [05_filter_mutect2_draft_pass.md](05_filter_mutect2_draft_pass.md) | Apply FilterMutectCalls + FilterAlignmentArtifacts |
| [06_filter_alignment_artifacts_draft_pass.md](06_filter_alignment_artifacts_draft_pass.md) | Detailed alignment artifact filtering walkthrough |
| [07_interpreting_results_draft_pass.md](07_interpreting_results_draft_pass.md) | Interpret VCF fields, SnpEff annotation, MAF conversion |

---

## Key Concepts Covered

- Somatic vs. germline variant distinction
- Panel of Normals (PON) — construction and rationale
- Contamination estimation from allele frequencies
- Strand orientation bias modeling (`LearnReadOrientationModel`)
- VCF `FILTER`, `FORMAT`, `INFO` field interpretation
- Functional annotation: impact categories (HIGH / MODERATE / LOW / MODIFIER)
- VCF to MAF conversion for tools like `maftools`

---

## Tools Used

| Tool | Purpose |
| --- | --- |
| GATK 4.x | MuTect2, FilterMutectCalls, FilterAlignmentArtifacts, PON creation |
| BWA-MEM | Read alignment and re-alignment for artifact filtering |
| SAMtools | BAM manipulation and indexing |
| SnpEff 5.x | Functional variant annotation |
| vcf2maf | VCF to MAF format conversion |
| GDC Data Portal | TCGA open-access BAM download |

---

## References

- [GDC DNA-Seq WGS Pipeline](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/DNA_Seq_WGS/)
- [GATK Best Practices — Somatic Short Variant Discovery](https://gatk.broadinstitute.org/hc/en-us/articles/360035894731)
- [MuTect2 Paper — Nature Genetics 2018](https://www.nature.com/articles/s41588-018-0070-y)
- [SnpEff Documentation](https://pcingola.github.io/SnpEff/)
- [VCF 4.2 Specification](https://samtools.github.io/hts-specs/VCFv4.2.pdf)

---

*Self-directed project in cancer bioinformatics — somatic variant analysis using the GDC/TCGA standard workflow.*
