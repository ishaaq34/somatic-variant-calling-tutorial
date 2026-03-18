# Preface — Why This Project Exists

## Background

Cancer is fundamentally a disease of the genome. Mutations that accumulate in somatic cells — mutations not present in the germline — drive tumour initiation, progression, and the development of drug resistance. Identifying those somatic mutations accurately is therefore one of the most important tasks in cancer genomics.

This project is a self-directed, hands-on study of **somatic variant calling** using the **GATK4 MuTect2** engine and the reference workflow maintained by the NCI **Genomic Data Commons (GDC)**. The GDC pipeline is the standard used to generate the mutation call sets distributed through TCGA (The Cancer Genome Atlas) and other large-scale cancer studies, making it an ideal starting point for anyone wanting to work with real cancer genomics data.

---

## What Is Somatic Variant Calling?

In a paired tumour–normal sequencing experiment, two DNA samples from the same patient are sequenced:

- **Normal sample** — germline DNA (e.g., blood), free of somatic mutations
- **Tumour sample** — cancer tissue, harbouring somatic mutations on top of the patient's germline

A somatic variant caller compares the two samples and reports variants that are present *only* in the tumour — these are the somatic mutations of interest. The challenge is distinguishing true somatic events from:

| Source of noise | Example |
| --------------- | ------- |
| Germline variants | Shared SNPs and rare inherited variants |
| Sequencing errors | PCR artefacts, base-quality errors |
| Cross-sample contamination | Reads from another sample leaking in |
| Mapping artefacts | Multi-mapping reads, alignment errors near repeats |

GATK4 MuTect2 addresses each of these with a series of statistical models and post-call filters.

---

## The GDC Reference Workflow

The pipeline implemented here is a faithful reproduction of the:

> **GDC DNA-Seq WGS Variant Calling Pipeline**  
> <https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/DNA_Seq_WGS/>

Key design choices inherited from the GDC specification:

- **hg38 reference genome** (`Homo_sapiens_assembly38.fasta`) — the current standard for human genomics
- **gnomAD germline resource** — for allele frequency filtering of common germline variants
- **Custom Panel of Normals (PON)** — built from unmatched normal samples to capture systematic technical noise
- **Contamination estimation** — using `GetPileupSummaries` + `CalculateContamination` before filtering

---

## Learning Objectives

By working through this tutorial series, the reader will be able to:

1. **Download and validate** all GDC reference files required for the pipeline
2. **Construct a Panel of Normals** from real normal-sample BAMs using `CreateSomaticPanelOfNormals`
3. **Estimate contamination** in a tumour BAM and understand how that estimate propagates to filtering
4. **Run MuTect2** in tumour-normal mode and understand its output VCF fields
5. **Apply multi-layer filters** (`FilterMutectCalls`, `FilterAlignmentArtifacts`) and interpret their effects on call sets
6. **Annotate variants** with functional impact predictions using SnpEff
7. **Interpret the final VCF** — read FILTER tags, FORMAT fields, and INFO annotations fluently
8. **Convert VCF to MAF** for downstream analysis with oncology-focused tools

---

## Scope and Limitations

This tutorial is intentionally **minimal and pedagogical**:

- It uses a **small genomic region** (chromosome 1 subset) for speed; real analyses run on the full genome
- Tools are run **directly via shell commands**, without workflow managers (Snakemake, Nextflow) or containers (Docker, Singularity) — these are realistic next steps
- The focus is on **understanding each step**, not on production throughput optimisation

---

## Data Sources

| Data | Source |
| ---- | ------ |
| Tumour + Normal BAMs | TCGA open-access BAMs via the GDC Data Portal (`gdc-client`) |
| Reference FASTA (hg38) | GDC Reference Files (`Homo_sapiens_assembly38.fasta`) |
| Germline resource | gnomAD v3 (GDC-distributed version) |
| Common variants VCF | `af-only-gnomad.hg38.vcf.gz` (for PON and contamination) |

All reference files used here are publicly available under the GDC data use policy for open-access data.

---

## How to Use This Repository

The tutorial is split into seven numbered steps, each in its own `_pass.md` file inside the `tutorial/` directory. Each file is self-contained and explains:

- **What** the step does
- **Why** it is necessary
- **How** to run the command(s)
- **What to check** in the output

Start from `tutorial/01_download_references_pass.md` and work through in order. Each step produces outputs consumed by the next.

---

*This project was built as part of a self-directed curriculum in cancer bioinformatics, with the goal of developing practical experience in somatic variant analysis and genomic data interpretation.*
