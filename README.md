<h1>
  <img src="docs/logo.svg" alt="Logo" style="height: 200px; vertical-align: middle;">
</h1>

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25083732.svg)](https://doi.org/10.5281/zenodo.25083732)
[![miRdeX-nf CI](https://img.shields.io/github/actions/workflow/status/antoglz/miRdeX-nf/ci.yml?label=CI%20tests%20%7C%20end-to-end&logo=github)](https://github.com/antoglz/miRdeX-nf/actions/workflows/ci.yml)
[![nf-test](https://img.shields.io/github/actions/workflow/status/antoglz/miRdeX-nf/nf-test.yml?label=nf-test&logo=github)](https://github.com/antoglz/miRdeX-nf/actions/workflows/nf-test.yml)
[![nf-core linting](https://img.shields.io/github/actions/workflow/status/antoglz/miRdeX-nf/linting.yml?label=nf-core%20linting&logo=github)](https://github.com/antoglz/miRdeX-nf/actions/workflows/linting.yml)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![run with conda](https://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

## Introduction

**miRdeX-nf** is a Nextflow-based pipeline for differential expression analysis of microRNAs (miRNAs) from small RNA-seq data. One of its key features is the ability to process multiple comparisons, projects, or species within a single execution. Users can provide data from all projects of interest, and miRdeX-nf will independently process each dataset and generate the corresponding results in a single pipeline run.

![mirdex-nf metro map](docs/mirdex_metromap.svg)

> This metro map was inspired by the workflow representation style used in the [nf-core/rnaseq](https://github.com/nf-core/rnaseq/tree/master) documentation. In case the image above is not loading, please have a look at the [static version](docs/mirdex_metromap_static.svg).

1. Input data: SRA accessions, local FASTQ files, or precomputed count matrices
2. Optional SRA data download (`prefetch` and `fasterq-dump`)
3. Read preprocessing (FASTQ):
   - Adapter and quality trimming (`fastp`)
   - Quality control (`FastQC`, `MultiQC`)
   - Filtering against user-provided reference FASTA (`Bowtie`)
   - Genome alignment with user-supplied genome (`Bowtie`)
4. Validation of sequencing depth for each library and minimum number of biological replicates per condition
5. Small RNA quantification:
   - Raw counts of small RNAs
   - Generation of raw count matrices
6. Exploratory and differential expression analysis:
   - Low-count filtering
   - Principal Component Analysis (PCA)
   - `DESeq2`
7. miRNA annotation and isomiR classification:
   - Retrieval and preparation of reference mature and precursor miRNA sequences from `miRBase`, `sRNAanno`, and `PmiREN`:
     - `latest` mode: download and harmonization of the original reference databases at the time of execution
     - `stable` mode (default): retrieval of previously harmonized and versioned reference databases archived in Zenodo
   - Selection of a single reference database per species according to the user-defined order of preference
   - Initial alignment of sRNA sequences to reference mature and precursor miRNAs (`BLASTn`)
   - Classification of aligned sequences into:
     - Canonical miRNAs (perfect match to mature sequence)
     - Templated isomiRs (sequence variants that align perfectly with the precursor)
     - Non-templated isomiRs (variants with mismatches or additions not present in the precursor)
   - Re-alignment of non-templated sequences to the user-provided genome to discard perfect matches elsewhere (potential false positives) (`Bowtie`)
   - Abundance filtering based on minimum Reads Per Million (RPM) or relative abundance compared to the canonical miRNA:
     - Sequences passing the threshold are labeled as `PASS`
     - Sequences below threshold are labeled as `REJECT`
   - Final classification of detected isomiRs
   - Annotation of differentially expressed sRNAs to identify those corresponding to miRNAs or isomiRs
8. Global patterns of DE miRNAs
   - Generation of binary matrices indicating which miRNAs are differentially expressed across the analyzed conditions
   - Creation of log2FC matrices showing the direction and magnitude of expression changes
   - Summary provided at both individual miRNA and miRNA family levels
   - Designed to support global analysis and identification of shared or condition-specific expression patterns

## Documentation

Complete documentation for **miRdeX-nf**, including usage, pipeline parameters, workflow steps, output descriptions, and a complete tutorial, is available at the [miRdeX-nf documentation website](https://antoglz.github.io/miRdeX-nf-docs/).

## Usage

To run **miRdeX-nf**, you must provide a properly formatted samplesheet specifying the inputs and metadata for each analysis. The pipeline supports multiple input types, including FASTQ files, SRA accession lists, and raw count matrices. Only the FASTQ input format is shown below; for full details on all supported input types, see the [usage documentation](https://antoglz.github.io/miRdeX-nf-docs/docs/usage).

**samplesheet.csv**:

```csv
Id,File,Metadata,Genome,Group
sample1,data/sample1.fastq.gz,metadata/PROJECT1_meta.tsv,genomes/ath.fa,
sample2,data/sample2.fastq.gz,metadata/PROJECT1_meta.tsv,genomes/ath.fa,
sample3,data/sample3.fastq.gz,metadata/PROJECT1_meta.tsv,genomes/ath.fa,
sample4,data/sample4.fastq.gz,metadata/PROJECT1_meta.tsv,genomes/ath.fa,
sample5,data/sample5.fastq.gz,metadata/PROJECT1_meta.tsv,genomes/ath.fa,
sample6,data/sample6.fastq.gz,metadata/PROJECT1_meta.tsv,genomes/ath.fa,
```

In this example, each row represents a single-end FASTQ file associated with a sample to be analyzed. On the other hand, the columns represent:

- **Id**: FASTQ file identifier. It represents the sample ID and must match the Run column in the metadata file.
- **File**: Path to the input FASTQ file.
- **Metadata**: Path to a metadata file describing the experimental design (e.g., sample conditions, replicates).
- **Genome** *(optional)*: Path to a reference genome FASTA file. Required if genome-based filtering or isomiR annotation is enabled.
- **Group** *(optional)*: Used when input is a count matrix. Not required when using FASTQ files.

The pipeline can be executed as follows:

```bash
nextflow run antoglz/miRdeX-nf -r v1.0.0 \
    --input <SAMPLESHEET> \
    --outdir <OUTDIR> \
    -profile <docker|singularity|conda>
```

> [!NOTE] 
> For a detailed explanation of how to prepare each input type, as well as additional details and functionality, please refer to the [usage documentation](https://antoglz.github.io/miRdeX-nf-docs/docs/usage) and the [parameter documentation](https://antoglz.github.io/miRdeX-nf-docs/docs/parameters).


## Pipeline output

The pipeline produces a structured set of results, including processed libraries, quality control reports, quantification tables, differential expression results, and miRNA/isomiR annotations. For a **comprehensive description of the generated outputs and accompanying reports**, please refer to the [output documentation](https://antoglz.github.io/miRdeX-nf-docs/docs/output).

## Credits

We gratefully acknowledge the [nf-core](https://nf-co.re) community, whose work has established the benchmark for robust, reproducible, and well-documented bioinformatics workflows. Their open sharing of knowledge and best practices has been an essential reference throughout the development of miRdeX-nf.

We would also like to express our gratitude to members of the [ncRNAlab](https://www.ncrnalab.com), whose ideas, feedback, and support have contributed in different ways to the creation of this pipeline. Their involvement has been invaluable for shaping miRdeX-nf into its current form.

- [Julia Corell](https://github.com/jucosie)
- [Marta Núñez](https://github.com/marnuesa)
- [Pascual Villalba](https://github.com/pasviber)
 
## Citation

If you use miRdeX-nf in your research, please cite it using the Zenodo DOI: [10.5281/zenodo.25083732](https://doi.org/10.5281/zenodo.25083732).

All software, tool, and reference database citations for this pipeline are provided in the [citation documentation](https://antoglz.github.io/miRdeX-nf-docs/docs/citations).