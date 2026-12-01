# Comprehensive Genomic Profiling (CGP) Pipeline

**A Nextflow DSL2 workflow for tumor-only targeted sequencing analysis.**

The pipeline processes paired-end sequencing reads through somatic variant discovery, functional annotation, biomarker estimation, and comprehensive quality reporting.

`Nextflow ≥ 25.04.0` · `DSL2` · `Docker` · `Singularity` · `Conda`

[Documentation](handbook/README.md) · [Analysis workflow](#analysis-workflow) · [Quick start](#quick-start) · [Run the pipeline](#run-the-pipeline)

---

## Analysis workflow

| Step | Analysis stage | Tools |
| ---: | --- | --- |
| 01 | Reference genome indexing | [`bwa-mem2`](https://github.com/bwa-mem2/bwa-mem2), [`samtools`](https://www.htslib.org/) |
| 02 | Read quality control | [`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) |
| 03 | Adapter trimming | [`fastp`](https://github.com/OpenGene/fastp) |
| 04 | FASTQ-to-BAM conversion | `fgbio FastqToBam` |
| 05 | Read alignment | [`bwa-mem2`](https://github.com/bwa-mem2/bwa-mem2) |
| 06 | Duplicate marking | [`picard MarkDuplicates`](https://broadinstitute.github.io/picard/command-line-overview.html#MarkDuplicates) |
| 07 | Somatic variant calling via local haplotype assembly | [`gatk4/mutect2`](https://gatk.broadinstitute.org/hc/en-us/articles/360037593851-Mutect2) |
| 08 | Variant filtering | [`gatk4/FilterMutectCalls`](https://gatk.broadinstitute.org/hc/en-us/articles/360036856831-FilterMutectCalls) |
| 09 | Variant annotation | [`SnpEff`](https://pcingola.github.io/SnpEff/), [`Ensembl VEP`](https://useast.ensembl.org/info/docs/tools/vep/index.html), [`CIViCpy`](https://github.com/griffithlab/civicpy) |
| 10 | Variant pre-filtering for TMB | [`bcftools view`](https://samtools.github.io/bcftools/bcftools.html#view) |
| 11 | Tumor mutational burden (TMB) estimation | [`pyTMB`](https://github.com/bioinfo-pf-curie/TMB) |
| 12 | Copy number variant (CNV) calling | [`CNVkit`](https://cnvkit.readthedocs.io/en/stable/index.html) |
| 13 | Microsatellite instability (MSI) detection | [`MSIsensor2`](https://github.com/niu-lab/msisensor2) or [`MSIsensor-pro`](https://github.com/xjtu-omics/msisensor-pro) |
| 14 | Quality metric collection | [`picard CollectHsMetrics`](https://broadinstitute.github.io/picard/command-line-overview.html#CollectHsMetrics), [`picard CollectMultipleMetrics`](https://broadinstitute.github.io/picard/command-line-overview.html#CollectMultipleMetrics), [`perbase`](https://github.com/sstadick/perbase) |
| 15 | Quality control reporting | [`MultiQC`](http://multiqc.info/) |

## Quick start

### Requirements

- **Nextflow:** version 25.04.0 or later.
- **Execution environment:** Docker, Singularity, or Conda.
- **Working directory:** run all commands from the repository root.

For resource preparation and workflow architecture, refer to the [documentation index](handbook/README.md).

To display all available options, including hidden parameters:

```bash
nextflow run main.nf --help --show_hidden
```

### Genome

Download the original reference genome from [GIAB](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz).

### Baits and targets

Ensure that the bait and target files correspond to the same reference genome assembly.
BED files must conform to the [UCSC BED format specifications](https://genome.ucsc.edu/FAQ/FAQformat.html#format1); interval list files should adhere to [GATK interval list conventions](https://gatk.broadinstitute.org/hc/en-us/articles/360035531852-Intervals-and-interval-lists).

Before variant calling, target intervals are extended on both ends. Set `--target_padding` to adjust this extension; the default is `100` bp on each side.

> [!WARNING]
> If a bait file is unavailable, the panel target file can be supplied for both arguments. However, this invalidates bait-specific Picard `HsMetrics` and may increase noise in CNVkit calls because bait locations are modeled less accurately.

### Adapter sequences

For sequencing data that may contain adapter sequences, provide a FASTA file using `--adapters_fasta`. This enables `fastp` to remove the specified adapter sequences before alignment.

### Resource optimization

<details>
<summary>Pre-Generate a Genome Index</summary>

Building the human genome index for `bwa-mem2` requires **87 GB of memory**. To avoid rebuilding the index within the workflow, generate it independently and provide the index directory via `--bwa`.
For preparation instructions, see [handbook/bwamem2_index.md](/handbook/bwamem2_index.md).

Enable `--save_reference` to retain the genome index in the output directory for subsequent runs. To reuse the saved index, supply `--bwa results/reference/bwamem2`.

</details>

<details>
<summary>MSI Scan List (Optional for MSIsensor2, Auto-Generated for MSIsensor-pro)</summary>

**MSIsensor2**, the default MSI analysis tool, uses machine learning models and does not require a scan file for human genomes.
For non-human panels, a precomputed scan file may be supplied through `--msisensor2_scan`.

When MSIsensor-pro is enabled with `--use_msisensor_pro_licensed`, the workflow automatically generates a scan file from the reference genome unless `--msisensor_pro_sites` is supplied. This parameter also supports a trained baseline, which is recommended for production use.
Use `--save_reference` to retain the scan list in the output directory for future analyses.

For instructions on generating a scan file or baseline, see [handbook/msisensor_sites.md](/handbook/msisensor_sites.md).

</details>

<details>
<summary>Pre-Generate Variant Annotation Caches</summary>

SnpEff and Ensembl VEP rely on large annotation cache files. To reuse previously downloaded caches, specify the root directory of each cache with `--snpeff_cache` and/or `--ensemblvep_cache`. Missing caches are downloaded automatically, increasing execution time. For cache preparation instructions, see [handbook/variant_annotation.md](/handbook/variant_annotation.md).

Use `--save_reference` to preserve the caches in the output directory. For subsequent runs, reuse them with `--snpeff_cache results/reference/snpeff_cache/GRCh38.105` and `--ensemblvep_cache results/reference/ensemblvep_cache/vep_cache`.

</details>

### Variant calling resources

<details>
<summary>Population Germline Resource VCF</summary>

Somatic variant discovery is performed using [Mutect2](https://gatk.broadinstitute.org/hc/en-us/articles/360037593851-Mutect2) through local haplotype assembly.
Although neither a germline resource nor a panel of normals (PoN) is mandatory for Mutect2, both are recommended.
A germline resource VCF provides population allele frequencies for known germline variants, typically obtained from healthy individuals. Mutect2 uses these frequencies to estimate whether a variant is somatic or inherited. **The supplied VCF must contain allele frequency information.**

| Parameter | Input |
| --- | --- |
| `--population_germline_vcf` | Germline resource VCF |
| `--population_germline_tbi` | Corresponding TBI index |

For preparation instructions, see [handbook/germline_resource_vcf.md](/handbook/germline_resource_vcf.md).

</details>

<details>
<summary>Panel of Normals VCF</summary>

A panel of normals (PoN) VCF is an optional but recommended input for Mutect2.
A PoN aggregates variant sites observed across multiple normal samples, such as healthy tissue presumed to lack somatic alterations. Ideally, these samples share the same sequencing preparation, processing pipeline, and platform as the tumor samples.
Whereas the germline resource models population variation, the PoN helps filter technical artifacts and improve somatic variant calling quality.

| Parameter | Input |
| --- | --- |
| `--pon_vcf` | Panel of normals VCF |
| `--pon_tbi` | Corresponding TBI index |

For preparation instructions, see [handbook/panel_of_normals_vcf.md](/handbook/panel_of_normals_vcf.md).

</details>

<details>
<summary>Panel of Normals Reference for CNV Calling</summary>

An optional panel of normals (PoN) reference `.cnn` file can be supplied for [CNVkit](https://cnvkit.readthedocs.io/en/stable/index.html) via `--pon_cnn`. If no PoN reference is supplied, the workflow uses a flat reference that assumes uniform coverage across panel regions.

For instructions on preparing this file, see [handbook/cnvkit_pon.md](/handbook/cnvkit_pon.md).

</details>

<details>
<summary>Generate a gnomAD VCF for TMB Calculation</summary>

Tumor mutational burden (TMB) quantifies the somatic mutation burden within a cancer genome. Excluding germline variants is essential for its estimation. The workflow expects a VCF derived from [gnomAD](https://gnomad.broadinstitute.org/).

| Parameter | Input |
| --- | --- |
| `--gnomad_vcf` | gnomAD VCF |
| `--gnomad_tbi` | Corresponding TBI index |

For preparation instructions, see [handbook/gnomad_vcf.md](/handbook/gnomad_vcf.md).

</details>

<details>
<summary>TMB Pre-filtering Options</summary>

Before TMB estimation, annotated variants undergo two filtering stages using `bcftools view`:

1. **Pre-CIViCpy filter**: Retains only `PASS` SNPs that satisfy population and variant allele frequency thresholds. Applying this filter before CIViCpy annotation improves performance by reducing the number of variants requiring annotation.
2. **Post-CIViCpy filter**: Removes variants identified by CIViCpy as known cancer hotspots (`CIVIC != "."`) to prevent inflation of TMB estimates. This stage is omitted when `--skip_civicpy` is enabled.

Together, these filters reduce noise by excluding common germline variants, low-confidence somatic calls, and known cancer driver variants before processing with `pyTMB`.

The filtering thresholds are configurable:

- `--tmb_popaf_cutoff` (default: `3.0`): Minimum POPAF value (negative log10 of population allele frequency) to include a variant. The default of `3.0` corresponds to a population allele frequency of &le; 0.001 (0.1%), excluding common germline variants that are unlikely to be somatic. This value is derived from the Mutect2 `POPAF` INFO field.
- `--tmb_vaf_cutoff` (default: `0.10`): Minimum variant allele frequency (FORMAT/AF) to include a variant. The [Friends of Cancer Research TMB Harmonization Project](https://friendsofcancerresearch.org/publication/in-silico-assessment-of-variation-in-tmb-quantification-across-diagnostic-platforms-phase-1-of-the-friends-of-cancer-research-harmonization-project/) recommends a minimum of 0.05 (5%). The default of 0.10 (10%) provides additional stringency to reduce sub-clonal noise in tumor-only analyses.

</details>

### Skipping analysis steps

Customize the workflow by disabling individual analysis stages with the following flags:

| Parameter        | Description                                                         |
| ---------------- | ------------------------------------------------------------------- |
| `--skip_cnv`     | Skip CNV calling with CNVkit                                        |
| `--skip_msi`     | Skip microsatellite instability analysis (MSIsensor2/MSIsensor-pro) |
| `--skip_tmb`     | Skip tumor mutational burden calculation (pyTMB)                    |
| `--skip_civicpy` | Skip CIViCpy variant annotation                                     |

For example, the following command runs the workflow with MSI and TMB analysis disabled:

```console
nextflow run main.nf \
   -profile docker \
   --input samplesheet.csv \
   --fasta hg38_giab.fa \
   --baits baits.bed \
   --targets targets.bed \
   --outdir results \
   --skip_msi \
   --skip_tmb
```

### Variant filtering with FilterMutectCalls

After somatic variant discovery with Mutect2, the workflow uses [`FilterMutectCalls`](https://gatk.broadinstitute.org/hc/en-us/articles/360036856831-FilterMutectCalls) to annotate call quality in accordance with [GATK Best Practices for somatic variant discovery](https://www.biorxiv.org/content/biorxiv/early/2019/12/02/861054/DC1/embed/media-1.pdf?download=true) (Benjamin et al., 2019).

> [!NOTE]
> `FilterMutectCalls` does **not** remove variants from the VCF. It applies soft filtering, preserving the complete call set for downstream analysis.

The VCF `FILTER` column records specific filter reasons, such as `germline`, `weak_evidence`, and `strand_bias`. Variants that satisfy all filters are labeled `PASS`. This provides transparent quality annotations for downstream tools and analysts.

Germline filtering relies on `POPAF` values calculated by Mutect2 from the gnomAD germline resource. Variants with high population allele frequencies are flagged as `germline`.

## Run the pipeline

The example below demonstrates a full pipeline invocation, including optional reference resources and annotation caches. Select the execution profile appropriate for your environment.

```console
nextflow run main.nf \
   -profile <docker/singularity/conda> \
   --fasta hg38_giab.fa \
   --input samplesheet.csv \
   --baits baits.bed \
   --targets targets.bed \
   --outdir results \
   --bwa resources/hg38_giab/bwamem2 \
   --msisensor2_scan resources/hg38_giab.msisensor2_scan.list \
   --ensemblvep_cache resources/ensemblevep_cache/vep_cache \
   --snpeff_cache resources/snpeff_cache/GRCh38.105 \
   --population_germline_vcf resources/af-only-gnomad.hg38.vcf.gz \
   --population_germline_tbi resources/af-only-gnomad.hg38.vcf.gz.tbi \
   --pon_vcf resources/1000g_pon.hg38.vcf.gz \
   --pon_tbi resources/1000g_pon.hg38.vcf.gz.tbi \
   --pon_cnn resources/pon.cnn \
   --gnomad_vcf resources/all_chromosomes.intersect.vcf.bgz \
   --gnomad_tbi resources/all_chromosomes.intersect.vcf.bgz.tbi
```
