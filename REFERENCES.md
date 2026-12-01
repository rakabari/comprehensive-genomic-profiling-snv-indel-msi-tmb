# References

## Workflow foundations

- [Nextflow](https://www.nextflow.io/) — workflow orchestration and reproducible execution.
- [nf-core](https://nf-co.re/) — community-maintained workflow infrastructure and reusable modules. See *The nf-core framework for community-curated bioinformatics pipelines*, Nature Biotechnology (2020), [doi:10.1038/s41587-020-0439-x](https://doi.org/10.1038/s41587-020-0439-x).
- [twistcgp](https://github.com/fulcrumgenomics/twistcgp) — upstream pipeline from which CGP Pipeline is adapted, with changes to project organization, workflow structure, naming and documentation. Credit for the original implementation remains with Fulcrum Genomics and its contributors.

## Analytical tools

- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) and [fastp](https://github.com/OpenGene/fastp) — sequencing read quality control and preprocessing.
- [BWA-MEM2](https://github.com/bwa-mem2/bwa-mem2), [SAMtools](https://www.htslib.org/) and [Picard](https://broadinstitute.github.io/picard/) — alignment, alignment processing and sequencing metrics.
- [GATK](https://gatk.broadinstitute.org/) — somatic variant detection and filtering.
- [BCFtools](https://samtools.github.io/bcftools/) — variant file processing and filtering.
- [SnpEff](https://pcingola.github.io/SnpEff/), [Ensembl VEP](https://useast.ensembl.org/info/docs/tools/vep/index.html) and [CIViCpy](https://github.com/griffithlab/civicpy) — variant annotation and clinical knowledge integration.
- [pyTMB](https://github.com/bioinfo-pf-curie/TMB) — tumor mutational burden estimation.
- [CNVkit](https://cnvkit.readthedocs.io/) — copy number analysis.
- [MSIsensor2](https://github.com/niu-lab/msisensor2) and [MSIsensor-pro](https://github.com/xjtu-omics/msisensor-pro) — microsatellite instability analysis.
- [MultiQC](https://multiqc.info/) — aggregated quality control reporting.

## Reference data and methods

- [Genome in a Bottle (GIAB)](https://www.nist.gov/programs-projects/genome-bottle) — reference genome resources.
- [gnomAD](https://gnomad.broadinstitute.org/) — population allele frequency resources.
- [Friends of Cancer Research TMB Harmonization Project](https://friendsofcancerresearch.org/publication/in-silico-assessment-of-variation-in-tmb-quantification-across-diagnostic-platforms-phase-1-of-the-friends-of-cancer-research-harmonization-project/) — methodological context for tumor mutational burden quantification.

Third-party software, source code and datasets remain subject to their respective licenses and attribution requirements.
