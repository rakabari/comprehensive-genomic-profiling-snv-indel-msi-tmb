/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { ALIGNBAM } from '../modules/project/read_mapping/map_reads.nf'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_PRE_CIVIC } from '../modules/nf-core/bcftools/view/main.nf'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_POST_CIVIC } from '../modules/nf-core/bcftools/view/main.nf'
include { CIVICPY_ANNOTATE } from '../modules/nf-core/civicpy/annotate/main.nf'
include { CIVICPY_UPDATE_CACHE } from '../modules/project/clinical_knowledge/refresh_cache/refresh_knowledge.nf'
include { FASTP } from '../modules/nf-core/fastp/main.nf'
include { FASTQC } from '../modules/nf-core/fastqc/main.nf'
include { FGBIO_FASTQTOBAM } from '../modules/nf-core/fgbio/fastqtobam/main.nf'
include { GATK4_CALCULATECONTAMINATION } from '../modules/nf-core/gatk4/calculatecontamination/main.nf'
include { GATK4_FILTERMUTECTCALLS } from '../modules/nf-core/gatk4/filtermutectcalls/main.nf'
include { GATK4_GETPILEUPSUMMARIES } from '../modules/nf-core/gatk4/getpileupsummaries/main.nf'
include { GATK4_LEARNREADORIENTATIONMODEL } from '../modules/nf-core/gatk4/learnreadorientationmodel/main.nf'
include { GATK4_MUTECT2 } from '../modules/nf-core/gatk4/mutect2/main.nf'
include { GIT_CLONEMSISENSOR2MODEL } from '../modules/project/microsatellite/fetch_model/retrieve_model.nf'
include { MSISENSOR2_MSI } from '../modules/nf-core/msisensor2/msi/main.nf'
include { MSISENSORPRO_PRO } from '../modules/nf-core/msisensorpro/pro/main.nf'
include { MULTIQC } from '../modules/nf-core/multiqc/main.nf'
include { PERBASE } from '../modules/nf-core/perbase/main.nf'
include { PICARD_MARKDUPLICATES } from '../modules/nf-core/picard/markduplicates/main.nf'
include { PICARD_COLLECTMULTIPLEMETRICS } from '../modules/nf-core/picard/collectmultiplemetrics/main.nf'
include { PICARD_COLLECTHSMETRICS } from '../modules/nf-core/picard/collecthsmetrics/main.nf'
include { PICARD_INTERVALLISTTOBED } from '../modules/project/intervals/convert_to_bed/convert_intervals.nf'
include { paramsSummaryMap } from 'plugin/nf-schema'
include { paramsSummaryMultiqc } from '../subworkflows/nf-core/utils_nfcore_pipeline/main.nf'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline/main.nf'
include { formatMethodsReport } from '../subworkflows/project/run_control/session.nf'
include { CNVKIT_BATCH } from '../modules/nf-core/cnvkit/batch/main.nf'
include { ENRICH_VARIANT_CALLS } from '../subworkflows/project/variant_enrichment/annotate_calls.nf'
include { TMB } from '../modules/project/mutation_burden/estimate_burden.nf'

include { PICARD_INTERVALLISTTOBED as BAITS_TO_BED } from '../modules/project/intervals/convert_to_bed/convert_intervals.nf'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PROFILE_TUMOR_SAMPLE {
    take:
    ch_samplesheet // channel: samplesheet read in from --input
    baits // channel: tuple of meta and baits region file read in from --baits
    targets // channel: tuple of meta and targets region file read in from --targets
    use_msi_pro // boolean indicating if MSIsensor-pro can be run
    msi_sensor2_model_name // name of desired model directory in https://github.com/niu-lab/msisensor2.git
    adapters_fasta // optional path to adapter sequences
    pon_cnn // optional path to panel of normal reference CNN file for use with CNVkit
    ch_bwa // channel: val(reference meta), path(bwamem2 index directory)
    ch_dict // channel: val(reference meta), path(reference .dict file)
    ch_fasta // channel: val(reference meta), path(reference FASTA file)
    ch_fasta_fai // channel: val(reference meta), path(reference .fai file)
    ch_fasta_gzi // channel: val(reference meta), path(reference .gzi file)
    ch_pop_germline_resource // channel [optional]: val(reference_meta), path(germline_resource VCF)
    ch_pop_germline_resource_tbi // channel [optional]: val(reference_meta), path(germline_resource VCF index)
    ch_pon_vcf // channel [optional]: val(reference_meta), path(panel_of_normals VCF)
    ch_pon_tbi // channel [optional]: val(reference_meta), path(panel_of_normals VCF index)
    snpeff_genome_info // channel: [ val(meta), val(genome_info) ]
    ensemblvep_info // channel: [ val(meta), val(genome_version), val(vep_species), val(cache_version) ]
    ch_snpeff_cache // channel [optional]: path(snpeff_cache)
    tmb_mutect2_config // path(tmb_mutect2_config)
    tmb_vep_config // path(tmb_vep_config)
    ch_vep_cache // channel [optional]: path(vep_cache)
    vep_extra_files_no_meta // channel [optional]: [path(cosmic_vcf), path(cosmic_tbi), path(gnomad_vcf), path(gnomad_tbi)] (subset depending on which params are set)
    ch_msi2_scan // channel: tuple val(meta), path(msisensor2_scan) - optional scan for non-human panels
    ch_msi_pro_sites // channel: tuple val(meta), path(msisensor_pro_sites) - scan list or trained baseline for msisensor-pro
    skip_tmb // boolean: skip TMB calculation
    skip_civicpy // boolean: skip CIViCpy annotation
    skip_cnv // boolean: skip CNV analysis
    skip_msi // boolean: skip MSI analysis
    annotation_genome_version // string: genome version for annotation (e.g. GRCh38)
    outdir // string: pipeline output directory
    multiqc_config // optional path to custom MultiQC config
    multiqc_logo // optional path to custom MultiQC logo

    main:
    ch_software_versions = channel.empty()
    ch_qc_report_inputs = channel.empty()
    FASTQC(ch_samplesheet)

    ch_qc_report_inputs = ch_qc_report_inputs.mix(FASTQC.out.zip.collect { _meta, zip -> zip })
    ch_software_versions = ch_software_versions.mix(FASTQC.out.versions.first())

    // Always output filtered and discarded read FASTQs, never output a merged fastq
    FASTP(ch_samplesheet, adapters_fasta, false, true, false)
    ch_qc_report_inputs = ch_qc_report_inputs.mix(FASTP.out.json.collect { _meta, json -> json })
    ch_software_versions = ch_software_versions.mix(FASTP.out.versions.first())

    FGBIO_FASTQTOBAM(FASTP.out.reads)
    ch_software_versions = ch_software_versions.mix(FGBIO_FASTQTOBAM.out.versions.first())

    ALIGNBAM(FGBIO_FASTQTOBAM.out.bam, ch_fasta, ch_fasta_fai, ch_dict, ch_bwa, "coordinate")
    ch_software_versions = ch_software_versions.mix(ALIGNBAM.out.versions.first())

    PICARD_MARKDUPLICATES(ALIGNBAM.out.bam, ch_fasta, ch_fasta_fai)
    // Keep BAM and BAI paired by sample metadata, not arrival order.
    ch_deduplicated_bam_with_index = PICARD_MARKDUPLICATES.out.bam.join(PICARD_MARKDUPLICATES.out.bai)
    ch_qc_report_inputs = ch_qc_report_inputs.mix(PICARD_MARKDUPLICATES.out.metrics.collect { _meta, metrics -> metrics })
    ch_software_versions = ch_software_versions.mix(PICARD_MARKDUPLICATES.out.versions.first())

    // GATK4_MUTECT2 expects just the path for each of the VCF files, no meta
    ch_tumor_bam_with_targets = ch_deduplicated_bam_with_index
        .map { meta, bam, bai -> tuple(meta, bam, bai, targets[1]) }
    GATK4_MUTECT2(
        ch_tumor_bam_with_targets,
        ch_fasta,
        ch_fasta_fai,
        ch_fasta_gzi,
        ch_dict,
        ch_pop_germline_resource.map { _meta, vcf -> vcf },
        ch_pop_germline_resource_tbi.map { _meta, tbi -> tbi },
        ch_pon_vcf.map { _meta, vcf -> vcf },
        ch_pon_tbi.map { _meta, tbi -> tbi },
    )
    ch_software_versions = ch_software_versions.mix(GATK4_MUTECT2.out.versions.first())

    //
    // MODULE: GATK4/LEARNREADORIENTATIONMODEL
    // Learns strand artifact priors from f1r2 counts to filter orientation bias artifacts (e.g. FFPE deamination)
    //
    GATK4_LEARNREADORIENTATIONMODEL(
        GATK4_MUTECT2.out.f1r2.map { meta, f1r2 -> tuple(meta, [f1r2].flatten()) } // Mutect2 emits a single Path; wrap and flatten so the module always receives List<Path>
    )

    //
    // MODULE: GATK4/GETPILEUPSUMMARIES
    // Summarizes read support for known variant sites across panel to estimate cross-sample contamination
    // If no germline resource is provided, the filtered channel is empty and the process won't run
    //
    ch_germline_resource_pileup = ch_pop_germline_resource
        .filter { _meta, vcf -> vcf != [] }
        .map { _meta, vcf -> vcf }
    ch_germline_resource_pileup_tbi = ch_pop_germline_resource_tbi
        .filter { _meta, tbi -> tbi != [] }
        .map { _meta, tbi -> tbi }

    GATK4_GETPILEUPSUMMARIES(
        ch_tumor_bam_with_targets,
        ch_fasta,
        ch_fasta_fai,
        ch_dict,
        ch_germline_resource_pileup,
        ch_germline_resource_pileup_tbi,
    )

    //
    // MODULE: GATK4/CALCULATECONTAMINATION
    // Estimates cross-sample contamination from pileup summaries
    //
    ch_tumor_pileup_inputs = GATK4_GETPILEUPSUMMARIES.out.table
        .map { meta, table -> tuple(meta, table, []) } // no matched normal
    GATK4_CALCULATECONTAMINATION(ch_tumor_pileup_inputs)

    ch_somatic_calls_with_artifact_priors = GATK4_MUTECT2.out.vcf
        .join(GATK4_MUTECT2.out.tbi)
        .join(GATK4_MUTECT2.out.stats)
        .join(GATK4_LEARNREADORIENTATIONMODEL.out.artifactprior) // An artifact prior is mandatory; unlike contamination, it is not an optional input.

    // remainder: true lets samples flow through even when CALCULATECONTAMINATION didn't run (no germline resource);
    // the final map treats both null (unmatched) and [] as "absent", so no intermediate coercion is needed.
    ch_somatic_filter_inputs = ch_somatic_calls_with_artifact_priors
        .join(GATK4_CALCULATECONTAMINATION.out.segmentation, remainder: true)
        .join(GATK4_CALCULATECONTAMINATION.out.contamination, remainder: true)
        .map { meta, vcf, tbi, stats, artifactprior, segmentation, contamination ->
            tuple(meta, vcf, tbi, stats,
                [artifactprior],                      // orientationbias: list required for .collect() in module
                segmentation ? [segmentation] : [],   // segmentation table: list required for .collect() in module
                contamination ? [contamination] : [], // contamination table: list required for .collect() in module
                [],                                    // contamination estimate (unused)
            )
        }
    GATK4_FILTERMUTECTCALLS(
        ch_somatic_filter_inputs,
        ch_fasta,
        ch_fasta_fai,
        ch_dict,
    )
    ch_software_versions = ch_software_versions.mix(GATK4_FILTERMUTECTCALLS.out.versions.first())

    //
    // SUB-WORKFLOW: ENRICH_VARIANT_CALLS
    //
    ENRICH_VARIANT_CALLS(
        GATK4_FILTERMUTECTCALLS.out.vcf,
        ch_fasta,
        snpeff_genome_info,
        ensemblvep_info,
        ch_snpeff_cache,
        ch_vep_cache,
        vep_extra_files_no_meta,
    )
    ch_software_versions = ch_software_versions.mix(ENRICH_VARIANT_CALLS.out.versions.first())
    ch_qc_report_inputs = ch_qc_report_inputs.mix(ENRICH_VARIANT_CALLS.out.reports)

    //
    // MODULE: BCFTOOLS_VIEW_PRE_CIVIC (pre-filter before CIVICPY annotation)
    // Applies PASS/SNP/POPAF/VAF filters and targets BED to reduce variant count
    // before the expensive CIVICPY annotation step, and serves as the sole TMB
    // pre-filter when --skip_civicpy is used.
    //
    if (!skip_tmb) {
        BCFTOOLS_VIEW_PRE_CIVIC(
            ENRICH_VARIANT_CALLS.out.vcf_ann,
            [], // regions (unused)
            targets[1], // targets BED file
            [], // samples (unused)
        )
        // NB: CIViCpy only sees pre-filtered PASS SNPs for TMB calculation; full VCF annotations are not required.
        if (!skip_civicpy) {
            CIVICPY_UPDATE_CACHE()
            CIVICPY_ANNOTATE(
                BCFTOOLS_VIEW_PRE_CIVIC.out.vcf.join(BCFTOOLS_VIEW_PRE_CIVIC.out.tbi),
                annotation_genome_version,
                CIVICPY_UPDATE_CACHE.out.cache.first(),
            )
        }
    }

    //
    // MODULE: BCFTOOLS_VIEW_POST_CIVIC (filter out CIVIC-annotated variants) and TMB
    // Same skip_tmb gate as above — separated for readability (filtering vs TMB calculation)
    //
    if (!skip_tmb) {
        if (!skip_civicpy) {
            BCFTOOLS_VIEW_POST_CIVIC(
                CIVICPY_ANNOTATE.out.vcf.map { meta, vcf -> tuple(meta, vcf, []) },
                [], // regions (unused)
                [], // targets (not necessary -- already restricted by BCFTOOLS_VIEW_PRE_CIVIC)
                [], // samples (unused)
            )
            ch_tmb_eligible_variants = BCFTOOLS_VIEW_POST_CIVIC.out.vcf
                .join(BCFTOOLS_VIEW_POST_CIVIC.out.tbi)
        } else {
            ch_tmb_eligible_variants = BCFTOOLS_VIEW_PRE_CIVIC.out.vcf
                .join(BCFTOOLS_VIEW_PRE_CIVIC.out.tbi)
        }

        //
        // MODULE: TMB
        //
        TMB(ch_tmb_eligible_variants, targets, tmb_vep_config, tmb_mutect2_config)
        ch_software_versions = ch_software_versions.mix(TMB.out.versions.first())
    }
    //
    // CNVKIT_BATCH
    //
    // Currently the pipeline does not support matched tumor-normal analysis, so an empty
    //   list is supplied for the normal BAM.
    if (!skip_cnv) {
        baits_are_bed = baits[1].getExtension() == "bed"
        if (!baits_are_bed) {
            BAITS_TO_BED(baits)
        }
        ch_baits_bed = baits_are_bed ? baits : BAITS_TO_BED.out.bed.collect()
        ch_cnv_bam_pair = PICARD_MARKDUPLICATES.out.bam.map { meta, bam -> tuple(meta, bam, []) }
        CNVKIT_BATCH(
            ch_cnv_bam_pair,
            ch_fasta,
            ch_fasta_fai,
            ch_baits_bed, // note the process labels this "targets", however CNVkit documentation recommends using baits
            tuple([], pon_cnn), // no metadata supplied for the optional panel of normal reference cnn file
            false // boolean, true indicates no tumor sample, multiple normal samples, only output a PON reference
        )
        ch_software_versions = ch_software_versions.mix(CNVKIT_BATCH.out.versions.first())
    }

    //
    // MODULE: MSISENSOR2_MSI or MSISENSORPRO_PRO
    //
    // MSIsensor-pro is free for non-profit use but a license is required for commercial use
    // https://github.com/xjtu-omics/msisensor-pro/blob/master/docs/2_License.md
    if (!skip_msi) {
        if (use_msi_pro) {
            MSISENSORPRO_PRO(
                ch_deduplicated_bam_with_index,
                ch_msi_pro_sites,
                [[:], []], // fasta and fai are only required for CRAM format
                [[:], []],
            )
            ch_software_versions = ch_software_versions.mix(MSISENSORPRO_PRO.out.versions.first())
        }
        else {
            // Currently the pipeline does not support matched tumor-normal analysis, so an empty
            //   list is supplied for the normal BAM. No interval list is passed.
            // An optional scan file can be provided via --msisensor2_scan (e.g. for non-human panels).
            ch_bam_for_msi = ch_deduplicated_bam_with_index.map { meta, bam, bai -> tuple(meta, bam, bai, [], [], []) }
            ch_msi2_scan_file = ch_msi2_scan.map { _meta, scan -> scan }
            GIT_CLONEMSISENSOR2MODEL(msi_sensor2_model_name)
            ch_software_versions = ch_software_versions.mix(GIT_CLONEMSISENSOR2MODEL.out.versions.first())
            MSISENSOR2_MSI(
                ch_bam_for_msi,
                ch_msi2_scan_file,
                GIT_CLONEMSISENSOR2MODEL.out.model.collect(),
            )
            ch_software_versions = ch_software_versions.mix(MSISENSOR2_MSI.out.versions.first())
        }
    }


    PICARD_COLLECTMULTIPLEMETRICS(ALIGNBAM.out.bam_bai, ch_fasta, ch_fasta_fai)
    ch_qc_report_inputs = ch_qc_report_inputs.mix(PICARD_COLLECTMULTIPLEMETRICS.out.metrics.collect { _meta, metrics -> metrics })
    ch_software_versions = ch_software_versions.mix(PICARD_COLLECTMULTIPLEMETRICS.out.versions.first())

    ch_bam_and_regions = ch_deduplicated_bam_with_index.map { meta, bam, bai -> tuple(meta, bam, bai, baits[1], targets[1]) }
    PICARD_COLLECTHSMETRICS(ch_bam_and_regions, ch_fasta, ch_fasta_fai, ch_fasta_gzi, ch_dict)
    ch_qc_report_inputs = ch_qc_report_inputs.mix(PICARD_COLLECTHSMETRICS.out.metrics.collect { _meta, metrics -> metrics })
    ch_software_versions = ch_software_versions.mix(PICARD_COLLECTHSMETRICS.out.versions.first())

    PERBASE(ALIGNBAM.out.bam_bai, ch_fasta.join(ch_fasta_fai).first())
    ch_software_versions = ch_software_versions.mix(PERBASE.out.versions.first())

    //
    // Collate and save software versions
    //
    // Modules use two version-reporting conventions; normalize both for MultiQC.
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_version_yaml_entries = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            "${process}:\n${tool_versions.unique().sort().join('\n')}"
        }

    softwareVersionsToYAML(ch_software_versions.mix(topic_versions.versions_file))
        .mix(topic_version_yaml_entries)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'cgp_software_mqc_versions.yml',
            sort: true,
            newLine: true,
        ).set { ch_collated_versions }

    ch_multiqc_config = channel.fromPath(
        "${projectDir}/resources/report_settings.yml",
        checkIfExists: true,
    )
    ch_multiqc_custom_config = multiqc_config
        ? channel.fromPath(multiqc_config, checkIfExists: true)
        : channel.empty()
    ch_multiqc_logo = multiqc_logo
        ? channel.fromPath(multiqc_logo, checkIfExists: true)
        : channel.empty()

    summary_params = paramsSummaryMap(
        workflow,
        parameters_schema: "nextflow_schema.json",
    )
    ch_workflow_summary = channel.value(paramsSummaryMultiqc(summary_params))
    ch_qc_report_inputs = ch_qc_report_inputs.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml')
    )

    ch_qc_report_inputs = ch_qc_report_inputs.mix(ch_collated_versions)

    MULTIQC(
        ch_qc_report_inputs.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        [],
    )

    emit:
    multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions = ch_software_versions // channel: [ path(versions.yml) ]
}
