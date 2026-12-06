/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Loaded from modules/local/
//

include { MULTIQC } from "../../../modules/local/multiqc"

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT NF-CORE MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Installed directly from nf-core/modules
//

include { FASTQC } from "../../../modules/nf-core/fastqc"

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW QUALITY_CONTROL
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow QUALITY_CONTROL {
    take:
        ch_input            // channel: [[species:val(species), project:val(project)], path(file)]
        val_skip_multiqc    // boolean: true/false
        val_type            // value: Raw/Trimmed

    main:

        // Versions channels
        ch_versions         = channel.empty()

        // MULTIQC channels
        multiqc_report      = channel.empty()

        // Add the type to the meta.id
        ch_input
            .map { meta, file ->
                def updatedMeta = meta.clone()
                updatedMeta.id = "${meta.id}_${val_type}"
                return [updatedMeta + [type: "${val_type}"], file]
            }
            .set {ch_input_adapted}

        // Execute FASTQC (versions emitted via topic: versions)
        FASTQC(ch_input_adapted)

        // If val_skip_multiqc != true...
        if (!val_skip_multiqc) {
            
            // Update meta.id to be the project identifier
            FASTQC.out.zip 
                .map { meta, file ->
                    def updatedMeta = meta.clone()
                    updatedMeta.id = meta.project
                    return [updatedMeta, file]
            }.set {ch_fastqc_meta_updated}

            // Prepare input channel for MULTIQC
            // [[Glycine max, PRJNA720229], [/paht/file1.zip, /paht/file1.zip...] ]
            ch_fastqc_meta_updated
                .groupTuple(by:0, sort:true)
                .set {ch_fastqc_zip_by_project}

            // Execute MULTIQC
            MULTIQC(ch_fastqc_zip_by_project)

            // Save results in output channels
            multiqc_report = MULTIQC.out.report
            ch_versions    = ch_versions.mix(MULTIQC.out.versions.first())
        }

    emit:
        fastqc_zip     = FASTQC.out.zip       // channel: [[species:val(species), project:val(project)], path(.zip file)]
        fastqc_html    = FASTQC.out.html      // channel: [[species:val(species), project:val(project)], path(.html file)]
        multiqc_report = multiqc_report       // channel: [ multiqc_report.html ]
        versions       = ch_versions          // channel: [ versions.yml ]
}