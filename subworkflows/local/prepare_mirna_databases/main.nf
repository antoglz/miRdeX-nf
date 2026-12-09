/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Loaded from modules/local/
//

include { PREPARE_STABLE_DB   } from '../../../modules/local/prepare_stable_db'
include { DOWNLOAD_DB         } from '../../../modules/local/download_db'
include { SPLIT_DB_BY_SPECIES } from '../../../modules/local/split_db_by_species'
include { DNA_RNA_CONVERTER   } from '../../../modules/local/dna_rna_converter'
include { COLLAPSE_DB         } from '../../../modules/local/collapse_db'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { formatDbChannel } from '../utils_mirdex_pipeline/'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW PREPARE_MIRNA_DATABASES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PREPARE_MIRNA_DATABASES {
    take:
        species             // channel: val([species_name_1, species_name_2, ..., species_name_n])
        databases           // string: e.g. 'mirbase,pmiren,srnaanno'
        species_synonyms    // path: TSV file containing species synonyms

    main:

    // Get the list of databases to be used
    def db_list = databases.split(',').collect { it.trim() }
    
    // Find out which databases will be used.
    def use_mirbase  = db_list.contains('mirbase')
    def use_srnaanno = db_list.contains('srnaanno')
    def use_pmiren   = db_list.contains('pmiren')

    // Initialize database versions
    def db_versions = [:]

    // Use stable harmonized reference databases
    if (params.databases_mode == 'stable') {

        // Retrieve the selected stable database configuration
        def db_version_key = params.databases_set_version?.toString()
        def database_config = params.databases_stable?.get(db_version_key) ?: params.databases_stable?.get(params.databases_set_version)

        // Retrieve the original database versions
        db_versions = [
            mirbase : database_config.mirbase?.version ?: 'NA',
            srnaanno: database_config.srnaanno?.version ?: 'NA',
            pmiren  : database_config.pmiren?.version ?: 'NA'
        ]

        // Create channels for the stable reference databases
        ch_mirbase_mature_path   = Channel.fromPath(database_config.mirbase.mature, checkIfExists: true)
        ch_mirbase_hairpin_path  = Channel.fromPath(database_config.mirbase.hairpin, checkIfExists: true)
        ch_srnaanno_mature_path  = Channel.fromPath(database_config.srnaanno.mature, checkIfExists: true)
        ch_srnaanno_hairpin_path = Channel.fromPath(database_config.srnaanno.hairpin, checkIfExists: true)
        ch_pmiren_mature_path    = Channel.fromPath(database_config.pmiren.mature, checkIfExists: true)
        ch_pmiren_hairpin_path   = Channel.fromPath(database_config.pmiren.hairpin, checkIfExists: true)

        // Create channel with the species identifier mapping file
        ch_species_ids_path = Channel.fromPath(database_config.species_ids, checkIfExists: true)

        // Prepare stable reference databases
        PREPARE_STABLE_DB(
            species,
            use_mirbase,
            use_srnaanno,
            use_pmiren,
            ch_mirbase_mature_path,
            ch_mirbase_hairpin_path,
            ch_srnaanno_mature_path,
            ch_srnaanno_hairpin_path,
            ch_pmiren_mature_path,
            ch_pmiren_hairpin_path,
            ch_species_ids_path
        )
        
        // Get the output channels from the PREPARE_STABLE_DB process
        ch_mirbase = PREPARE_STABLE_DB.out.mirbase
        ch_srnaanno = PREPARE_STABLE_DB.out.srnaanno
        ch_pmiren = PREPARE_STABLE_DB.out.pmiren
        ch_species_ids = PREPARE_STABLE_DB.out.species_ids
    
    // Download and harmonize original reference databases
    } else {

        // Set the database versions to 'latest' for each database
        db_versions = [
            mirbase : 'latest',
            srnaanno: 'latest',
            pmiren  : 'latest'
        ]

        // Download the required databases
        DOWNLOAD_DB(
            species,
            use_mirbase,
            use_srnaanno,
            use_pmiren,
            species_synonyms
        )
        
        // Get the output channels from the DOWNLOAD_DB process
        ch_mirbase = DOWNLOAD_DB.out.mirbase
        ch_srnaanno = DOWNLOAD_DB.out.srnaanno
        ch_pmiren = DOWNLOAD_DB.out.pmiren
        ch_species_ids = DOWNLOAD_DB.out.species_ids
    }

    // Change the format of the db channels
    mirbase_formatted = formatDbChannel(ch_mirbase, 'mirbase')
    srnaanno_formatted = formatDbChannel(ch_srnaanno, 'srnaanno')
    pmiren_formatted = formatDbChannel(ch_pmiren, 'pmiren')

    // Combine the database channels in
    all_databases_ch = mirbase_formatted
            .concat(pmiren_formatted)
            .concat(srnaanno_formatted)

    // Get a list with the species ids
    ch_species_ids
        .splitCsv( header: true, sep: ',' )
        .map{ sps_row -> [sps_row.final_id,sps_row.species]}
        .set{ch_species_ids}
    
    // Convert RNA sequences to DNA
    DNA_RNA_CONVERTER(all_databases_ch, true)

    // Combine databases channel with species_ids channel
    ch_species_ids
        .combine(DNA_RNA_CONVERTER.out.file_conv)
        .map{ species_id, species_name, map, file_db ->
            [[id:"${species_id}_${map.id}", db_id:map.id, species_id: species_id, species: species_name], species_id, file_db]
        }.set{ch_species_ids_db}

    // Create a DB file for each species
    SPLIT_DB_BY_SPECIES(ch_species_ids_db)

    // Collapse the reference databases
    COLLAPSE_DB(SPLIT_DB_BY_SPECIES.out.species_db)

    // Combine the input files channel with the databases channel
    COLLAPSE_DB.out.coldb
        .map{ meta, file -> [meta.species, meta, file] }
        .groupTuple(by:0)
        .map { species_info ->
            // Get the required information from the channel element
            def species_n = species_info[0]
            def db_info = species_info[1]
            def paths = species_info[2]

            //Create a map object with the path of the databases
            def result = [:]
            db_info.eachWithIndex { db, i ->
                def db_name = db.db_id
                def path = paths[i]
                result[db_name] = path
            }
            return [species_id: db_info.species_id[0], species: species_n] + result
        }
        .set{ ch_databases }

    // Select the reference database according to its order of preference
    ch_databases
        .map { meta ->
            def matureFile = null
            def precursorFile = null

            def db = db_list.find { db ->
                def mature = meta["${db}_mature"]
                def precursor = meta["${db}_precursor"]
                if (!mature.getName().contains('EMPTY') && !precursor.getName().contains('EMPTY')) {
                    matureFile = mature
                    precursorFile = precursor
                    return true
                }
                return false
            }

            if (!db) {
                db = 'NULL'
                matureFile = 'NULL'
                precursorFile = 'NULL'
            }

            def result = meta.findAll { key, _value -> 
                key != 'pmiren_mature' &&
                key != 'srnaanno_mature' &&
                key != 'srnaanno_precursor' &&
                key != 'mirbase_precursor' &&
                key != 'pmiren_precursor' &&
                key != 'mirbase_mature'
            }

            // Add database provenance information
            result['databases_mode'] = params.databases_mode
            result['databases_set_version'] = params.databases_mode == 'stable' ? params.databases_set_version : 'latest'
            result['database'] = db
            result['database_version'] = db_versions[db] ?: 'NA'

            // Add selected database files
            result['mature'] = matureFile
            result['precursor'] = precursorFile

            return result
        }
        .filter { meta -> meta.database != 'NULL' }
        .set { ch_selected_database }

    emit:
        dbs = ch_selected_database  // channel: [ id:val(str), db_id:val(str), species_id:val(str), species:val(str), databases_mode:val(str), databases_set_version:val(str), database:val(str), database_version:val(str), mature:path(File), precursor:path(File) ]
}