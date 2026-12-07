process PREPARE_STABLE_DB {

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f9/f9bfad58c74343625d23685a5ea7006c3c154eec7ad85584b8474d7bd8ec956c/data' :
        'community.wave.seqera.io/library/gzip:1.14--19aaa2c84c85ddbc' }"

    input:
    val species
    val mirbase
    val srnaanno
    val pmiren
    path mirbase_mature
    path mirbase_hairpin
    path srnaanno_mature
    path srnaanno_hairpin
    path pmiren_mature
    path pmiren_hairpin
    path species_ids_db

    output:
    path "species_ids.csv"                                                                                  , emit: species_ids
    path "all_species_ids.csv"                                                                              , emit: all_species_ids
    tuple path("01-Mod_databases/miRBase/*_mature.fa")  , path("01-Mod_databases/miRBase/*_hairpin.fa")     , emit: mirbase
    tuple path("01-Mod_databases/sRNAanno/*_mature.fa") , path("01-Mod_databases/sRNAanno/*_hairpin.fa")    , emit: srnaanno
    tuple path("01-Mod_databases/PmiREN/*_mature.fa")   , path("01-Mod_databases/PmiREN/*_hairpin.fa")      , emit: pmiren

    script:
    """

    #####################################################
    # 1. CREATE OUTPUT DIRECTORIES
    #####################################################

    mkdir -p 01-Mod_databases/miRBase/
    mkdir -p 01-Mod_databases/sRNAanno/
    mkdir -p 01-Mod_databases/PmiREN/


    #####################################################
    # 2. PREPARE miRBASE
    #####################################################

    if [ "${mirbase}" = true ]; then
        gzip -cd "${mirbase_mature}" > 01-Mod_databases/miRBase/mirbase_mature.fa
        gzip -cd "${mirbase_hairpin}" > 01-Mod_databases/miRBase/mirbase_hairpin.fa
    else
        touch 01-Mod_databases/miRBase/EMPTY_mirbase_mature.fa
        touch 01-Mod_databases/miRBase/EMPTY_mirbase_hairpin.fa
    fi


    #####################################################
    # 3. PREPARE sRNAanno
    #####################################################

    if [ "${srnaanno}" = true ]; then
        gzip -cd "${srnaanno_mature}" > 01-Mod_databases/sRNAanno/srnaanno_mature.fa
        gzip -cd "${srnaanno_hairpin}" > 01-Mod_databases/sRNAanno/srnaanno_hairpin.fa
    else
        touch 01-Mod_databases/sRNAanno/EMPTY_srnaanno_mature.fa
        touch 01-Mod_databases/sRNAanno/EMPTY_srnaanno_hairpin.fa
    fi


    #####################################################
    # 4. PREPARE PmiREN
    #####################################################

    if [ "${pmiren}" = true ]; then
        gzip -cd "${pmiren_mature}" > 01-Mod_databases/PmiREN/pmiren_mature.fa
        gzip -cd "${pmiren_hairpin}" > 01-Mod_databases/PmiREN/pmiren_hairpin.fa
    else
        touch 01-Mod_databases/PmiREN/EMPTY_pmiren_mature.fa
        touch 01-Mod_databases/PmiREN/EMPTY_pmiren_hairpin.fa
    fi


    #####################################################
    # 5. PREPARE SPECIES IDENTIFIER MAPPING
    #####################################################

    # Create the output species_ids.csv file
    echo "species,mirbase,pmiren,srnaanno,final_id" > species_ids.csv

    # Create the output all_species_ids.csv file
    echo "species,mirbase,pmiren,srnaanno,final_id" > all_species_ids.csv


    #####################################################
    # 5.1. GENERATE species_ids.csv
    #####################################################

    # Extract the requested species
    input_species_pre=\$(echo "${species}" | tr -d '[]')
    IFS=',' read -ra input_species_array <<< "\$input_species_pre"

    # Select the requested species and update unused database identifiers
    for species_name in "\${input_species_array[@]}"; do

        # Remove leading and trailing spaces
        species_name=\$(echo "\$species_name" | sed 's/^[[:space:]]*//; s/[[:space:]]*\$//')

        # Retrieve the corresponding species identifiers
        row=\$(awk -F',' -v species="\$species_name" '\$1 == species {print; exit}' "${species_ids_db}")

        # Check whether the requested species exists in the stable mapping
        if [ -z "\$row" ]; then
            echo "ERROR: Species not found in the stable database mapping: \$species_name" >&2
            exit 1
        fi

        # Extract the database-specific identifiers
        IFS=',' read -r species_name id_mirbase id_pmiren id_srnaanno final_id <<< "\$row"

        # Replace identifiers of unused databases with NULL
        [ "${mirbase}" != true ] && id_mirbase=NULL
        [ "${pmiren}" != true ] && id_pmiren=NULL
        [ "${srnaanno}" != true ] && id_srnaanno=NULL

        # Write the final species identifier row
        echo "\${species_name},\${id_mirbase},\${id_pmiren},\${id_srnaanno},\${final_id}" >> species_ids.csv

    done


    #####################################################
    # 5.2. GENERATE all_species_ids.csv
    #####################################################

    # Read all species from the original mapping
    while IFS=',' read -r species_name id_mirbase id_pmiren id_srnaanno final_id; do

        # Determine whether the species is present in any selected database
        keep_species=false

        if [ "${mirbase}" = true ] && [ -n "\$id_mirbase" ] && [ "\$id_mirbase" != "NULL" ]; then
            keep_species=true
        fi

        if [ "${pmiren}" = true ] && [ -n "\$id_pmiren" ] && [ "\$id_pmiren" != "NULL" ]; then
            keep_species=true
        fi

        if [ "${srnaanno}" = true ] && [ -n "\$id_srnaanno" ] && [ "\$id_srnaanno" != "NULL" ]; then
            keep_species=true
        fi

        # Skip species not present in any selected database
        [ "\$keep_species" = false ] && continue

        # Replace identifiers of unused databases with NULL
        [ "${mirbase}" != true ] && id_mirbase=NULL
        [ "${pmiren}" != true ] && id_pmiren=NULL
        [ "${srnaanno}" != true ] && id_srnaanno=NULL

        # Write the final species identifier row
        echo "\${species_name},\${id_mirbase},\${id_pmiren},\${id_srnaanno},\${final_id}" >> all_species_ids.csv

    done < <(tail -n +2 "${species_ids_db}")

    """


    stub:
    """

    #####################################################
    # 1. CREATE OUTPUT DIRECTORIES
    #####################################################

    mkdir -p 01-Mod_databases/miRBase/
    mkdir -p 01-Mod_databases/sRNAanno/
    mkdir -p 01-Mod_databases/PmiREN/


    #####################################################
    # 2. PREPARE miRBASE
    #####################################################

    if [ "${mirbase}" = true ]; then
        touch 01-Mod_databases/miRBase/mirbase_mature.fa
        touch 01-Mod_databases/miRBase/mirbase_hairpin.fa
    else
        touch 01-Mod_databases/miRBase/EMPTY_mirbase_mature.fa
        touch 01-Mod_databases/miRBase/EMPTY_mirbase_hairpin.fa
    fi


    #####################################################
    # 3. PREPARE sRNAanno
    #####################################################

    if [ "${srnaanno}" = true ]; then
        touch 01-Mod_databases/sRNAanno/srnaanno_mature.fa
        touch 01-Mod_databases/sRNAanno/srnaanno_hairpin.fa
    else
        touch 01-Mod_databases/sRNAanno/EMPTY_srnaanno_mature.fa
        touch 01-Mod_databases/sRNAanno/EMPTY_srnaanno_hairpin.fa
    fi


    #####################################################
    # 4. PREPARE PmiREN
    #####################################################

    if [ "${pmiren}" = true ]; then
        touch 01-Mod_databases/PmiREN/pmiren_mature.fa
        touch 01-Mod_databases/PmiREN/pmiren_hairpin.fa
    else
        touch 01-Mod_databases/PmiREN/EMPTY_pmiren_mature.fa
        touch 01-Mod_databases/PmiREN/EMPTY_pmiren_hairpin.fa
    fi


    #####################################################
    # 5. PREPARE SPECIES IDENTIFIER MAPPING
    #####################################################

    # Create the output species_ids.csv file
    echo "species,mirbase,pmiren,srnaanno,final_id" > species_ids.csv

    # Create the output all_species_ids.csv file
    echo "species,mirbase,pmiren,srnaanno,final_id" > all_species_ids.csv


    #####################################################
    # 5.1. GENERATE species_ids.csv
    #####################################################

    # Extract the requested species
    input_species_pre=\$(echo "${species}" | tr -d '[]')
    IFS=',' read -ra input_species_array <<< "\$input_species_pre"

    # Select the requested species and update unused database identifiers
    for species_name in "\${input_species_array[@]}"; do

        # Remove leading and trailing spaces
        species_name=\$(echo "\$species_name" | sed 's/^[[:space:]]*//; s/[[:space:]]*\$//')

        # Retrieve the corresponding species identifiers
        row=\$(awk -F',' -v species="\$species_name" '\$1 == species {print; exit}' "${species_ids_db}")

        # Check whether the requested species exists in the stable database mapping
        if [ -z "\$row" ]; then
            echo "ERROR: Species not found in the stable database mapping: \$species_name" >&2
            exit 1
        fi

        # Extract the database-specific identifiers
        IFS=',' read -r species_name id_mirbase id_pmiren id_srnaanno final_id <<< "\$row"

        # Replace identifiers of unused databases with NULL
        [ "${mirbase}" != true ] && id_mirbase=NULL
        [ "${pmiren}" != true ] && id_pmiren=NULL
        [ "${srnaanno}" != true ] && id_srnaanno=NULL

        # Write the final species identifier row
        echo "\${species_name},\${id_mirbase},\${id_pmiren},\${id_srnaanno},\${final_id}" >> species_ids.csv

    done


    #####################################################
    # 5.2. GENERATE all_species_ids.csv
    #####################################################

    # Read all species from the original mapping
    while IFS=',' read -r species_name id_mirbase id_pmiren id_srnaanno final_id; do

        # Determine whether the species is present in any selected database
        keep_species=false

        if [ "${mirbase}" = true ] && [ -n "\$id_mirbase" ] && [ "\$id_mirbase" != "NULL" ]; then
            keep_species=true
        fi

        if [ "${pmiren}" = true ] && [ -n "\$id_pmiren" ] && [ "\$id_pmiren" != "NULL" ]; then
            keep_species=true
        fi

        if [ "${srnaanno}" = true ] && [ -n "\$id_srnaanno" ] && [ "\$id_srnaanno" != "NULL" ]; then
            keep_species=true
        fi

        # Skip species not present in any selected database
        [ "\$keep_species" = false ] && continue

        # Replace identifiers of unused databases with NULL
        [ "${mirbase}" != true ] && id_mirbase=NULL
        [ "${pmiren}" != true ] && id_pmiren=NULL
        [ "${srnaanno}" != true ] && id_srnaanno=NULL

        # Write the final species identifier row
        echo "\${species_name},\${id_mirbase},\${id_pmiren},\${id_srnaanno},\${final_id}" >> all_species_ids.csv

    done < <(tail -n +2 "${species_ids_db}")

    """

}