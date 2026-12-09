#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        IMPORT MODULES - PROCESSES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { efetch_to_tsv                 } from './modules/efetch_to_tsv.nf'
include { get_taxonomy_info             } from './modules/get_taxonomy_info.nf'
include { download_assemblies           } from './modules/download_assemblies.nf'
include { fetch_genbank_records         } from './modules/fetch_genbank_records.nf'
include { rename_gbff_files             } from './modules/rename_gbff_files.nf'
include { rename_genbank_files          } from './modules/rename_genbank_files.nf'
include { merge_genome_directories      } from './modules/merge_genome_directories.nf'
include { extract_proteomes             } from './modules/extract_proteomes.nf'
include { download_cogs                 } from './modules/download_cogs.nf'
include { hmm_build_cogs                } from './modules/hmm_build_cogs.nf'
include { hmm_search                    } from './modules/hmm_search.nf'
include { map_ids_to_locustag_by_genome  } from './modules/map_ids_to_locustag_by_genome.nf'
include { merge_mappings                } from './modules/merge_mappings.nf'
include { merge_dedup_audit             } from './modules/merge_dedup_audit.nf'
include { build_dataframe               } from './modules/build_dataframe.nf'
include { generate_synteny_data         } from './modules/generate_synteny_data.nf'
include { generate_synteny_centered_on_fasta } from './modules/generate_synteny_centered_on_fasta.nf'
include { generate_itol_files           } from './modules/generate_itol_files.nf'
include { reformat_fasta_headers        } from './modules/reformat_fasta_headers.nf'
include { taxonomy_itol_files           } from './modules/taxonomy_itol_files.nf'
include { make_tree                     } from './modules/make_tree.nf'
include { generate_report               } from './modules/generate_report.nf'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        RUN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {
    // Fail fast on unknown CLI parameters to catch typos.
    def allowedParams = [
        'help',
        'inputFASTA',
        'cogs',
        'custom_hmm_profiles',
        'query_profile',
        'gene_order',
        'color_by_group',
        'no_taxonomy',
        'only_fasta',
        'no_report',
        'report_modules',
        'window',
        'base_name',
        'evalue',
        'run_id',
        'outdir'
    ] as Set
    def unknownParams = params.keySet().findAll { key -> !(key in allowedParams) }.sort()
    if (unknownParams) {
        def unknownFlags = unknownParams.collect { key -> "--${key}" }.join(', ')
        def allowedFlags = allowedParams.toList().sort().collect { key -> "--${key}" }.join(', ')
        error "Unknown parameter(s): ${unknownFlags}. Allowed parameters are: ${allowedFlags}"
    }

    // Create a command.txt with workflow.commandline in the output directory for reproducibility
    // Redact any potential secret that may land on the command line.
    def runDir = file(params.outdir ?: "results/run_${params.run_id}")
    runDir.mkdirs()
    def sanitizedCommandLine = workflow.commandLine.replaceAll(/--\S*api[\-_]?key\s+\S+/, '<redacted>')
    file("${params.outdir}/run_command.txt").text = sanitizedCommandLine + '\n'

    // Define colors for the messages
    def RED     = "\u001B[31m"
    def BLUE    = "\u001B[34m"
    def YELLOW  = "\u001B[33m"
    def RESET   = "\u001B[0m"

    // Print help message if --help is provided
    if (params.help) {
        log.info """
        ${BLUE}SynteniToL Nextflow Pipeline${RESET}
        
        Usage: nextflow run main.nf --inputFASTA <input_fasta_file> --cogs <cog_list> [options]

        ${YELLOW}IMPORTANT:${RESET} the first COG in --cogs is used as reference for synteny plots (override with --query_profile).
        Use --only_fasta to skip the synteny/profiling analysis and just generate formatted_headers.fasta and the tree.

        Options:
        --inputFASTA       Input FASTA file with sequences from blastp results (mandatory)
        --only_fasta       Only generate formatted_headers.fasta (and the tree); skip synteny analysis, HMM profiling, taxonomy and the final report. --cogs is not required in this mode. Other analysis parameters are ignored (warning printed)
        --cogs             Comma-separated list of COGs (e.g., COG1152,COG1795) (mandatory unless --only_fasta)
        --custom_hmm_profiles Optional comma-separated list of custom HMM profile paths (each path and profile name must be unique)
        --query_profile    Optional profile label to use as reference for inputFASTA (must exist in COGs/custom profiles)
        --gene_order       Optional comma-separated list defining the column order of itol_profiling.txt. Genes must exist in --cogs/--custom_hmm_profiles; missing genes are appended in CLI order (warning printed)
        --color_by_group   Optional parameter to color by group in iTOL files. (e.g. COG1229-COG1029,COG2218,COG2037 COG1229 and COG1029 will be in the same color) 
        --no_taxonomy      Skip NCBI taxonomy lookup and taxonomic iTOL files (domain/phylum/class); the final report is also skipped
        --no_report        Skip the final HTML/TXT report
        --report_modules   Optional TSV file with user-defined module definitions for the final report
        --window           Genomic context window in bp on each side of the reference gene (default: 30000, minimum: 5000)
        --evalue           E-value threshold used in search/filtering steps (default: 1e-10)
        --outdir           Output directory (default: results/run_<timestamp>)
        --help             Show this help message and exit

        NCBI API key (optional but recommended to increase rate limits):
        Set the NCBI_API_KEY secret or environment variable before running, e.g.:
            nextflow secrets set NCBI_API_KEY <your_key>
        or:
            export NCBI_API_KEY=<your_key>
        The key is never passed via the command line to avoid leaking it into reports or logs.
        """
        exit 0
    }


    /////////////////////////////////////////////////////////////
    /*                 Validate parameters                     */
    /////////////////////////////////////////////////////////////

    // Validate mandatory parameters
    if (!params.inputFASTA)   {error "Missing --inputFASTA. Use --help for usage."}
    def inputFile = file(params.inputFASTA)
    if (!inputFile.exists()) {
        error "The input file ${params.inputFASTA} doesn't exist."
    }

    // The NCBI API key is optional: warn (do not fail) when it is not configured.
    // It can be provided as a Nextflow secret or as an environment variable.
    def ncbiApiKeyConfigured = (System.getenv('NCBI_API_KEY') ?: '') != ''
    try { ncbiApiKeyConfigured = ncbiApiKeyConfigured || (secrets.NCBI_API_KEY ?: '') != '' } catch (Exception e) { /* secret store not available */ }
    if (!ncbiApiKeyConfigured) {log.warn "${YELLOW}Warning: No NCBI API key found. You may encounter rate limits when fetching data from NCBI. Provide it with 'nextflow secrets set NCBI_API_KEY <key>' or by exporting the NCBI_API_KEY environment variable.${RESET}"}

    // Get the name of the input file without the extension for the tree name file.
    def base_name = java.nio.file.Paths.get(params.inputFASTA.toString()).fileName.toString().replaceFirst(/\.[^.]+$/, '')

    // Define evalue parameter channel
    def evalue = channel.value(params.evalue)

    // Validate --window: bp of genomic context on each side of the reference
    // gene. Must be a positive integer with a meaningful minimum.
    def windowVal = (params.window?.toString() ==~ /\d+/) ? params.window.toString().toInteger() : null
    if (windowVal == null || windowVal < 5000) {
        error "${RED}Invalid --window '${params.window}'. It must be an integer number of base pairs >= 5000 (default: 30000).${RESET}"
    }

    // Optional module definitions for the final report. Validate the path only
    // when the report will actually run; in modes that skip the report this
    // parameter is ignored (and reported as such for --only_fasta).
    if (!params.only_fasta && !params.no_taxonomy && !params.no_report && params.report_modules) {
        def reportModulesFile = file(params.report_modules)
        if (!reportModulesFile.exists()) {
            error "${RED}The --report_modules file ${params.report_modules} doesn't exist.${RESET}"
        }
    }

    // Variables shared with the rest of the workflow (filled in the else
    // branch below). In --only_fasta mode they stay empty because the analysis
    // they drive (HMM search, synteny, iTOL files, taxonomy) is skipped.
    def cogs_list = []
    def custom_profile_tuples = []
    def custom_profile_names = []
    def gene_order_list = []
    def all_gene_labels = []

    if (params.only_fasta) {
        def ignored_params = ['cogs','custom_hmm_profiles','query_profile','gene_order','color_by_group','no_taxonomy','report_modules']
            .findAll { key -> params[key] }
        if (ignored_params) {
            log.warn "${YELLOW}Warning: --${ignored_params.join(' --')} is ignored in --only_fasta mode. Only formatted_headers.fasta and the tree will be generated.${RESET}"
        }
    } else {
        // Parse and validate COG list safely (params.cogs may be null/empty)
        cogs_list = (params.cogs ?: '')
            .tokenize(',')
            .collect { v -> v.trim() }
            .findAll { v -> v }
        if (cogs_list.isEmpty()) { error "Missing --cogs. Use --help for usage." }

        // Optional custom HMM profiles provided by user (comma-separated paths)
        def custom_profiles_list = (params.custom_hmm_profiles ?: '')
            .tokenize(',')
            .collect { v -> v.trim() }
            .findAll { v -> v }
        def duplicate_custom_paths = custom_profiles_list
            .countBy { profilePath -> profilePath }
            .findAll { profilePath, count -> count > 1 }
            .collect { profilePath, count -> "${profilePath} (×${count})" }
        if (duplicate_custom_paths) {
            error "${RED}Duplicate paths in --custom_hmm_profiles: ${duplicate_custom_paths.join(', ')}. Each profile path must appear only once.${RESET}"
        }

        custom_profile_tuples = custom_profiles_list.collect { profilePath ->
            def profileFile = file(profilePath)
            if (!profileFile.exists()) {
                error "Custom HMM profile not found: ${profilePath}"
            }
            def profileName = java.nio.file.Paths.get(profilePath).fileName.toString().replaceFirst(/\.hmm$/, '').replaceFirst(/^profile_/, '')
            [profileName, profileFile]
        }
        custom_profile_names = custom_profile_tuples.collect { entry -> entry[0] }

        def duplicate_custom_names = custom_profile_names
            .countBy { profileName -> profileName }
            .findAll { _profileName, count -> count > 1 }
            .collect { profileName, count -> "${profileName} (×${count})" }
        if (duplicate_custom_names) {
            error "${RED}Duplicate custom profile names in --custom_hmm_profiles: ${duplicate_custom_names.join(', ')}. Profile names are derived from filenames (without .hmm and optional profile_ prefix); each must be unique.${RESET}"
        }

        // Check the cogs in the list of cogs. If one COG is other thing that COGXXXX, with XXXX from 0001 to 5950, exit with error. Print the error in red.
        def cog_pattern = ~/^COG(0[0-9]{3}|[1-5][0-9]{3}|5950)$/
        def invalid_cogs = cogs_list.findAll { cog -> !(cog ==~ cog_pattern) }
        if (invalid_cogs) {
            error "${RED}Invalid COG identifiers found: ${invalid_cogs.join(', ')}. COGs should be in the format COGXXXX, where XXXX is a number from 0001 to 5950.${RESET}"
        }

        def duplicate_cogs = cogs_list
            .countBy { cog -> cog }
            .findAll { cog, count -> count > 1 }
            .collect { cog, count -> "${cog} (×${count})" }
        if (duplicate_cogs) {
            error "${RED}Duplicate COG identifiers in --cogs: ${duplicate_cogs.join(', ')}. Each COG must appear only once.${RESET}"
        }

        // All gene labels requested via --cogs and --custom_hmm_profiles, in CLI order.
        all_gene_labels = cogs_list + custom_profile_names

        // Optional --gene_order: defines the column order of itol_profiling.txt.
        // Every gene must exist in --cogs/--custom_hmm_profiles; genes missing from
        // the list are appended at the end in CLI order (warning only, run continues).
        gene_order_list = (params.gene_order ?: '')
            .tokenize(',')
            .collect { v -> v.trim() }
            .findAll { v -> v }
        if (gene_order_list) {
            def duplicate_gene_order = gene_order_list
                .countBy { gene -> gene }
                .findAll { gene, count -> count > 1 }
                .collect { gene, count -> "${gene} (×${count})" }
            if (duplicate_gene_order) {
                error "${RED}Duplicate identifiers in --gene_order: ${duplicate_gene_order.join(', ')}. Each gene must appear only once.${RESET}"
            }

            def unknown_gene_order = gene_order_list.findAll { gene -> !(gene in all_gene_labels) }
            if (unknown_gene_order) {
                error "${RED}Invalid identifiers in --gene_order: ${unknown_gene_order.join(', ')}. Genes must be present in --cogs or --custom_hmm_profiles.${RESET}"
            }

            def missing_in_gene_order = all_gene_labels.findAll { gene -> !(gene in gene_order_list) }.unique()
            if (missing_in_gene_order) {
                log.warn "${YELLOW}Warning: the following genes from --cogs/--custom_hmm_profiles are missing in --gene_order: ${missing_in_gene_order.join(', ')}. They will be appended at the end of itol_profiling.txt in CLI order.${RESET}"
            }
        }
    }


    /////////////////////////////////////////////////////////////
    /*               Channels for processes                    */
    /////////////////////////////////////////////////////////////    

    // Create channel and call processes with channels
    fasta_ch                            = channel.fromPath(params.inputFASTA)
    efetch_script_ch                    = channel.fromPath('bin/efetch_to_tsv.py')
    get_taxonomy_info_script_ch         = channel.fromPath('bin/get_taxonomy_info.py')
    rename_gbff_script_ch               = channel.fromPath('bin/rename_gbff.py')
    gbff2prot_script_ch                 = channel.fromPath('bin/gbff2prot.py')
    ids_locustag_mapping_by_genome_script_ch = channel.fromPath('bin/ids_locustag_mapping_by_genome.py')
    map_genes_to_tsv_script_ch          = channel.fromPath('bin/map_genes_to_tsv.py')
    createFiles2Synteny_script_ch       = channel.fromPath('bin/createFiles2Synteny.py')
    createFiles2Synteny_centered_on_fasta_script_ch = channel.fromPath('bin/createFiles2Synteny_centered_on_fasta.py')
    syntenyTaxOrg_script_ch             = channel.fromPath('bin/syntenyTaxOrg.py')
    new_formatHeaders_script_ch         = channel.fromPath('bin/new_formatHeaders_inputFASTA.py')
    _rename_no_assemblies_script_ch      = channel.fromPath('bin/rename_no_assemblies.py')
    taxonomy_itol_files_script_ch       = channel.fromPath('bin/taxonomy_itol_files.py')
    report_script_ch                    = channel.fromPath('bin/report.py')
    operon_script_ch                    = channel.fromPath('bin/operon_intergenic_distance.py')
    color_palettes_script_ch            = channel.fromPath('bin/color_palettes.py')


    /////////////////////////////////////////////////////////////
    /*                      Run processes                      */
    ///////////////////////////////////////////////////////////// 

    efetch_results                      = efetch_to_tsv(
                                            fasta_ch,
                                            efetch_script_ch
                                            )

    if (!params.no_taxonomy && !params.only_fasta) {
        taxonomy_info_results           = get_taxonomy_info(
                                            efetch_results.all_accessions,
                                            get_taxonomy_info_script_ch
                                        )
    } else if (!params.only_fasta) {
        log.info "${YELLOW}Skipping taxonomy steps (get_taxonomy_info, taxonomy_itol_files) due to --no_taxonomy${RESET}"
    }

    // Download assemblies to download in batches of 20 genomes to not overload NCBI servers
    efetch_results.assemblies_to_download
        .ifEmpty { error "Assemblies file not found." }
        .splitText()
        .map { v -> v.trim() }
        .filter { v -> v.trim() }
        .toSortedList()
        .flatten()
        .collate(20)
        .set { accession_batches }

    download_assemblies_results     = download_assemblies(accession_batches)

    /*
    no_assembly_ids                 = efetch_results.no_assembly_list
                                        .splitText()
                                        .map { v -> v.trim() }
                                        .filter { v -> v }

    no_assemblies_files             = fetch_genbank_records(no_assembly_ids)
    separate_no_assemblies_files    = no_assemblies_files.flatten()

    

    rename_no_assemblies_result     = rename_genbank_files(
                                        separate_no_assemblies_files
                                            .combine(efetch_results.protein_to_organism_map)
                                            .combine(rename_no_assemblies_script_ch)
                                    )
    
    // If there are no "no_assembly" genomes, provide an explicit empty directory placeholder as a *path value* (not a channel)
    rename_no_assemblies_or_empty   = rename_no_assemblies_result.ifEmpty { file('empty_no_assemblies') }
    */
    rename_no_assemblies_or_empty = file('empty_no_assemblies')
    
    rename_gbff_results            = rename_gbff_files(
                                    download_assemblies_results
                                        .combine(efetch_results.protein_to_organism_map)
                                        .combine(rename_gbff_script_ch)
                                )
    // The process returns the 'genomes' dir and the audit of the genomes that
    // were deduplicated (several proteins of interest can point to the same
    // assembly, so the genome is copied only once).
    genomes_dir                 = rename_gbff_results.map { result -> result[0] }
    genomes_dedup_audit_files   = rename_gbff_results.map { result -> result[1] }

    

    all_genomes_dir             = merge_genome_directories(
                                    genomes_dir.collect(),              // val genomes_dirs (list of work/.../genomes paths)
                                    rename_no_assemblies_or_empty.collect()       // val genomes_no_assemblies_dir
                                )

    // Report of the deduplicated genomes (one row per assembly).
    _genomes_dedup_audit         = merge_dedup_audit(
                                    genomes_dedup_audit_files.collect()
                                )

    formatted_fasta_ch          = reformat_fasta_headers(
                                    fasta_ch
                                        .combine(all_genomes_dir)
                                        .combine(new_formatHeaders_script_ch)
                                )

    if (params.only_fasta) {
        log.info "${YELLOW}--only_fasta: skipping HMM search, synteny analysis, iTOL files and taxonomic profiling. Only formatted_headers.fasta (and the tree) will be generated.${RESET}"
    } else {
        proteomes_dir               = extract_proteomes(all_genomes_dir.combine(gbff2prot_script_ch))

    
    cogs_ch                     = channel.fromList(cogs_list)
    download_cogs_results       = download_cogs(cogs_ch)
    cog_files_ch                = download_cogs_results.cog_file
    cog_profiles                = hmm_build_cogs(cog_files_ch).profile_file
    custom_profiles_ch          = custom_profile_tuples ? channel.fromList(custom_profile_tuples) : channel.empty()
    all_profiles_ch             = cog_profiles.mix(custom_profiles_ch)
    hmm_search_results          = hmm_search(
                                    all_profiles_ch
                                        .combine(proteomes_dir)
                                        .combine(evalue)).hmm_result_file
    separate_hmm_results        = hmm_search_results.flatMap { cog, files -> files.collect { f -> [cog, f] } }

    
    // Reagrupar por genoma: [genoma, [cogs], [result_files]] para parsear cada
    // .gbff una sola vez (en vez de una vez por perfil).
    results_by_genome           = separate_hmm_results
                                    .map { cog, f ->
                                        def gen = f.name.substring(0, f.name.length() - ("_" + cog + ".result").length())
                                        [ gen, cog, f ]
                                    }
                                    .groupTuple(by: 0, size: all_gene_labels.size(), remainder: true)

    mapping_hmm_results         = map_ids_to_locustag_by_genome(
                                    results_by_genome
                                        .combine(all_genomes_dir)
                                        .combine(ids_locustag_mapping_by_genome_script_ch)
                                        .combine(evalue)).mapped_file
    mapping_files               = mapping_hmm_results
                                    .map { _genoma, files -> files }
                                    .flatten()
    mapping_batches             = mapping_files.collate(1000)
    partial_mapped              = merge_mappings(mapping_batches)
    final_mapped                = partial_mapped.collectFile(name: 'all_mappings.map', newLine: true)
    hmm_results_files_ch        = separate_hmm_results.map { _cog, f -> f }.collect()
    map_df                      = build_dataframe(
                                    final_mapped,
                                    all_genomes_dir,
                                    hmm_results_files_ch,
                                    map_genes_to_tsv_script_ch
                                ).dataframe_tsv


    def query_profile = params.query_profile?.toString()?.trim()
    if (query_profile) {
        if (!(query_profile in all_gene_labels)) {
            error "Invalid --query_profile '${query_profile}'. It must match one of: ${all_gene_labels.join(', ')}"
        }
    } else {
        query_profile = cogs_list[0]
    }
    ordered_gene_labels         = [query_profile] + all_gene_labels.findAll { gene -> gene != query_profile }
    cogs_csv                    = ordered_gene_labels.join(',')
    binary_gene_labels          = gene_order_list ? gene_order_list + all_gene_labels.findAll { gene -> !(gene in gene_order_list) } : ordered_gene_labels
    binary_genes_csv            = binary_gene_labels.join(',')
    color_group_opt             = params.color_by_group ?: ""
    synteny_results             = generate_synteny_data(
                                    channel.value(cogs_csv)
                                        .combine(all_genomes_dir)
                                        .combine(map_df)
                                        .combine(createFiles2Synteny_script_ch)
                                        .combine(efetch_results.protein_to_organism_map)
                                        .combine(evalue))

    // Use the same ordered gene list as the iTOL profiling file so that the
    // per-gene colours (assigned by list position) match across datasets.
    synteny_results_centered_on_fasta = generate_synteny_centered_on_fasta(
                                    channel.value(binary_genes_csv)
                                        .combine(all_genomes_dir)
                                        .combine(map_df)
                                        .combine(createFiles2Synteny_centered_on_fasta_script_ch)
                                        .combine(evalue)
                                        .combine(fasta_ch)
                                        .combine(channel.value(color_group_opt)))


    synteny_context_data        = synteny_results.synteny_contexts
    df_complete_ch              = synteny_results.df_complete
    best_goi_tsv_ch             = synteny_results.best_goi_tsv
    binary_presence_ch          = synteny_results.binary_presence

    // Warn in the terminal about requested profiles (COGs/custom HMMs) with no
    // hits in any organism (all negative results). The process continues; the
    // affected profiles are skipped in the downstream analysis.
    synteny_results.missing_profiles.view { f ->
        f.readLines().findAll { it.trim() }.each { profile ->
            log.warn "Requested profile ${profile} has no hits (all negative results) in any organism. It will be skipped."
        }
    }


    // Build iTOL files
    _itol_outputs                = generate_itol_files(
                                    channel.value(binary_genes_csv)
                                        .combine(channel.value(query_profile))
                                        .combine(channel.value(color_group_opt))
                                        .combine(synteny_context_data)
                                        .combine(binary_presence_ch)
                                        .combine(best_goi_tsv_ch)
                                        .combine(syntenyTaxOrg_script_ch)
                            )

    if (!params.no_taxonomy) {
        _taxonomy_itol_files_results = taxonomy_itol_files(
                                        taxonomy_info_results.taxonomy_tsv
                                            .combine(df_complete_ch)
                                            .combine(formatted_fasta_ch)
                                            .combine(taxonomy_itol_files_script_ch)
                                    )
    }
    }

    _maketree_results            = make_tree(formatted_fasta_ch, base_name)

    // Final HTML/TXT report. It is generated by default, but only when the
    // taxonomy and synteny analysis ran: --only_fasta and --no_taxonomy leave
    // too little information for a useful report. Report failures are handled
    // inside the process (warning + exit 0) so they never fail the pipeline.
    if (!params.only_fasta && !params.no_taxonomy && !params.no_report) {
        run_command_ch = channel.fromPath("${params.outdir}/run_command.txt")
        synteny_log_ch = _itol_outputs.synteny_log
            .map { logFile -> [ logFile ] }
            .ifEmpty { [] }
        report_modules_ch = params.report_modules
            ? channel.fromPath(params.report_modules).map { modulesFile -> [ modulesFile ] }
            : channel.of([])

        _report_results = generate_report(
            report_script_ch,
            operon_script_ch,
            color_palettes_script_ch,
            _itol_outputs.itol_binary,
            run_command_ch,
            synteny_log_ch,
            df_complete_ch,
            taxonomy_info_results.taxonomy_tsv,
            map_df,
            _maketree_results.tree_nwk,
            report_modules_ch
        )

        _report_results.report_status.view { statusFile ->
            if (statusFile.text.trim().startsWith('FAILED')) {
                log.warn "${YELLOW}Warning: report generation failed; see ${params.outdir}/syntenitol_report.log. The pipeline will continue.${RESET}"
            }
        }
    } else if (params.only_fasta) {
        log.info "${YELLOW}Skipping final report: --only_fasta mode does not contain enough data for a report.${RESET}"
    } else if (params.no_taxonomy) {
        if (params.report_modules) {
            log.warn "${YELLOW}Warning: --report_modules is ignored because the final report is skipped by --no_taxonomy.${RESET}"
        }
        log.info "${YELLOW}Skipping final report: --no_taxonomy mode does not contain enough data for a report.${RESET}"
    } else {
        if (params.report_modules) {
            log.warn "${YELLOW}Warning: --report_modules is ignored because the final report is skipped by --no_report.${RESET}"
        }
        log.info "${YELLOW}Skipping final report due to --no_report.${RESET}"
    }
}
