process generate_itol_files {
    publishDir params.outdir, mode: 'copy'
	input:
		tuple val(cogs_csv), val(reference_gene), val(color_by_group), path(genomic_context_file), path(organism_genes_tsv), path(best_goi_tsv), path(syntenyTaxOrg_script)
    output:
        path "itol_synteny_conserved.txt", emit: itol_synteny
        path "itol_profiling.txt", emit: itol_binary
        path "synteny.log", optional: true, emit: synteny_log

    script:
    """
    extra=""
    if [ -n "${color_by_group}" ]; then
      extra="--color_by_group \"${color_by_group}\""
    fi
    
    conda run -n syntenitol python3 "${syntenyTaxOrg_script}" \
      --cogs "${cogs_csv}" \
      \${extra} \
      --window ${params.window} \
      --reference_gene "${reference_gene}" \
      --genomic_context_data "${genomic_context_file}" \
      --organism_genes_tsv "${organism_genes_tsv}" \
      --best_goi_tsv "${best_goi_tsv}" \
      --itol_synteny_file itol_synteny_conserved.txt \
      --synteny_log synteny.log \
      --itol_profiling_file itol_profiling.txt
    """
}