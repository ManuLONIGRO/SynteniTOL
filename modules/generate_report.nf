process generate_report {
    publishDir params.outdir, mode: 'copy', overwrite: true
    tag "report"

    input:
    path report_script
    path operon_script
    path palette_script
    path profiling_file
    path run_command_file
    path synteny_files, arity: '0..*'
    path df_complete_file
    path taxonomy_file
    path dataframe_file
    path tree_file
    path module_files, arity: '0..*'

    output:
    path "syntenitol_report.html", optional: true, emit: report_html
    path "syntenitol_report.txt", optional: true, emit: report_txt
    path "tsv/*", optional: true, emit: report_tables
    path "figures/*", optional: true, emit: report_figures
    path "syntenitol_report.log", optional: true, emit: report_log
    path "syntenitol_report.status", optional: true, emit: report_status
    path "syntenitol_modules.tsv", optional: true, emit: report_modules

    script:
    def synteny_file = synteny_files ? synteny_files[0] : null
    def module_file = module_files ? module_files[0] : null
    def copy_synteny = synteny_file
        ? "cp \"${synteny_file}\" report_inputs/results/synteny.log"
        : ":"
    def copy_modules = module_file
        ? "cp \"${module_file}\" report_inputs/results/syntenitol_modules.tsv"
        : ":"
    """
    mkdir -p report_inputs/bin report_inputs/results
    cp "${report_script}" report_inputs/bin/report.py
    cp "${operon_script}" report_inputs/bin/operon_intergenic_distance.py
    cp "${palette_script}" report_inputs/bin/color_palettes.py
    cp "${profiling_file}" report_inputs/results/itol_profiling.txt
    cp "${run_command_file}" report_inputs/results/run_command.txt
    cp "${df_complete_file}" report_inputs/results/df_complete.tsv
    cp "${taxonomy_file}" report_inputs/results/taxonomy.tsv
    cp "${dataframe_file}" report_inputs/results/dataframe.tsv
    cp "${tree_file}" "report_inputs/results/${tree_file.name}"
    ${copy_synteny}
    ${copy_modules}

    set +e
    conda run -n syntenitol python3 report_inputs/bin/report.py \
        report_inputs/results > report.log 2>&1
    rc=\$?
    set -e

    cp report.log syntenitol_report.log
    if [ \$rc -ne 0 ]; then
        echo "FAILED: report.py exited with status \$rc" > syntenitol_report.status
        echo "WARNING: report generation failed (exit \$rc); see syntenitol_report.log" >&2
        tail -50 report.log >&2
        exit 0
    fi

    cp report_inputs/results/syntenitol_report.html .
    cp report_inputs/results/syntenitol_report.txt .
    cp -r report_inputs/results/tsv .
    cp -r report_inputs/results/figures .
    if [ -f report_inputs/results/syntenitol_modules.tsv ]; then
        cp report_inputs/results/syntenitol_modules.tsv .
    fi
    echo "OK" > syntenitol_report.status
    """
}
