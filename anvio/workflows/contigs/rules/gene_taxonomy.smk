rule export_gene_calls_for_centrifuge:
    """Export gene calls and use for centrifuge"""

    # marking the input as ancient in order to ignore timestamps.
    input:
        contigs=ancient(M.get_contigs_db_path()),
    # output is temporary. No need to keep this file.
    output:
        fasta=temp(dirs_dict["CONTIGS_DIR"] + "/{group}-gene-calls.fa"),
    log:
        rule_log(
            "export_gene_calls_for_centrifuge",
            "{group}-export_gene_calls_for_centrifuge",
        ),
    threads: M.T("export_gene_calls_for_centrifuge")
    resources:
        nodes=M.T("export_gene_calls_for_centrifuge"),
    shell:
        "anvi-get-sequences-for-gene-calls -c {input} -o {output} >> {log} 2>&1"


rule centrifuge:
    """Run centrifuge on the exported gene calls of the contigs.db"""
    input:
        fasta=rules.export_gene_calls_for_centrifuge.output.fasta,
    output:
        hits=dirs_dict["CONTIGS_DIR"] + "/{group}-centrifuge_hits.tsv",
        report=dirs_dict["CONTIGS_DIR"] + "/{group}-centrifuge_report.tsv",
    log:
        rule_log("centrifuge", "{group}-centrifuge"),
    threads: M.T("centrifuge")
    resources:
        nodes=M.T("centrifuge"),
    params:
        db=M.get_param_value_from_config(["centrifuge", "db"]),
    shell:
        w.r("centrifuge -f \
                           -x {params.db} \
                           {input} \
                           -S {output.hits} \
                           --report-file {output.report} \
                           --threads {threads} >> {log} 2>&1")


rule anvi_import_taxonomy_for_genes:
    """Run anvi-import-taxonomy-for-genes"""
    input:
        hits=rules.centrifuge.output.hits,
        report=rules.centrifuge.output.report,
        # marking the contigs.db as ancient in order to ignore timestamps.
        contigs=ancient(M.get_contigs_db_path()),
    # using a flag file because no file is created by this rule.
    # for more information see:
    # http://snakemake.readthedocs.io/en/stable/snakefiles/rules.html#flag-files
    output:
        done=touch(
            os.path.join(
                dirs_dict["CONTIGS_DIR"],
                "{group}-steps",
                "anvi_anvi_import_taxonomy_for_genes.done",
            )
        ),
    log:
        rule_log(
            "anvi_import_taxonomy_for_genes", "{group}-anvi_import_taxonomy_for_genes"
        ),
    threads: M.T("anvi_import_taxonomy_for_genes")
    resources:
        nodes=M.T("anvi_import_taxonomy_for_genes"),
    params:
        parser="centrifuge",
    shell:
        w.r("anvi-import-taxonomy-for-genes -c {input.contigs} \
                                               -i {input.report} {input.hits} \
                                               -p {params.parser} >> {log} 2>&1")


rule anvi_run_hmms:
    """Run anvi-run-hmms"""

    # marking the input as ancient in order to ignore timestamps.
    input:
        contigs=ancient(M.get_contigs_db_path()),
    # using a snakemake flag file as an output since no file is generated
    # by the rule.
    output:
        done=touch(
            os.path.join(
                dirs_dict["CONTIGS_DIR"], "{group}-steps", "anvi_run_hmms.done"
            )
        ),
    log:
        rule_log("anvi_run_hmms", "{group}-anvi_run_hmms"),
    threads: M.T("anvi_run_hmms")
    resources:
        nodes=M.T("anvi_run_hmms"),
    params:
        installed_hmm_profile=M.get_rule_param(
            "anvi_run_hmms", "--installed-hmm-profile"
        ),
        hmm_profile_dir=M.get_rule_param("anvi_run_hmms", "--hmm-profile-dir"),
        also_scan_trnas=M.get_rule_param("anvi_run_hmms", "--also-scan-trnas"),
        add_to_functions_tbl=M.get_rule_param(
            "anvi_run_hmms", "--add-to-functions-table"
        ),
        just_do_it=M.get_rule_param("anvi_run_hmms", "--just-do-it"),
    shell:
        w.r("anvi-run-hmms -c {input} \
                              -T {threads} \
                              {params.hmm_profile_dir} \
                              {params.installed_hmm_profile} \
                              {params.also_scan_trnas} \
                              {params.add_to_functions_tbl} \
                              {params.just_do_it} >> {log} 2>&1")


rule anvi_run_pfams:
    """Annotate contigs with Pfam protein family hits."""
    input:
        contigs=ancient(M.get_contigs_db_path()),
    output:
        done=touch(
            os.path.join(
                dirs_dict["CONTIGS_DIR"], "{group}-steps", "anvi_run_pfams.done"
            )
        ),
    log:
        rule_log("anvi_run_pfams", "{group}-anvi_run_pfams"),
    threads: M.T("anvi_run_pfams")
    resources:
        nodes=M.T("anvi_run_pfams"),
    params:
        pfam_data_dir=M.get_rule_param("anvi_run_pfams", "--pfam-data-dir"),
    shell:
        " anvi-run-pfams -c {input} {params.pfam_data_dir} -T {threads} >> {log} 2>&1"


rule anvi_run_kegg_kofams:
    """Annotate contigs with KEGG KOfam functional hits."""
    input:
        contigs=ancient(M.get_contigs_db_path()),
    output:
        done=touch(
            os.path.join(
                dirs_dict["CONTIGS_DIR"], "{group}-steps", "anvi_run_kegg_kofams.done"
            )
        ),
    log:
        rule_log("anvi_run_kegg_kofams", "{group}-anvi_run_kegg_kofams"),
    threads: M.T("anvi_run_kegg_kofams")
    resources:
        nodes=M.T("anvi_run_kegg_kofams"),
    params:
        kegg_data_dir=M.get_rule_param("anvi_run_kegg_kofams", "--kegg-data-dir"),
        hmmer_program=M.get_rule_param("anvi_run_kegg_kofams", "--hmmer-program"),
        keep_all_hits=M.get_rule_param("anvi_run_kegg_kofams", "--keep-all-hits"),
        log_bitscores=M.get_rule_param("anvi_run_kegg_kofams", "--log-bitscores"),
        just_do_it=M.get_rule_param("anvi_run_kegg_kofams", "--just-do-it"),
    shell:
        "anvi-run-kegg-kofams -c {input} {params.kegg_data_dir} {params.hmmer_program} {params.keep_all_hits} {params.log_bitscores} -T {threads} {params.just_do_it} >> {log} 2>&1"


rule anvi_run_ncbi_cogs:
    """Annotate contigs with NCBI COG functional hits."""
    input:
        contigs=ancient(M.get_contigs_db_path()),
    output:
        done=touch(
            os.path.join(
                dirs_dict["CONTIGS_DIR"], "{group}-steps", "anvi_run_ncbi_cogs.done"
            )
        ),
    log:
        rule_log("anvi_run_ncbi_cogs", "{group}-anvi_run_ncbi_cogs"),
    threads: M.T("anvi_run_ncbi_cogs")
    resources:
        nodes=M.T("anvi_run_ncbi_cogs"),
    params:
        # anvi-run-ncbi-cogs params. See anvi-run-ncbi-cogs help menu for more info.
        cog_data_dir=M.get_rule_param("anvi_run_ncbi_cogs", "--cog-data-dir"),
        temporary_dir_path=M.get_rule_param(
            "anvi_run_ncbi_cogs", "--temporary-dir-path"
        ),
        search_with=M.get_rule_param("anvi_run_ncbi_cogs", "--search-with"),
    shell:
        w.r("""anvi-run-ncbi-cogs -c {input.contigs} \
                                     -T {threads} \
                                     {params.cog_data_dir} \
                                     {params.temporary_dir_path} \
                                     {params.search_with} >> {log} 2>&1""")


rule anvi_run_amrfinder:
    """Annotate contigs with NCBI AMRFinderPlus hits (antimicrobial resistance, stress response, and virulence genes)."""
    input:
        contigs=ancient(M.get_contigs_db_path()),
    output:
        done=touch(
            os.path.join(
                dirs_dict["CONTIGS_DIR"], "{group}-steps", "anvi_run_amrfinder.done"
            )
        ),
    log:
        rule_log("anvi_run_amrfinder", "{group}-anvi_run_amrfinder"),
    threads: M.T("anvi_run_amrfinder")
    resources:
        nodes=M.T("anvi_run_amrfinder"),
    params:
        # anvi-run-amrfinder params. See anvi-run-amrfinder help menu for more info.
        amrfinder_data_dir=M.get_rule_param("anvi_run_amrfinder", "--amrfinder-data-dir"),
        # the full report is written per group, so we resolve the `{group}` wildcard here
        full_amrfinder_report=lambda wildcards: M.get_rule_param(
            "anvi_run_amrfinder", "--full-amrfinder-report"
        ).replace("{group}", wildcards.group),
        skip_amrfinder_e_values=M.get_rule_param(
            "anvi_run_amrfinder", "--skip-amrfinder-e-values"
        ),
        just_do_it=M.get_rule_param("anvi_run_amrfinder", "--just-do-it"),
    shell:
        w.r("""anvi-run-amrfinder -c {input.contigs} \
                                     -T {threads} \
                                     {params.amrfinder_data_dir} \
                                     {params.full_amrfinder_report} \
                                     {params.skip_amrfinder_e_values} \
                                     {params.just_do_it} >> {log} 2>&1""")


rule anvi_run_scg_taxonomy:
    """Estimate taxonomy from single-copy core genes in the contigs database."""
    input:
        # make sure HMMs were done before running this rule
        hmms_done=ancient(
            os.path.join(
                dirs_dict["CONTIGS_DIR"], "{group}-steps", "anvi_run_hmms.done"
            )
        ),
        contigs=ancient(M.get_contigs_db_path()),
    output:
        done=touch(
            os.path.join(
                dirs_dict["CONTIGS_DIR"], "{group}-steps", "anvi_run_scg_taxonomy.done"
            )
        ),
    log:
        rule_log("anvi_run_scg_taxonomy", "{group}-anvi_run_scg_taxonomy"),
    threads: M.T("anvi_run_scg_taxonomy")
    resources:
        nodes=M.T("anvi_run_scg_taxonomy"),
    params:
        scg_taxonomy_data_dir=M.get_rule_param(
            "anvi_run_scg_taxonomy", "--scgs-taxonomy-data-dir"
        ),
    shell:
        w.r(
            """anvi-run-scg-taxonomy -c {input.contigs} \
                                        -T {threads} \
                                        {params.scg_taxonomy_data_dir} >> {log} 2>&1"""
        )


rule anvi_run_trna_scan:
    """Scan contigs for tRNA genes."""
    input:
        # HMMs must be done before this rule starts, since hits that both rules store at the same
        # time can get the same ids
        hmms_done=(
            ancient(
                os.path.join(
                    dirs_dict["CONTIGS_DIR"], "{group}-steps", "anvi_run_hmms.done"
                )
            )
            if M.get_param_value_from_config(["anvi_run_hmms", "run"])
            else []
        ),
        contigs=ancient(M.get_contigs_db_path()),
    output:
        done=touch(
            os.path.join(
                dirs_dict["CONTIGS_DIR"], "{group}-steps", "anvi_run_trna_scan.done"
            )
        ),
    log:
        rule_log("anvi_run_trna_scan", "{group}-anvi_run_trna_scan"),
    threads: M.T("anvi_run_trna_scan")
    resources:
        nodes=M.T("anvi_run_trna_scan"),
    params:
        # FIXME not sure how to handle optional --trna-hits-file parameter
        #trna_scan_hits_file = M.get_rule_param('anvi_run_trna_scan', '--trna-hits-file'),
        trna_cutoff_score=M.get_rule_param("anvi_run_trna_scan", "--trna-cutoff-score"),
        trna_model=M.get_rule_param("anvi_run_trna_scan", "--trna-model"),
    # with `--just-do-it`, a second run of this rule replaces the tRNA genes of the first one
    shell:
        w.r("""anvi-scan-trnas -c {input.contigs} \
                                  -T {threads} \
                                  {params.trna_cutoff_score} \
                                  {params.trna_model} \
                                  --just-do-it >> {log} 2>&1""")


rule anvi_get_sequences_for_gene_calls:
    """Export amino acid sequences for gene calls before external annotation."""
    input:
        contigs=ancient(M.get_contigs_db_path()),
    output:
        fasta=temp(dirs_dict["CONTIGS_DIR"] + "/{group}-contigs-aa-sequences.fa"),
    log:
        rule_log(
            "anvi_get_sequences_for_gene_calls",
            "{group}-anvi_get_sequences_for_gene_calls",
        ),
    threads: M.T("anvi_get_sequences_for_gene_calls")
    resources:
        nodes=M.T("anvi_get_sequences_for_gene_calls"),
    shell:
        "anvi-get-sequences-for-gene-calls -c {input} -o {output} --get-aa-sequences >> {log} 2>&1"


rule emapper:
    """Run eggNOG-mapper on exported gene-call amino acid sequences."""
    input:
        fasta=rules.anvi_get_sequences_for_gene_calls.output.fasta,
    output:
        target=dirs_dict["CONTIGS_DIR"] + "/{group}-contigs.emapper.annotations",
    log:
        rule_log("emapper", "{group}-emapper"),
    threads: M.T("emapper")
    resources:
        nodes=M.T("emapper"),
    # TODO: add other emapper params
    params:
        contigs_path_without_extension=dirs_dict["CONTIGS_DIR"] + "/{group}-contigs",
        path_to_emapper_dir=M.get_param_value_from_config(
            ["emapper", "path_to_emapper_dir"]
        ),
        database=M.get_rule_param("emapper", "--database"),
        usemem=M.get_rule_param("emapper", "--usemem"),
        override=M.get_rule_param("emapper", "--override"),
    shell:
        "python {params.path_to_emapper_dir}/emapper.py -i {input} --output {params.contigs_path_without_extension} --cpu {threads} {params.database} {params.usemem} {params.override} >> {log} 2>&1"


rule anvi_script_run_eggnog_mapper:
    """Import eggNOG-mapper annotations into the contigs database."""
    input:
        eggnog_output=rules.emapper.output.target,
        contigs=dirs_dict["CONTIGS_DIR"] + "/{group}.db",
    output:
        done=touch(
            os.path.join(
                dirs_dict["CONTIGS_DIR"],
                "{group}-steps",
                "anvi_script_run_eggnog_mapper.done",
            )
        ),
    log:
        rule_log(
            "anvi_script_run_eggnog_mapper", "{group}-anvi_script_run_eggnog_mapper"
        ),
    threads: M.T("anvi_script_run_eggnog_mapper")
    resources:
        nodes=M.T("anvi_script_run_eggnog_mapper"),
    params:
        use_version=M.get_rule_param("anvi_script_run_eggnog_mapper", "--use-version"),
    shell:
        """
        sed 's/^[0-9]/g&/' {input.eggnog_output} > {input.eggnog_output}.temp 2>{log}
        anvi-script-run-eggnog-mapper -c {input.contigs} --annotation {input.eggnog_output}.temp {params.use_version}  >> {log} 2>&1
        rm {input.eggnog_output}.temp 2>{log}
        """


# generate external genomes storage using `project_description` as name for contigs.
# this rule is only used when this workflow is inherited (e.g. by pangenomics or phylogenomics workflows)
