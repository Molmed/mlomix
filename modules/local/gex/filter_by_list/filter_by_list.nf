process FILTER_BY_LIST {
    label 'process_single'
    scratch true

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/pip_gene-thesaurus:587dd8660098a59' :
        'community.wave.seqera.io/library/pip_gene-thesaurus:7c78bdcbd4b116b6' }"

    input:
    val dataset_name
    path data_path
    path genes_path

    output:
    path "${dataset_name}.filtered_by_list.csv", emit: filtered_by_list_csv
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def genes_file = genes_path ?: ''
    """
    #!/usr/bin/env python3

    import os
    import pandas as pd
    import sys
    from gene_thesaurus import GeneThesaurus

    def translate_to_symbols(genes, thesaurus):
        gene_groups = {
            'ensembl_id': [],
            'entrez_id': [],
            'symbol': [],
        }
        for gene in genes:
            gene = str(gene).strip()
            if not gene:
                continue
            if gene.startswith("ENS"):
                gene_groups['ensembl_id'].append(gene)
            elif gene.isdigit():
                gene_groups['entrez_id'].append(gene)
            else:
                gene_groups['symbol'].append(gene)

        translated_genes = {}
        for gene_format, grouped_genes in gene_groups.items():
            if not grouped_genes:
                continue
            if gene_format == 'symbol':
                translations = thesaurus.update_gene_symbols(grouped_genes)
            else:
                translations = thesaurus.translate_genes(
                    grouped_genes,
                    source=gene_format,
                    target='symbol'
                )
            for gene in grouped_genes:
                translated_genes[gene] = translations.get(gene, gene)
        return translated_genes

    def filter_by_list():
        data = pd.read_csv("${data_path}", index_col=0)
        genes_file = "${genes_file}"

        if genes_file:
            with open(genes_file) as handle:
                genes = [line.strip() for line in handle if line.strip()]

            cache_dir = "${workDir}/gene_thesaurus_cache"
            os.makedirs(cache_dir, exist_ok=True)
            thesaurus = GeneThesaurus(data_dir=cache_dir)

            gene_names = data.index.astype(str).str.strip()
            data_symbols = translate_to_symbols(gene_names, thesaurus)
            list_symbols = translate_to_symbols(genes, thesaurus)
            selected_symbols = set(list_symbols.values())
            data = data.loc[
                gene_names.map(data_symbols).isin(selected_symbols)
            ]

        data.to_csv("${dataset_name}.filtered_by_list.csv")

    filter_by_list()

    # Create versions file
    import pandas
    from importlib.metadata import version
    with open("versions.yml", "w") as f:
        f.write('"${task.process}":\\n')
        f.write(f'    python: "{sys.version.split()[0]}"\\n')
        f.write(f'    pandas: "{pandas.__version__}"\\n')
        f.write(f'    gene-thesaurus: "{version("gene-thesaurus")}"\\n')
    """
}
