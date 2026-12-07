#!/usr/bin/env python3
# pylint: disable=no-value-for-parameter,import-outside-toplevel
"""
Gene coordinates for the enrichment (step 5): the `var` table of the per-chromosome AnnData files, which is
where the eQTL analysis takes each gene's start and end from (str/associatr/get_cis_numpy_files.py), so the
SV-to-gene windows here use the same coordinates as the eQTL cis windows.

One job reads `{cell_type}_chr{N}.h5ad` for the 22 autosomes of ONE cell type (a small one: only `var` is
used) and writes one table, `gene_coordinates.tsv`: gene (the `var` index, which is what the outlier
tables call a gene), chromosome (from the file name), then every column of `var`, including `start` and
`end`.

The genes are assumed to be the same in every cell type's files. --gene-summary tests that: given step 4's
gene_summary.tsv, the job fails unless every gene with outlier results is in the table with coordinates.
A gene without a start or end is otherwise kept, with the number printed.

Not individual-level data, but the AnnData files are in a main bucket, so this runs at main access level
and writes to the dataset's main bucket.

analysis-runner --dataset "tenk10k" --access-level "full" \
    --image australia-southeast1-docker.pkg.dev/cpg-common/images/scanpy:1.9.3 \
    --description "Gene coordinates from AnnData var" \
    --output-dir "sv/expression_outliers/bioheart_n968/v1" \
    python3 gene_coordinates.py \
    --input-dir=gs://cpg-bioheart-main/saige-qtl/300-libraries/anndata_objects_from_HPC \
    --gene-summary={step 4 output folder}/gene_summary.tsv

Not yet run. The table handling is tested on made-up `var` tables; the reading of the AnnData files is not
(no anndata where this was written). The columns of `var` other than `start` and `end` are not known here,
nor whether `start` is 0- or 1-based or whether there is a strand column; the job prints the columns.
"""

import click


def tidy_var(var, chrom):
    """One chromosome file's `var` as a table with `gene` (the var index) and `chromosome` columns first.

    Pure: no I/O. A `var` column that already has one of those two names is kept, renamed with a `var_` prefix.
    """
    import pandas as pd

    missing = {'start', 'end'} - set(var.columns)
    if missing:
        raise ValueError(f'var has no {sorted(missing)}; it has {list(var.columns)}')
    out = var.rename(columns={name: f'var_{name}' for name in ('gene', 'chromosome') if name in var.columns})
    out = out.reset_index(drop=True)
    # plain columns, so tables with different categories concatenate cleanly
    for name in out.columns:
        if isinstance(out[name].dtype, pd.CategoricalDtype):
            out[name] = out[name].astype(object)
    out.insert(0, 'chromosome', f'chr{chrom}')
    out.insert(0, 'gene', var.index.astype(str))
    return out


def check_genes(genes, needed=None):
    """Checks on the concatenated table. Returns it with `start` and `end` as nullable integers.

    needed: gene IDs the table must cover (the genes with outlier results), or None.
    """
    import pandas as pd

    if genes['gene'].duplicated().any():
        dup = genes.loc[genes['gene'].duplicated(), 'gene'].head(5).tolist()
        raise ValueError(f'{int(genes["gene"].duplicated().sum())} gene IDs appear more than once, e.g. {dup}')
    for name in ('start', 'end'):
        genes[name] = pd.to_numeric(genes[name], errors='coerce').round().astype('Int64')
    no_coord = genes['start'].isna() | genes['end'].isna()
    print(f'{len(genes):,} genes, {int(no_coord.sum()):,} without a start or end')
    if (genes['end'] < genes['start']).fillna(False).any():
        raise ValueError('some genes have end < start')
    if needed is not None:
        needed = set(map(str, needed))
        absent = needed - set(genes['gene'])
        uncoordinated = needed & set(genes.loc[no_coord, 'gene'])
        print(f'of {len(needed):,} genes with outlier results: {len(absent):,} absent, '
              f'{len(uncoordinated):,} without coordinates')
        if absent or uncoordinated:
            raise ValueError(
                f'genes with outlier results are not covered, e.g. {sorted(absent | uncoordinated)[:5]}. '
                'If absent: the cell types do not share one gene list, so try --cell-type with a larger one.',
            )
    return genes


def export_var(input_dir, cell_type, chromosomes, gene_summary, out_path):
    """Concatenate `var` over the chromosome files of one cell type."""
    import os

    import anndata as ad
    import pandas as pd

    from cpg_utils import to_path

    tables = []
    for chrom in chromosomes:
        path = f'{input_dir}/{cell_type}_chr{chrom}.h5ad'
        to_path(path).copy('here.h5ad')
        adata = ad.read_h5ad('here.h5ad', backed='r')  # backed: the count matrix is not loaded
        var = adata.var.copy()
        adata.file.close()
        os.remove('here.h5ad')
        try:
            tables.append(tidy_var(var, chrom))
        except ValueError as error:
            raise ValueError(f'{path}: {error}') from error
        print(f'chr{chrom}: {len(var):,} genes', flush=True)
    needed = None
    if gene_summary:
        with to_path(gene_summary).open() as handle:
            needed = pd.read_csv(handle, sep='\t', usecols=['gene'])['gene']
    genes = check_genes(pd.concat(tables, ignore_index=True), needed)
    print(f'columns: {list(genes.columns)}')
    print(genes.head().to_string())
    print(genes.dtypes.to_string())
    genes.to_csv(out_path, sep='\t', index=False)


@click.command()
@click.option('--input-dir', required=True, help='GCS dir of {cell_type}_chr{N}.h5ad')
@click.option('--cell-type', default='NK_CD56bright', show_default=True, help='Any one cell type; a small one')
@click.option('--chromosomes', default=','.join(str(i) for i in range(1, 23)), show_default=True)
@click.option(
    '--gene-summary',
    default=None,
    help="Step 4's gene_summary.tsv: fail unless every gene in it has coordinates [optional]",
)
def main(input_dir, cell_type, chromosomes, gene_summary):
    """Gene coordinates from the AnnData `var` tables."""
    from cpg_utils.hail_batch import get_batch, image_path, output_path

    b = get_batch(name='Expression outliers: gene coordinates')
    j = b.new_python_job(name='gene coordinates')
    j.image(image_path('scanpy'))
    j.cpu(4)
    j.storage('20G')
    j.call(
        export_var,
        input_dir,
        cell_type,
        chromosomes.split(','),
        gene_summary,
        output_path('gene_coordinates.tsv'),
    )
    b.run(wait=False)


if __name__ == '__main__':
    main()
