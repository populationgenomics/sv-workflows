#!/usr/bin/env python3
# pylint: disable=no-value-for-parameter,import-outside-toplevel,too-many-arguments,too-many-locals
"""
Step 2b of the expression outlier analysis: how well each gene is expressed in each cell type, from the
raw counts in the per-cell-type AnnData files the pseudobulk was built from.

WHY THIS IS NEEDED
------------------
The pseudobulk values cannot say how highly a gene is expressed: pseudobulk_sv.py regresses sequencing
library out of every cell, which centres every gene on zero. But expression level decides whether a gene
can be an outlier at all. A gene seen in a handful of cells gives donors that are nearly all zero, so
chance expression looks like over-expression and under-expression cannot be detected. Step 2's
diagnostics showed exactly this (over-expression outliers 3 to 7 times the under-expression ones), so the
outlier calls need a gene filter based on real expression.

WHAT IT COMPUTES
----------------
One job per (cell type, chromosome), on the same cells the pseudobulk used (cells whose `cpg_id` is in
the sample ID file). Donors with fewer than --min-cells cells are left out of the per-donor statistics,
as step 2 leaves them out of the Z-scores.

    gene_stats/{cell_type}/{cell_type}_chr{N}_gene_stats.csv     one row per gene:
        n_cells, n_cells_expressing, pct_cells_expressing, mean_count      over all cells
        n_donors                                                           donors with >= --min-cells cells
        pct_donors_zero            share of those donors with no count at all for the gene
        median_donor_count         median over those donors of the gene's summed count
        p10_donor_count            10th percentile of the same: under-expression needs this well above 0
        median_donor_cells_expressing

    sum_counts/{cell_type}/{cell_type}_chr{N}_sum_counts.csv.gz  one row per donor (all donors):
        individual, n_cells, total_counts (genome-wide, from obs), then the summed raw count of each gene.
        Not used by the gene filter. Written in the same pass because a count-based outlier model would
        need it, and reading the AnnData files is the expensive part.

THE SUMMED COUNTS ARE INDIVIDUAL-LEVEL DATA and are written to the dataset's main bucket.

The AnnData files are in a main bucket, so this step needs main-level access, and `output_path` then
writes to the dataset's MAIN bucket (gs://cpg-tenk10k-main/...), not the test bucket steps 1 and 2 used.

analysis-runner --dataset "tenk10k" --access-level "full" \
    --image australia-southeast1-docker.pkg.dev/cpg-common/images/scanpy:1.9.3 \
    --description "BioHEART gene expression stats" \
    --output-dir "sv/expression_outliers/bioheart_n968/v1" \
    python3 gene_expression_stats.py \
    --input-dir=gs://cpg-bioheart-main/saige-qtl/300-libraries/anndata_objects_from_HPC \
    --sample-id-file=gs://cpg-tenk10k-sv-test/pub-analysis/bioheartn968_samples.csv

The 18 cell types that step 2 produced Z-scores for are run unless --cell-types is given.
"""

import click

# the cell types with at least 50 BioHEART donors of >= 30 cells (step 2)
USABLE_CELL_TYPES = (
    'B_intermediate,B_memory,B_naive,CD14_Mono,CD16_Mono,CD4_CTL,CD4_Naive,CD4_TCM,CD4_TEM,CD8_Naive,'
    'CD8_TCM,CD8_TEM,MAIT,NK,NK_CD56bright,Treg,cDC2,gdT'
)


def compute_gene_stats(x, donor_of_cell, total_counts_of_cell, genes, min_cells):
    """Per-gene expression statistics and per-donor summed counts.

    x:                    cells x genes raw counts (scipy sparse or dense)
    donor_of_cell:        donor ID of each cell
    total_counts_of_cell: genome-wide UMI count of each cell
    Returns (gene_stats, sum_counts). Pure: no I/O, so it can be tested without AnnData.
    """
    import numpy as np
    import pandas as pd
    from scipy import sparse

    x = sparse.csr_matrix(x)
    if x.shape[0] == 0:
        raise ValueError('no cells left after restricting to the sample ID file')
    if x.nnz and not np.allclose(x.data[:100_000], np.round(x.data[:100_000])):
        raise ValueError('X is not raw counts (non-integer values): expression statistics would be meaningless')
    if x.nnz and x.data.min() < 0:
        raise ValueError('X has negative values, so it is not raw counts')

    donor = pd.Categorical(np.asarray(donor_of_cell).astype(str))
    n_cells, n_donors_all = x.shape[0], len(donor.categories)
    # donors x cells indicator: multiplying by it sums cells within donor
    indicator = sparse.csr_matrix((np.ones(n_cells), (donor.codes, np.arange(n_cells))), shape=(n_donors_all, n_cells))
    donor_n_cells = np.asarray(indicator.sum(axis=1)).ravel().astype(int)
    donor_total = np.asarray(indicator @ np.asarray(total_counts_of_cell, dtype=float)).ravel()
    donor_sum = np.asarray((indicator @ x).todense())
    expressing = (x > 0).astype(np.int32)
    donor_cells_expr = np.asarray((indicator @ expressing).todense())

    keep = donor_n_cells >= min_cells
    n_cells_expressing = np.asarray(expressing.sum(axis=0)).ravel()
    gene_stats = pd.DataFrame(
        {
            'gene': list(genes),
            'n_cells': n_cells,
            'n_cells_expressing': n_cells_expressing,
            'pct_cells_expressing': 100 * n_cells_expressing / n_cells,
            'mean_count': np.asarray(x.sum(axis=0)).ravel() / n_cells,
            'n_donors': int(keep.sum()),
        },
    )
    if keep.any():
        kept_sum = donor_sum[keep]
        gene_stats['pct_donors_zero'] = 100 * (kept_sum == 0).mean(axis=0)
        gene_stats['median_donor_count'] = np.median(kept_sum, axis=0)
        gene_stats['p10_donor_count'] = np.percentile(kept_sum, 10, axis=0)
        gene_stats['median_donor_cells_expressing'] = np.median(donor_cells_expr[keep], axis=0)

    sum_counts = pd.DataFrame(donor_sum.round().astype(np.int64), columns=list(genes))
    sum_counts.insert(0, 'total_counts', donor_total.round().astype(np.int64))
    sum_counts.insert(0, 'n_cells', donor_n_cells)
    sum_counts.insert(0, 'individual', list(donor.categories))
    return gene_stats, sum_counts


def gene_stats_for_file(input_file, id_file, min_cells, stats_out, counts_out):
    """Read one (cell type, chromosome) AnnData file and write its two tables."""
    import csv

    import scanpy as sc

    from cpg_utils import to_path

    adata = sc.read_h5ad(to_path(input_file).copy('here.h5ad'))
    print(f'{input_file}: {adata.shape[0]:,} cells x {adata.shape[1]:,} genes')

    # the same cells as pseudobulk_sv.py: those whose cpg_id is in the sample ID file
    with to_path(id_file).open() as handle:
        ids = {cell.strip() for row in csv.reader(handle) for cell in row if cell.strip()}
    adata = adata[adata.obs['cpg_id'].isin(ids)]
    print(f'{adata.shape[0]:,} cells from {adata.obs["individual"].nunique():,} donors after the sample filter')

    gene_stats, sum_counts = compute_gene_stats(
        adata.X,
        adata.obs['individual'].to_numpy(),
        adata.obs['total_counts'].to_numpy(),
        adata.var_names,
        min_cells,
    )
    print(gene_stats.describe().T.to_string())
    gene_stats.to_csv(stats_out, index=False)
    sum_counts.to_csv(counts_out, index=False)


@click.command()
@click.option('--input-dir', required=True, help='GCS dir of {cell_type}_chr{N}.h5ad with raw counts in X')
@click.option('--sample-id-file', required=True, help='CSV of the cohort sample IDs, as given to pseudobulk_sv.py')
@click.option('--cell-types', default=USABLE_CELL_TYPES, help='Comma-separated cell types [default: the 18 usable]')
@click.option('--chromosomes', default=','.join(str(i) for i in range(1, 23)), show_default=True)
@click.option('--min-cells', default=30, show_default=True, help='Donor floor for the per-donor statistics')
@click.option('--job-cpu', default=16, show_default=True, help='As pseudobulk_sv.toml, which reads the same files')
@click.option('--job-memory', default='standard', show_default=True)
@click.option('--job-storage', default='30G', show_default=True)
def main(input_dir, sample_id_file, cell_types, chromosomes, min_cells, job_cpu, job_memory, job_storage):
    """Per-gene expression statistics and per-donor summed counts, per cell type."""
    from cpg_utils import to_path
    from cpg_utils.hail_batch import get_batch, image_path, output_path

    b = get_batch(name='Expression outliers: gene expression stats')
    n_jobs = 0
    for cell_type in cell_types.split(','):
        for chrom in chromosomes.split(','):
            stats_out = output_path(f'gene_stats/{cell_type}/{cell_type}_chr{chrom}_gene_stats.csv')
            counts_out = output_path(f'sum_counts/{cell_type}/{cell_type}_chr{chrom}_sum_counts.csv.gz')
            if to_path(stats_out).exists() and to_path(counts_out).exists():
                continue  # a resubmission only runs what is missing
            j = b.new_python_job(name=f'gene stats [{cell_type} chr{chrom}]')
            j.image(image_path('scanpy'))
            j.cpu(job_cpu)
            j.memory(job_memory)
            j.storage(job_storage)
            j.call(
                gene_stats_for_file,
                f'{input_dir}/{cell_type}_chr{chrom}.h5ad',
                sample_id_file,
                min_cells,
                stats_out,
                counts_out,
            )
            n_jobs += 1
    print(f'{n_jobs} jobs submitted')
    if n_jobs:
        b.run(wait=False)


if __name__ == '__main__':
    main()
