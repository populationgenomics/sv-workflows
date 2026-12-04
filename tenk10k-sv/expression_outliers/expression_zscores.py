#!/usr/bin/env python3
# pylint: disable=no-value-for-parameter,import-outside-toplevel,too-many-arguments,too-many-locals
"""
Step 2 of the expression outlier analysis: per-cell-type expression Z-scores for ONE cohort.

For each cell type:

    1. read the existing pseudobulk CSVs (per-donor mean of ln(1 + CPM), sequencing library already
       regressed out at the cell level by pseudobulk_sv.py) and join the chromosomes
    2. drop donors with fewer than --min-cells cells of that cell type. Pseudobulk variance rises as
       the cell count falls, so low-cell donors would otherwise be called outliers for no biological reason
    3. regress every gene on the covariates used for the eQTL analysis: every column of the
       per-cell-type covariate file. --cell-count-covariate adds ln(cell count); it is off by default
       because cell count mainly affects the variance of pseudobulk, which step 2 handles, and
       published outlier studies do not use it
    4. scale each gene's residuals to unit variance: that is the Z-score

The pseudobulk values are NOT rank-transformed (that happens later, in get_cis_numpy_files.py, and is
not used here), so the tails that outlier calling depends on are intact.

No donor is removed for having too many outlier genes. The per-donor counts are written so that
"global outlier" donors are identified and dropped downstream, where the threshold can be seen.

Outputs, under `{output-dir}`:

    cell_counts.csv                              individual, cell_type, n_cells (all cell types)
    zscores/{cell_type}_zscores.csv.gz           donors x genes, Z-scores to 4 decimals
    diagnostics/{cell_type}_donor_summary.csv    per donor: n_cells, n_genes, n_abs_z_gt2/3/4, and the
                                                 covariates, to check outlier counts against them
    diagnostics/{cell_type}_gene_summary.csv     per gene: mean, residual SD, R2 of the covariates,
                                                 n_abs_z_gt3
    diagnostics/{cell_type}_run_summary.json     donor and gene counts at each filter

THE Z-SCORE AND DONOR TABLES ARE INDIVIDUAL-LEVEL DATA and are written to the dataset's main bucket.

analysis-runner --dataset "tenk10k" --access-level "test" \
    --image australia-southeast1-docker.pkg.dev/cpg-common/images/scanpy:1.9.3 \
    --description "BioHEART expression Z-scores" \
    --output-dir "sv/expression_outliers/bioheart_n968/v1" \
    python3 expression_zscores.py \
    --pseudobulk-dir=gs://cpg-tenk10k-test/sv/input_files/bioheart_n968/pseudobulk \
    --covariate-dir=gs://cpg-tenk10k-test/sv/input_files/bioheart_n968/covariates/7_rna_pcs

All 28 cell types are run unless --cell-types is given.
"""

import click

OBS_CSV = 'gs://cpg-tenk10k-test/saige-qtl/300libraries_n1925_adata_obs.csv'
CELL_TYPE_COL = 'wg2_azimuth_predicted_celltype_l2'
DROPLET_COL = 'MajoritySinglet_DropletType'
Z_THRESHOLDS = (2, 3, 4)
ALL_CELL_TYPES = (
    'ASDC,B_intermediate,B_memory,B_naive,CD14_Mono,CD16_Mono,CD4_CTL,CD4_Naive,CD4_Proliferating,CD4_TCM,'
    'CD4_TEM,CD8_Naive,CD8_Proliferating,CD8_TCM,CD8_TEM,HSPC,ILC,MAIT,NK,NK_CD56bright,NK_Proliferating,'
    'Plasmablast,Treg,cDC1,cDC2,dnT,gdT,pDC'
)


def compute_zscores(expr, covariates, n_cells, min_cells, cell_count_covariate=False):
    """Covariate-corrected Z-scores for one cell type.

    expr:        DataFrame, donors x genes, indexed by donor ID
    covariates:  DataFrame of numeric covariates, indexed by donor ID
    n_cells:     Series of cell counts for this cell type, indexed by donor ID
    Returns (z, donor_summary, gene_summary, run_summary). Pure: no I/O, so it can be tested alone.
    """
    import numpy as np
    import pandas as pd

    summary = {'n_donors_pseudobulk': int(expr.shape[0]), 'n_genes_pseudobulk': int(expr.shape[1])}

    donors = expr.index.intersection(covariates.index)
    summary['n_donors_with_covariates'] = int(len(donors))
    donors = donors.intersection(n_cells.index)
    summary['n_donors_with_cell_count'] = int(len(donors))
    donors = donors[(n_cells.loc[donors] >= min_cells).to_numpy()]
    summary['min_cells'] = int(min_cells)
    summary['n_donors_kept'] = int(len(donors))

    expr = expr.loc[donors]
    cov = covariates.loc[donors].astype(float)
    if cov.isna().any().any():
        raise ValueError(f'covariates have missing values: {list(cov.columns[cov.isna().any()])}')
    cov = cov.loc[:, cov.std() > 0]  # a constant covariate is the intercept again
    if cell_count_covariate:
        cov = cov.assign(ln_n_cells=np.log(n_cells.loc[donors].astype(float)))
    summary['covariates'] = list(cov.columns)

    y = expr.to_numpy(dtype=float)
    if np.isnan(y).any():
        raise ValueError('pseudobulk has missing values')
    keep_gene = y.std(axis=0) > 0  # a gene that is constant across the kept donors has no Z-score
    summary['n_genes_constant_dropped'] = int((~keep_gene).sum())
    y = y[:, keep_gene]
    genes = expr.columns[keep_gene]
    summary['n_genes_kept'] = int(len(genes))

    x = np.column_stack([np.ones(len(donors)), cov.to_numpy()])
    rank = int(np.linalg.matrix_rank(x))
    dof = len(donors) - rank
    summary['design_rank'] = rank
    summary['residual_dof'] = int(dof)
    if dof < 10:
        raise ValueError(f'only {dof} residual degrees of freedom ({len(donors)} donors, design rank {rank})')

    beta, *_ = np.linalg.lstsq(x, y, rcond=None)
    resid = y - x @ beta
    resid_sd = np.sqrt((resid**2).sum(axis=0) / dof)
    z = resid / resid_sd

    total_ss = ((y - y.mean(axis=0)) ** 2).sum(axis=0)
    gene_summary = pd.DataFrame(
        {
            'gene': genes,
            'mean_expr': y.mean(axis=0),
            'residual_sd': resid_sd,
            'r2_covariates': 1 - (resid**2).sum(axis=0) / total_ss,
            'n_abs_z_gt3': (np.abs(z) > 3).sum(axis=0),
        },
    )

    donor_summary = pd.DataFrame({'individual': donors, 'n_cells': n_cells.loc[donors].to_numpy()})
    donor_summary['n_genes'] = len(genes)
    for t in Z_THRESHOLDS:
        donor_summary[f'n_abs_z_gt{t}'] = (np.abs(z) > t).sum(axis=1)
    donor_summary = donor_summary.join(cov.reset_index(drop=True))

    z = pd.DataFrame(z, index=pd.Index(donors, name='individual'), columns=genes)
    for t in Z_THRESHOLDS:
        summary[f'n_abs_z_gt{t}'] = int((np.abs(z.to_numpy()) > t).sum())
    summary['median_outlier_genes_per_donor_abs_z_gt3'] = float(donor_summary['n_abs_z_gt3'].median())
    return z, donor_summary, gene_summary, summary


def count_cells(obs_csv, out_path, chunksize=1_000_000):
    """Cells per (individual, cell type) from the concatenated obs table, streamed in chunks."""
    import pandas as pd

    header = pd.read_csv(obs_csv, nrows=0).columns
    usecols = [c for c in ['individual', CELL_TYPE_COL, DROPLET_COL] if c in header]
    counts = None
    for chunk in pd.read_csv(obs_csv, usecols=usecols, chunksize=chunksize, dtype=str):
        if DROPLET_COL in chunk:
            chunk = chunk[chunk[DROPLET_COL] == 'singlet']
        part = chunk.groupby(['individual', CELL_TYPE_COL]).size()
        counts = part if counts is None else counts.add(part, fill_value=0)
    counts = counts.astype(int).rename('n_cells').reset_index().rename(columns={CELL_TYPE_COL: 'cell_type'})
    # the association uses underscores in cell-type names; make sure the obs labels match
    counts['cell_type'] = counts['cell_type'].str.replace(' ', '_')
    counts.to_csv(out_path, index=False)
    print(f'{len(counts):,} (individual, cell type) rows -> {out_path}')


def zscores_for_cell_type(
    cell_type,
    pseudobulk_dir,
    covariate_dir,
    cell_counts_path,
    chromosomes,
    min_cells,
    cell_count_covariate,
    out_prefix,
):
    """Read one cell type's inputs, compute Z-scores, write the outputs."""
    import json

    import pandas as pd

    parts = []
    for chrom in chromosomes.split(','):
        path = f'{pseudobulk_dir}/{cell_type}/{cell_type}_chr{chrom}_pseudobulk.csv'
        part = pd.read_csv(path).set_index('individual')
        print(f'{path}: {part.shape[0]} donors x {part.shape[1]} genes')
        parts.append(part)
    # a donor missing from one chromosome's file is dropped rather than given missing values
    expr = pd.concat(parts, axis=1, join='inner')
    if expr.columns.duplicated().any():
        raise ValueError(f'genes on more than one chromosome: {list(expr.columns[expr.columns.duplicated()][:5])}')

    covariates = pd.read_csv(f'{covariate_dir}/{cell_type}_covariates.csv').set_index('sample_id')
    counts = pd.read_csv(cell_counts_path)
    n_cells = counts[counts['cell_type'] == cell_type].set_index('individual')['n_cells']
    if n_cells.empty:
        raise ValueError(f'no cell counts for {cell_type}: obs labels are {sorted(counts["cell_type"].unique())}')

    z, donor_summary, gene_summary, summary = compute_zscores(
        expr,
        covariates,
        n_cells,
        min_cells,
        cell_count_covariate,
    )
    summary['cell_type'] = cell_type
    print(json.dumps(summary, indent=2))

    z.round(4).to_csv(f'{out_prefix}/zscores/{cell_type}_zscores.csv.gz')
    donor_summary.to_csv(f'{out_prefix}/diagnostics/{cell_type}_donor_summary.csv', index=False)
    gene_summary.to_csv(f'{out_prefix}/diagnostics/{cell_type}_gene_summary.csv', index=False)
    pd.Series(summary).to_json(f'{out_prefix}/diagnostics/{cell_type}_run_summary.json', indent=2)


@click.command()
@click.option('--pseudobulk-dir', required=True, help='GCS dir of {cell_type}/{cell_type}_chr{N}_pseudobulk.csv')
@click.option('--covariate-dir', required=True, help='GCS dir of {cell_type}_covariates.csv')
@click.option('--cell-types', default=ALL_CELL_TYPES, help='Comma-separated cell types [default: all 28]')
@click.option('--chromosomes', default=','.join(str(i) for i in range(1, 23)), show_default=True)
@click.option('--obs-csv', default=OBS_CSV, show_default=True, help='Concatenated AnnData obs table')
@click.option('--min-cells', default=30, show_default=True, help='Drop a donor from a cell type below this')
@click.option(
    '--cell-count-covariate/--no-cell-count-covariate',
    default=False,
    show_default=True,
    help='Add ln(cell count) to the covariates',
)
@click.option('--job-cpu', default=2)
@click.option('--job-memory', default='highmem')
@click.option('--job-storage', default='10G')
def main(
    pseudobulk_dir,
    covariate_dir,
    cell_types,
    chromosomes,
    obs_csv,
    min_cells,
    cell_count_covariate,
    job_cpu,
    job_memory,
    job_storage,
):
    """Per-cell-type covariate-corrected expression Z-scores."""
    from cpg_utils.hail_batch import get_batch, image_path, output_path

    b = get_batch(name='Expression outlier Z-scores')
    cell_counts_path = output_path('cell_counts.csv')
    out_prefix = cell_counts_path.rsplit('/', 1)[0]

    count_job = b.new_python_job(name='cells per donor per cell type')
    count_job.image(image_path('scanpy'))
    count_job.cpu(2)
    count_job.storage(job_storage)
    count_job.call(count_cells, obs_csv, cell_counts_path)

    for cell_type in cell_types.split(','):
        j = b.new_python_job(name=f'Z-scores [{cell_type}]')
        j.image(image_path('scanpy'))
        j.cpu(job_cpu)
        j.memory(job_memory)
        j.storage(job_storage)
        j.depends_on(count_job)
        j.call(
            zscores_for_cell_type,
            cell_type,
            pseudobulk_dir,
            covariate_dir,
            cell_counts_path,
            chromosomes,
            min_cells,
            cell_count_covariate,
            out_prefix,
        )
    b.run(wait=False)


if __name__ == '__main__':
    main()
