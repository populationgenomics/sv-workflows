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
    4. divide each residual by an SD that depends on the donor's cell count: that is the Z-score.
       A pseudobulk value is a mean over cells, so its variance is (between-donor variance) +
       (within-donor variance) / (cell count). Both terms are estimated per gene. With one SD per gene
       instead ("plain" Z), donors with few cells collect most of the outliers: in the first BioHEART
       run the correlation between cell count and outlier genes per donor was -0.75 to -0.93

The pseudobulk values are NOT rank-transformed (that happens later, in get_cis_numpy_files.py, and is
not used here), so the tails that outlier calling depends on are intact.

A cell type in which fewer than --min-donors donors pass the cell-count floor is skipped: its job
succeeds, writes only a run summary saying so, and no Z-scores. Z-scores from a few dozen donors are too
unstable to call outliers from.

No donor is removed for having too many outlier genes. The per-donor counts are written so that
"global outlier" donors are identified and dropped downstream, where the threshold can be seen.

Outputs, under `{output-dir}`:

    cell_counts.{label column}.csv               individual, cpg_id, cell_type, n_cells (all cell types);
                                                 reused by later runs into the same output dir
    zscores/{cell_type}_zscores.csv.gz           donors x genes, cell-count-aware Z-scores to 4 decimals
    zscores_plain/{cell_type}_zscores.csv.gz     the same with one SD per gene, for comparison only
    diagnostics/{cell_type}_donor_summary.csv    per donor: n_cells, n_genes, n_abs_z_gt2/3/4, and the
                                                 covariates, to check outlier counts against them
    diagnostics/{cell_type}_gene_summary.csv     per gene: mean, residual SD, R2 of the covariates,
                                                 skewness, n_z_gt3, n_z_lt_minus3
    diagnostics/{cell_type}_run_summary.json     status (ok or skipped), donor and gene counts at each filter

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
# The per-cell-type AnnData files the pseudobulk was built from are split by the scPred label: in
# ASDC_chr1.h5ad all 1,133 cells have wg2_scpred_prediction == 'ASDC', but only 531 of them are 'ASDC' in
# wg2_azimuth_predicted_celltype_l2. Counting by the Azimuth column gives the wrong cells per donor.
CELL_TYPE_COL = 'wg2_scpred_prediction'
DROPLET_COL = 'MajoritySinglet_DropletType'
ID_COLS = ['individual', 'cpg_id']  # obs columns that may hold the donor ID used in the pseudobulk
Z_THRESHOLDS = (2, 3, 4)
ALL_CELL_TYPES = (
    'ASDC,B_intermediate,B_memory,B_naive,CD14_Mono,CD16_Mono,CD4_CTL,CD4_Naive,CD4_Proliferating,CD4_TCM,'
    'CD4_TEM,CD8_Naive,CD8_Proliferating,CD8_TCM,CD8_TEM,HSPC,ILC,MAIT,NK,NK_CD56bright,NK_Proliferating,'
    'Plasmablast,Treg,cDC1,cDC2,dnT,gdT,pDC'
)


def compute_zscores(expr, covariates, n_cells, min_cells, cell_count_covariate=False, min_donors=50):
    """Covariate-corrected Z-scores for one cell type.

    expr:        DataFrame, donors x genes, indexed by donor ID
    covariates:  DataFrame of numeric covariates, indexed by donor ID
    n_cells:     Series of cell counts for this cell type, indexed by donor ID
    Returns (z, z_plain, donor_summary, gene_summary, run_summary). z is scaled by a variance that
    depends on each donor's cell count; z_plain uses one SD per gene. Pure: no I/O.
    When fewer than min_donors donors pass the cell-count floor, the four tables are None and
    run_summary['status'] says so: a rare cell type is skipped, not treated as an error.
    """
    import numpy as np
    import pandas as pd

    for name, index in [('pseudobulk', expr.index), ('covariates', covariates.index), ('cell counts', n_cells.index)]:
        if index.duplicated().any():
            raise ValueError(f'duplicate donor IDs in the {name}: {list(index[index.duplicated()][:5])}')

    summary = {'n_donors_pseudobulk': int(expr.shape[0]), 'n_genes_pseudobulk': int(expr.shape[1])}

    donors = expr.index.intersection(covariates.index)
    summary['n_donors_with_covariates'] = int(len(donors))
    donors = donors.intersection(n_cells.index)
    summary['n_donors_with_cell_count'] = int(len(donors))
    donors = donors[(n_cells.loc[donors] >= min_cells).to_numpy()]
    summary['min_cells'] = int(min_cells)
    summary['n_donors_kept'] = int(len(donors))
    summary['min_donors'] = int(min_donors)
    if len(donors) < min_donors:
        summary['status'] = f'skipped: {len(donors)} donors have >= {min_cells} cells, fewer than {min_donors}'
        return None, None, None, None, summary
    summary['status'] = 'ok'

    expr = expr.loc[donors]
    non_numeric = [c for c in covariates.columns if not pd.api.types.is_numeric_dtype(covariates[c])]
    if non_numeric:
        raise ValueError(f'covariates must be numeric; these are not: {non_numeric}')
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
    z_plain = resid / resid_sd

    # Cell-count-aware scaling. A pseudobulk value is a mean over the donor's cells, so its variance is
    #     var(donor i, gene g) = between_g + within_g / n_cells_i
    # (real differences between donors, plus the sampling noise of averaging n cells). One SD per gene
    # ignores the second term, so donors with few cells are called outliers for being noisy. Both terms
    # are estimated per gene by least squares of the squared residuals on [1, 1 / n_cells], kept
    # non-negative, and each residual is divided by its own donor's SD.
    w = 1.0 / n_cells.loc[donors].to_numpy(dtype=float)
    r2 = resid**2
    w_c = w - w.mean()
    within = (w_c[:, None] * r2).sum(axis=0) / (w_c**2).sum()
    between = r2.mean(axis=0) - within * w.mean()
    neg_within = within < 0  # no sign of sampling noise: fall back to one variance for every donor
    within[neg_within] = 0.0
    between[neg_within] = r2.mean(axis=0)[neg_within]
    neg_between = between < 0  # all sampling noise: variance proportional to 1 / n_cells
    between[neg_between] = 0.0
    within[neg_between] = ((w[:, None] * r2).sum(axis=0) / (w**2).sum())[neg_between]
    z = resid / np.sqrt(between[None, :] + within[None, :] * w[:, None])
    z = z / np.sqrt((z**2).sum(axis=0) / dof)  # unit variance per gene, same convention as z_plain

    total_ss = ((y - y.mean(axis=0)) ** 2).sum(axis=0)
    w_median = float(np.median(w))
    gene_summary = pd.DataFrame(
        {
            'gene': genes,
            'mean_expr': y.mean(axis=0),
            'residual_sd': resid_sd,
            'r2_covariates': 1 - (resid**2).sum(axis=0) / total_ss,
            'var_between_donors': between,
            'var_within_per_cell': within,
            # share of a typical donor's variance that is sampling noise from its cell count
            'frac_var_sampling_at_median_cells': within * w_median / (between + within * w_median),
            # sparse expression gives a long upper tail: many Z > 3, no Z < -3, large positive skew
            'skewness': (z**3).mean(axis=0),
            'n_z_gt3': (z > 3).sum(axis=0),
            'n_z_lt_minus3': (z < -3).sum(axis=0),
            'plain_n_z_gt3': (z_plain > 3).sum(axis=0),
            'plain_n_z_lt_minus3': (z_plain < -3).sum(axis=0),
        },
    )

    donor_summary = pd.DataFrame({'individual': donors, 'n_cells': n_cells.loc[donors].to_numpy()})
    donor_summary['n_genes'] = len(genes)
    for t in Z_THRESHOLDS:
        donor_summary[f'n_abs_z_gt{t}'] = (np.abs(z) > t).sum(axis=1)
    donor_summary['plain_n_abs_z_gt3'] = (np.abs(z_plain) > 3).sum(axis=1)
    donor_summary = donor_summary.join(cov.reset_index(drop=True))

    for t in Z_THRESHOLDS:
        summary[f'n_abs_z_gt{t}'] = int((np.abs(z) > t).sum())
    summary['expected_abs_z_gt3_if_normal'] = round(0.0027 * z.size, 1)
    summary['median_frac_var_sampling_at_median_cells'] = float(
        gene_summary['frac_var_sampling_at_median_cells'].median(),
    )
    # the same four numbers for the cell-count-aware Z (no prefix) and the one-SD-per-gene Z (plain_)
    for prefix, zz, col in [('', z, 'n_abs_z_gt3'), ('plain_', z_plain, 'plain_n_abs_z_gt3')]:
        summary[f'{prefix}n_z_gt3'] = int((zz > 3).sum())
        summary[f'{prefix}n_z_lt_minus3'] = int((zz < -3).sum())
        summary[f'{prefix}median_outlier_genes_per_donor_abs_z_gt3'] = float(donor_summary[col].median())
        # negative: donors with fewer cells have more outlier genes, i.e. cell count drives outlier calls
        summary[f'{prefix}spearman_n_cells_vs_outlier_genes'] = float(
            donor_summary['n_cells'].corr(donor_summary[col], method='spearman'),
        )

    index = pd.Index(donors, name='individual')
    z = pd.DataFrame(z, index=index, columns=genes)
    z_plain = pd.DataFrame(z_plain, index=index, columns=genes)
    return z, z_plain, donor_summary, gene_summary, summary


def count_cells(obs_csv, out_path, cell_type_col=CELL_TYPE_COL, chunksize=1_000_000):
    """Cells per (donor, cell type) from the concatenated obs table, streamed in chunks.

    Both donor ID columns (`individual` and `cpg_id`) are kept when present, because which of them
    matches the pseudobulk row names is checked against the data in zscores_for_cell_type.
    """
    import pandas as pd

    header = pd.read_csv(obs_csv, nrows=0).columns
    id_cols = [c for c in ID_COLS if c in header]
    if not id_cols or cell_type_col not in header:
        raise ValueError(f'{obs_csv} needs {cell_type_col} and one of {ID_COLS}; it has {list(header)}')
    usecols = id_cols + [cell_type_col] + ([DROPLET_COL] if DROPLET_COL in header else [])
    counts = None
    for chunk in pd.read_csv(obs_csv, usecols=usecols, chunksize=chunksize, dtype=str):
        if DROPLET_COL in chunk:
            chunk = chunk[chunk[DROPLET_COL] == 'singlet']
        part = chunk.groupby(id_cols + [cell_type_col], dropna=False).size()
        counts = part if counts is None else counts.add(part, fill_value=0)
    counts = counts.astype(int).rename('n_cells').reset_index().rename(columns={cell_type_col: 'cell_type'})
    counts = counts.dropna(subset=['cell_type'])
    # the association uses underscores in cell-type names; make sure the obs labels match
    counts['cell_type'] = counts['cell_type'].str.replace(' ', '_')
    counts.to_csv(out_path, index=False)
    print(f'{len(counts):,} (donor, cell type) rows -> {out_path}')


def cell_counts_for(counts, cell_type, donor_ids):
    """Cell counts of one cell type, keyed by whichever obs ID column matches the pseudobulk donors.

    Two different things can leave a pseudobulk donor without a count, and only the first is an error:
      - the obs ID column uses another ID scheme: checked against the donors of ALL cell types
      - the donor has no cell of THIS cell type in the obs table. The pseudobulk was built from AnnData
        objects that are no longer available, and the obs table does not reproduce their cells exactly,
        so a donor with a handful of cells there can have none here. Such donors get no count and are
        dropped by the cell-count floor; the run summary reports how many.
    """
    best_col, best_overlap = None, -1
    for col in [c for c in ID_COLS if c in counts.columns]:
        overlap = int(donor_ids.isin(counts[col].dropna().unique()).sum())
        print(f'obs column {col!r}: {overlap} of {len(donor_ids)} pseudobulk donors are in the obs table')
        if overlap > best_overlap:
            best_col, best_overlap = col, overlap
    if best_overlap < 0.9 * len(donor_ids):
        raise ValueError(
            f'only {best_overlap} of {len(donor_ids)} pseudobulk donors are in the obs table under any ID column. '
            f'Pseudobulk IDs look like {list(donor_ids[:3])}; obs {best_col} IDs like {list(counts[best_col][:3])}',
        )
    counts = counts[counts['cell_type'] == cell_type].dropna(subset=[best_col])
    if counts.empty:
        raise ValueError(f'no cell counts for {cell_type}')
    n_cells = counts.groupby(best_col)['n_cells'].sum()
    n_without = int((~donor_ids.isin(n_cells.index)).sum())
    print(f'{n_without} of {len(donor_ids)} pseudobulk donors have no {cell_type} cell in the obs table')
    return n_cells, best_col


def zscores_for_cell_type(
    cell_type,
    pseudobulk_dir,
    covariate_dir,
    cell_counts_path,
    chromosomes,
    min_cells,
    cell_count_covariate,
    min_donors,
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
    counts = pd.read_csv(cell_counts_path, dtype={c: str for c in ID_COLS})
    if cell_type not in set(counts['cell_type']):
        raise ValueError(f'no cell counts for {cell_type}: obs labels are {sorted(counts["cell_type"].unique())}')
    n_cells, id_col = cell_counts_for(counts, cell_type, expr.index)

    z, z_plain, donor_summary, gene_summary, summary = compute_zscores(
        expr,
        covariates,
        n_cells,
        min_cells,
        cell_count_covariate,
        min_donors,
    )
    summary['cell_type'] = cell_type
    summary['obs_id_column'] = id_col
    print(json.dumps(summary, indent=2))
    # written for skipped cell types too, so every cell type leaves a record of what happened
    pd.Series(summary).to_json(f'{out_prefix}/diagnostics/{cell_type}_run_summary.json', indent=2)
    if z is None:
        print(f'{cell_type}: {summary["status"]}. No Z-scores written.')
        return

    z.round(4).to_csv(f'{out_prefix}/zscores/{cell_type}_zscores.csv.gz')
    z_plain.round(4).to_csv(f'{out_prefix}/zscores_plain/{cell_type}_zscores.csv.gz')
    donor_summary.to_csv(f'{out_prefix}/diagnostics/{cell_type}_donor_summary.csv', index=False)
    gene_summary.to_csv(f'{out_prefix}/diagnostics/{cell_type}_gene_summary.csv', index=False)


@click.command()
@click.option('--pseudobulk-dir', required=True, help='GCS dir of {cell_type}/{cell_type}_chr{N}_pseudobulk.csv')
@click.option('--covariate-dir', required=True, help='GCS dir of {cell_type}_covariates.csv')
@click.option('--cell-types', default=ALL_CELL_TYPES, help='Comma-separated cell types [default: all 28]')
@click.option('--chromosomes', default=','.join(str(i) for i in range(1, 23)), show_default=True)
@click.option('--obs-csv', default=OBS_CSV, show_default=True, help='Concatenated AnnData obs table')
@click.option(
    '--cell-type-col',
    default=CELL_TYPE_COL,
    show_default=True,
    help='obs column holding the cell-type label the pseudobulk was split by',
)
@click.option('--min-cells', default=30, show_default=True, help='Drop a donor from a cell type below this')
@click.option(
    '--min-donors',
    default=50,
    show_default=True,
    help='Skip a cell type when fewer donors than this pass --min-cells',
)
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
    cell_type_col,
    min_cells,
    min_donors,
    cell_count_covariate,
    job_cpu,
    job_memory,
    job_storage,
):
    """Per-cell-type covariate-corrected expression Z-scores."""
    from cpg_utils import to_path
    from cpg_utils.hail_batch import get_batch, image_path, output_path

    b = get_batch(name='Expression outlier Z-scores')
    # named by label column, so a table counted from another column is never reused by mistake
    cell_counts_path = output_path(f'cell_counts.{cell_type_col}.csv')
    out_prefix = cell_counts_path.rsplit('/', 1)[0]

    # the cell-count table does not depend on any option but --obs-csv, so a rerun reuses it
    count_job = None
    if to_path(cell_counts_path).exists():
        print(f'reusing {cell_counts_path}')
    else:
        count_job = b.new_python_job(name='cells per donor per cell type')
        count_job.image(image_path('scanpy'))
        count_job.cpu(2)
        count_job.storage(job_storage)
        count_job.call(count_cells, obs_csv, cell_counts_path, cell_type_col)

    for cell_type in cell_types.split(','):
        j = b.new_python_job(name=f'Z-scores [{cell_type}]')
        j.image(image_path('scanpy'))
        j.cpu(job_cpu)
        j.memory(job_memory)
        j.storage(job_storage)
        if count_job:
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
            min_donors,
            out_prefix,
        )
    b.run(wait=False)


if __name__ == '__main__':
    main()
