#!/usr/bin/env python3
# pylint: disable=no-value-for-parameter,import-outside-toplevel,too-many-arguments,too-many-locals
"""
Step 4 of the expression outlier analysis: combine the per-cell-type OUTRIDER results into shared
(cross-cell-type) outliers, and report how well each cell type's calls are calibrated.

WHAT IT COMPUTES
----------------
One job reads every cell type's `{cell_type}.results.tsv.gz` (outrider_runner.py) and uses `zFromP`, the
negative binomial p-value on a signed normal scale.

Per cell type (calibration.tsv, cell_type_donor.tsv):
    calls at p < 0.0027 (|zFromP| > 3) relative to chance, over- against under-expression calls, calls per
    donor, and the Spearman correlation of a donor's cell count with its number of calls. The encoding
    dimension OUTRIDER used (q_used) is copied from its summary.tsv, and the counts here are checked against
    the ones it reported (agrees_with_outrider_summary; a disagreement is printed as a WARNING).
    calibration_by_band.tsv has the same measures within bands of the gene's median donor count
    (10 to 30, 30 to 100, 100 to 300, over 300), because one number per cell type hides opposite biases:
    in NK_CD56bright the calls were 0.75 of chance in the lowest band and 1.62 in the highest.

WHAT "RELATIVE TO CHANCE" CAN AND CANNOT SHOW
    Chance is 0.27% of tests. Counts are discrete, so for low counts the achievable p-values are fewer and
    a well-fitted model gives somewhat under 1, not 1. Real outliers push it above 1. A value near 1 is
    therefore reassuring but not proof of calibration; the direction ratio and the cell-count correlation
    are the more telling measures.

Across cell types, for every donor and gene:
    median_z      median zFromP over the cell types in which the donor passed the cell floor and the gene
                  passed the expression filter (that is, over the cell types with a result for the pair)
    n_cell_types  how many that is; median_z is missing below --min-cell-types (default 5)

OUTPUTS, under shared/{outrider run}/min{min cell types}ct/
    calibration.tsv            one row per cell type
    calibration_by_band.tsv    one row per cell type and expression band
    cell_type_donor.tsv        one row per cell type and donor: n_cells, calls up and down
    median_z.csv.gz            donors x genes, missing where fewer than --min-cell-types
    n_cell_types.csv.gz        donors x genes
    shared_outliers.tsv.gz     one row per donor and gene with |median_z| >= --report-threshold (default 2):
                               median_z, n_cell_types, n_same_direction (cell types with |z| > 2 on the
                               median's side), and the zFromP of every cell type
    donor_summary.tsv          per donor: genes with a median, shared outliers at |median_z| > 2, 3, 4 by
                               direction, and `global_outlier` (more outlier genes at 3 than Q3 + 1.5 x IQR,
                               as in GTEx). Flagged, not removed.
    gene_summary.tsv           per gene: donors with a median, outliers by direction at 3, controls (< 1)

median_z, shared_outliers and the donor tables are INDIVIDUAL-LEVEL DATA; with the OUTRIDER results in the
main bucket, this runs at main access level and writes there.

analysis-runner --dataset "tenk10k" --access-level "full" \
    --image australia-southeast1-docker.pkg.dev/cpg-common/images/scanpy:1.9.3 \
    --description "BioHEART shared expression outliers" \
    --output-dir "sv/expression_outliers/bioheart_n968/v1" \
    python3 shared_outliers.py \
    --outrider-dir=gs://cpg-tenk10k-main/sv/expression_outliers/bioheart_n968/v1/outrider/{outrider run} \
    --sum-counts-dir=gs://cpg-tenk10k-main/sv/expression_outliers/bioheart_n968/v1/sum_counts

where {outrider run} is the folder outrider_runner.py wrote to, e.g. autoencoder_qauto_cells30_count10.

Tested on synthetic results only (planted shared outliers recovered; medians checked against a direct
calculation).
"""

import click

USABLE_CELL_TYPES = (
    'B_intermediate,B_memory,B_naive,CD14_Mono,CD16_Mono,CD4_CTL,CD4_Naive,CD4_TCM,CD4_TEM,CD8_Naive,'
    'CD8_TCM,CD8_TEM,MAIT,NK,NK_CD56bright,Treg,cDC2,gdT'
)
P_CALL = 0.0027  # the two-sided |Z| > 3 tail of a normal
Z_CALL = 2.9999769  # the same threshold on the zFromP scale


def results_to_matrix(results):
    """OUTRIDER's long results (sampleID, geneID, zFromP) as a donors x genes float32 DataFrame."""
    import numpy as np
    import pandas as pd

    missing = {'sampleID', 'geneID', 'zFromP'} - set(results.columns)
    if missing:
        raise ValueError(f'results table lacks columns {sorted(missing)}; it has {list(results.columns)}')
    donors = pd.Categorical(results['sampleID'].astype(str))
    genes = pd.Categorical(results['geneID'].astype(str))
    if len(results) != len(donors.categories) * len(genes.categories):
        raise ValueError(
            f'{len(results):,} rows is not donors x genes '
            f'({len(donors.categories):,} x {len(genes.categories):,}): results must be written with all = TRUE',
        )
    z = np.full((len(donors.categories), len(genes.categories)), np.nan, dtype=np.float32)
    z[donors.codes, genes.codes] = results['zFromP'].to_numpy(dtype=np.float32)
    if np.isnan(z).any():
        raise ValueError('duplicated or missing donor and gene pairs, or missing zFromP values')
    return pd.DataFrame(z, index=donors.categories, columns=genes.categories)


def calibrate(z, n_cells=None):
    """Calibration of one cell type. z: donors x genes zFromP. n_cells: Series by donor, or None.

    Returns (one-row dict, per-donor DataFrame).
    """
    import numpy as np
    import pandas as pd

    values = z.to_numpy()
    up = (values > Z_CALL).sum(axis=1)
    down = (values < -Z_CALL).sum(axis=1)
    per_donor = pd.DataFrame({'individual': z.index, 'n_calls_up': up, 'n_calls_down': down})
    per_donor['n_calls'] = up + down
    expected = P_CALL * values.size
    row = {
        'n_donors': z.shape[0],
        'n_genes': z.shape[1],
        'n_calls': int(up.sum() + down.sum()),
        'calls_relative_to_chance': (up.sum() + down.sum()) / expected,
        'n_calls_up': int(up.sum()),
        'n_calls_down': int(down.sum()),
        'up_over_down': up.sum() / down.sum() if down.sum() else np.nan,
        'expected_calls_per_donor': P_CALL * z.shape[1],
        'median_calls_per_donor': float(np.median(up + down)),
        'max_calls_per_donor': int((up + down).max()),
        'n_donors_over_5x_median': int(((up + down) > 5 * max(np.median(up + down), 1)).sum()),
        'spearman_n_cells_vs_calls': np.nan,
    }
    if n_cells is not None:
        per_donor['n_cells'] = n_cells.reindex(z.index).to_numpy()
        if per_donor['n_cells'].isna().any():
            raise ValueError('donors in the OUTRIDER results have no cell count in the sum_counts file')
        row['median_cells_per_donor'] = float(per_donor['n_cells'].median())
        row['spearman_n_cells_vs_calls'] = per_donor['n_cells'].corr(per_donor['n_calls'], method='spearman')
    return row, per_donor


BANDS = ((0, 10), (10, 30), (30, 100), (100, 300), (300, float('inf')))


def calibrate_by_band(z, median_count, n_cells=None):
    """The calibrate() measures within bands of a gene's median donor count. median_count: Series by gene."""
    import pandas as pd

    median_count = median_count.reindex(z.columns)
    if median_count.isna().any():
        raise ValueError('genes without a median count')
    rows = []
    for low, high in BANDS:
        in_band = ((median_count >= low) & (median_count < high)).to_numpy()
        if not in_band.any():
            continue
        row, _ = calibrate(z.loc[:, in_band], n_cells)
        label = f'{low} to {high:g}' if high != float('inf') else f'over {low}'
        rows.append({'median_donor_count': label, **row})
    return pd.DataFrame(rows)


def check_against_summary(row, summary):
    """Compare calibrate()'s counts with the summary.tsv outrider_run.R wrote. Returns a list of disagreements."""
    pairs = (
        ('n_donors', 'n_donors'),
        ('n_genes', 'n_genes'),
        ('n_calls_up', 'n_p_lt_0.0027_up'),
        ('n_calls_down', 'n_p_lt_0.0027_down'),
    )
    return [
        f'{ours} is {row[ours]:,} here and {int(summary[theirs]):,} in the OUTRIDER summary'
        for ours, theirs in pairs
        if theirs in summary and int(summary[theirs]) != int(row[ours])
    ]


def combine(z_by_cell_type, min_cell_types=5, report_threshold=2.0):
    """Median zFromP across cell types.

    z_by_cell_type: {cell type: donors x genes DataFrame}; donors and genes may differ between cell types.
    Returns (median_z, n_cell_types, shared_outliers, donor_summary, gene_summary). Pure: no I/O.
    """
    import warnings

    import numpy as np
    import pandas as pd

    cell_types = list(z_by_cell_type)
    donors = sorted(set().union(*(z.index for z in z_by_cell_type.values())))
    genes = sorted(set().union(*(z.columns for z in z_by_cell_type.values())))
    donor_pos = pd.Series(np.arange(len(donors)), index=donors)
    gene_pos = pd.Series(np.arange(len(genes)), index=genes)
    cube = np.full((len(cell_types), len(donors), len(genes)), np.nan, dtype=np.float32)
    for i, cell_type in enumerate(cell_types):
        z = z_by_cell_type[cell_type]
        cube[i][np.ix_(donor_pos[z.index].to_numpy(), gene_pos[z.columns].to_numpy())] = z.to_numpy()

    n = (~np.isnan(cube)).sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)  # all-missing pairs
        median = np.nanmedian(cube, axis=0)
    median[n < min_cell_types] = np.nan
    median_z = pd.DataFrame(median, index=donors, columns=genes)
    n_cell_types = pd.DataFrame(n, index=donors, columns=genes)

    # ---- long table of the pairs worth looking at ----
    d_idx, g_idx = np.nonzero(np.abs(np.nan_to_num(median)) >= report_threshold)
    per_ct = cube[:, d_idx, g_idx]  # cell types x pairs
    side = np.sign(median[d_idx, g_idx])
    with np.errstate(invalid='ignore'):
        same = ((per_ct * side) > 2).sum(axis=0)
    shared = pd.DataFrame(
        {
            'individual': np.asarray(donors, dtype=object)[d_idx],
            'gene': np.asarray(genes, dtype=object)[g_idx],
            'median_z': median[d_idx, g_idx],
            'direction': np.where(side > 0, 'over', 'under'),
            'n_cell_types': n[d_idx, g_idx],
            'n_same_direction': same,
        },
    )
    for i, cell_type in enumerate(cell_types):
        shared[f'z_{cell_type}'] = per_ct[i]
    shared = shared.sort_values('median_z', key=np.abs, ascending=False).reset_index(drop=True)

    # ---- per donor ----
    has = ~np.isnan(median)
    filled = np.nan_to_num(median)
    donor_summary = pd.DataFrame({'individual': donors, 'n_genes_with_median': has.sum(axis=1)})
    donor_summary['n_cell_types_present'] = [
        sum(d in z_by_cell_type[c].index for c in cell_types) for d in donors
    ]
    for t in (2, 3, 4):
        donor_summary[f'n_over_{t}'] = (filled > t).sum(axis=1)
        donor_summary[f'n_under_{t}'] = (filled < -t).sum(axis=1)
    n3 = donor_summary['n_over_3'] + donor_summary['n_under_3']
    tested = donor_summary['n_genes_with_median'] > 0
    q1, q3 = np.percentile(n3[tested], [25, 75]) if tested.any() else (0, 0)
    donor_summary['global_outlier'] = tested & (n3 > q3 + 1.5 * (q3 - q1))

    # ---- per gene ----
    gene_summary = pd.DataFrame(
        {
            'gene': genes,
            'n_cell_types_with_gene': [sum(g in z_by_cell_type[c].columns for c in cell_types) for g in genes],
            'n_donors_with_median': has.sum(axis=0),
            'n_over_3': (filled > 3).sum(axis=0),
            'n_under_3': (filled < -3).sum(axis=0),
            'n_controls_abs_lt_1': (has & (np.abs(filled) < 1)).sum(axis=0),
        },
    )
    return median_z, n_cell_types, shared, donor_summary, gene_summary


def run(outrider_dir, sum_counts_dir, cell_types, min_cell_types, report_threshold, out):
    """Read every cell type's results, write the calibration and shared-outlier tables."""
    import os

    import pandas as pd

    from cpg_utils import to_path

    z_by_cell_type, calibration, per_donor_all, bands_all = {}, [], [], []
    for cell_type in cell_types:
        path = f'{outrider_dir}/{cell_type}.results.tsv.gz'
        if not to_path(path).exists():
            raise FileNotFoundError(f'no OUTRIDER results for {cell_type}: {path}')
        to_path(path).copy('results.tsv.gz')
        results = pd.read_csv(
            'results.tsv.gz',
            sep='\t',
            usecols=lambda c: c in ('sampleID', 'geneID', 'zFromP', 'rawcounts'),
            dtype={'sampleID': 'category', 'geneID': 'category', 'zFromP': 'float32'},
        )
        os.remove('results.tsv.gz')
        z = results_to_matrix(results)
        # the median over kept donors of the gene's summed count: the statistic outrider_run.R filtered on
        median_count = None
        if 'rawcounts' in results.columns:
            median_count = results.groupby('geneID', observed=True)['rawcounts'].median()
            median_count.index = median_count.index.astype(str)
        del results
        n_cells = None
        if sum_counts_dir:
            with to_path(f'{sum_counts_dir}/{cell_type}/{cell_type}_chr22_sum_counts.csv.gz').open('rb') as handle:
                counts = pd.read_csv(handle, compression='gzip', usecols=['individual', 'n_cells'])
            n_cells = counts.set_index(counts['individual'].astype(str))['n_cells']
        row, per_donor = calibrate(z, n_cells)
        # what OUTRIDER itself reported for this cell type: the settings used, and a check on the counts above
        summary_path = to_path(f'{outrider_dir}/{cell_type}.summary.tsv')
        if summary_path.exists():
            with summary_path.open() as handle:
                summary = pd.read_csv(handle, sep='\t').iloc[0]
            for key in ('outrider_version', 'q_used', 'fit_minutes'):
                row[key] = summary.get(key)
            problems = check_against_summary(row, summary)
            row['agrees_with_outrider_summary'] = not problems
            for problem in problems:
                print(f'WARNING {cell_type}: {problem}', flush=True)
        else:
            print(f'WARNING {cell_type}: no summary.tsv, so q_used is unknown and the counts are unchecked')
        calibration.append({'cell_type': cell_type, **row})
        if median_count is not None:
            bands = calibrate_by_band(z, median_count, n_cells)
            bands.insert(0, 'cell_type', cell_type)
            bands_all.append(bands)
        else:
            print(f'WARNING {cell_type}: results have no rawcounts column, so no calibration by expression band')
        per_donor.insert(0, 'cell_type', cell_type)
        per_donor_all.append(per_donor)
        z_by_cell_type[cell_type] = z
        print(f'{cell_type}: {z.shape[0]:,} donors x {z.shape[1]:,} genes', flush=True)

    calibration = pd.DataFrame(calibration)
    print(calibration.round(3).to_string(index=False), flush=True)
    calibration.to_csv(out['calibration'], sep='\t', index=False)
    pd.concat(per_donor_all).to_csv(out['cell_type_donor'], sep='\t', index=False)
    bands = pd.concat(bands_all) if bands_all else pd.DataFrame()
    shown = ['cell_type', 'median_donor_count', 'n_genes', 'calls_relative_to_chance', 'up_over_down']
    if len(bands):
        print(bands[shown + ['spearman_n_cells_vs_calls']].round(2).to_string(index=False), flush=True)
    bands.to_csv(out['calibration_by_band'], sep='\t', index=False)

    median_z, n_cell_types, shared, donor_summary, gene_summary = combine(
        z_by_cell_type,
        min_cell_types,
        report_threshold,
    )
    n_pairs = int(median_z.notna().to_numpy().sum())
    print(f'{len(median_z):,} donors, {median_z.shape[1]:,} genes, {n_pairs:,} pairs with a median')
    for t in (2, 3, 4):
        over, under = donor_summary[f'n_over_{t}'].sum(), donor_summary[f'n_under_{t}'].sum()
        print(f'|median z| > {t}: {over:,} over, {under:,} under')
    print(f'global outlier donors: {int(donor_summary["global_outlier"].sum())}')
    print(donor_summary.describe().T.to_string())

    median_z.to_csv(out['median_z'], index_label='individual', float_format='%.4f', compression='gzip')
    n_cell_types.to_csv(out['n_cell_types'], index_label='individual', compression='gzip')
    shared.to_csv(out['shared_outliers'], sep='\t', index=False, float_format='%.4f', compression='gzip')
    donor_summary.to_csv(out['donor_summary'], sep='\t', index=False)
    gene_summary.to_csv(out['gene_summary'], sep='\t', index=False)


OUTPUTS = {
    'calibration': 'calibration.tsv',
    'calibration_by_band': 'calibration_by_band.tsv',
    'cell_type_donor': 'cell_type_donor.tsv',
    'median_z': 'median_z.csv.gz',
    'n_cell_types': 'n_cell_types.csv.gz',
    'shared_outliers': 'shared_outliers.tsv.gz',
    'donor_summary': 'donor_summary.tsv',
    'gene_summary': 'gene_summary.tsv',
}


@click.command()
@click.option('--outrider-dir', required=True, help='GCS dir of {cell_type}.results.tsv.gz from one OUTRIDER run')
@click.option('--sum-counts-dir', default=None, help='GCS sum_counts dir, for cells per donor [optional]')
@click.option('--cell-types', default=USABLE_CELL_TYPES, help='Comma-separated cell types [default: the 18 usable]')
@click.option('--min-cell-types', default=5, show_default=True, help='Cell types needed for a median')
@click.option('--report-threshold', default=2.0, show_default=True, help='|median z| for the long outlier table')
@click.option('--job-cpu', default=8, show_default=True)
@click.option('--job-memory', default='standard', show_default=True)
@click.option('--job-storage', default='20G', show_default=True)
def main(
    outrider_dir,
    sum_counts_dir,
    cell_types,
    min_cell_types,
    report_threshold,
    job_cpu,
    job_memory,
    job_storage,
):
    """Shared expression outliers across cell types, and per-cell-type calibration."""
    from cpg_utils.hail_batch import get_batch, image_path, output_path

    outrider_dir = outrider_dir.rstrip('/')
    run_name = outrider_dir.rsplit('/', 1)[-1]
    out = {
        key: output_path(f'shared/{run_name}/min{min_cell_types}ct/{name}') for key, name in OUTPUTS.items()
    }
    b = get_batch(name='Expression outliers: shared outliers')
    j = b.new_python_job(name='shared outliers')
    j.image(image_path('scanpy'))
    j.cpu(job_cpu)
    j.memory(job_memory)
    j.storage(job_storage)
    j.call(run, outrider_dir, sum_counts_dir, cell_types.split(','), min_cell_types, report_threshold, out)
    b.run(wait=False)


if __name__ == '__main__':
    main()
