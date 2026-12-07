#!/usr/bin/env python3
# pylint: disable=no-value-for-parameter,import-outside-toplevel,too-many-arguments,too-many-locals
"""
Step 3 of the expression outlier analysis: OUTRIDER, one job per cell type, on the summed raw counts that
gene_expression_stats.py wrote.

WHY A COUNT MODEL
-----------------
Z-scores of the pseudobulk (the per-donor mean of ln(1 + CPM)) are biased in a direction that depends on
both expression level and cell count: sparse genes give spurious over-expression outliers, and
well-expressed genes in cell types with few cells per donor give spurious under-expression outliers. Both
come from averaging log-transformed sparse counts. OUTRIDER models the summed counts with a negative
binomial distribution, which has neither problem, and returns a p-value and Z-score per donor and gene.

WHAT DIFFERS FROM STEP 2
------------------------
- Confounders are learned from the counts by OUTRIDER's autoencoder. It takes no known covariates, so
  sex, age, genotype PCs and RNA PCs are not in the model.
- The donor floor uses the exact cell counts in the sum_counts files, not the obs table.
- Genes are kept when the median donor has at least --min-median-count summed counts.

THE IMAGE
---------
The default is the existing CPG image, `cpg-common/images/outrider` (config key `outrider`), which has
R 4.3.1 and OUTRIDER 1.18.1. --r-image overrides it. OUTRIDER 1.26.2 changed how the encoding dimension
is chosen (optimal hard thresholding in place of a rule of thumb that gives about 156 for 950 donors);
outrider_run.R computes it that way itself, so `--q auto` behaves the same with either version.

analysis-runner --dataset "tenk10k" --access-level "full" \
    --description "BioHEART OUTRIDER" \
    --output-dir "sv/expression_outliers/bioheart_n968/v1" \
    python3 outrider_runner.py \
    --sum-counts-dir=gs://cpg-tenk10k-main/sv/expression_outliers/bioheart_n968/v1/sum_counts \
    --cell-types=NK_CD56bright --implementation=pca

Run one small cell type first (as above): the job is tested on synthetic counts with OUTRIDER 1.18.1
and 1.28.1, not on real data.
"""

import os

import click

USABLE_CELL_TYPES = (
    'B_intermediate,B_memory,B_naive,CD14_Mono,CD16_Mono,CD4_CTL,CD4_Naive,CD4_TCM,CD4_TEM,CD8_Naive,'
    'CD8_TCM,CD8_TEM,MAIT,NK,NK_CD56bright,Treg,cDC2,gdT'
)
OUTPUTS = {'results': 'results.tsv.gz', 'summary': 'summary.tsv', 'ods': 'ods.rds'}


def build_command(r_source, files, out, min_cells, min_median_count, implementation, q, cores):
    """Bash for one cell type's job. `files` are the localised sum_counts paths, `out` maps OUTPUTS keys to paths."""
    file_list = '\n'.join(str(f) for f in files)
    return (
        'set -euo pipefail\n'
        'Rscript -e \'for (p in c("OUTRIDER", "data.table", "BiocParallel")) '
        'if (!requireNamespace(p, quietly = TRUE)) stop("this image has no R package ", p)\'\n'
        # work on the job's storage volume, not the container's small root filesystem: the results table and
        # the fitted object are large, and R's temporary files go wherever TMPDIR points
        'mkdir -p "${BATCH_TMPDIR}/work" && cd "${BATCH_TMPDIR}/work" && export TMPDIR="${BATCH_TMPDIR}/work"\n'
        f"cat > outrider_run.R <<'__R_EOF__'\n{r_source}\n__R_EOF__\n"
        # unquoted delimiter: Batch gives input paths as ${BATCH_TMPDIR}/..., which the shell must expand
        f'cat > files.txt <<__LIST_EOF__\n{file_list}\n__LIST_EOF__\n'
        f'Rscript outrider_run.R files.txt out {min_cells} {min_median_count} {implementation} {q} {cores}\n'
        + ''.join(f'mv out.{suffix} {out[key]}\n' for key, suffix in OUTPUTS.items())
    )


@click.command()
@click.option('--sum-counts-dir', required=True, help='GCS dir of {cell_type}/{cell_type}_chr{N}_sum_counts.csv.gz')
@click.option('--r-image', default=None, help='Image with R and OUTRIDER [default: the CPG outrider image]')
@click.option('--cell-types', default=USABLE_CELL_TYPES, help='Comma-separated cell types [default: the 18 usable]')
@click.option('--chromosomes', default=','.join(str(i) for i in range(1, 23)), show_default=True)
@click.option('--min-cells', default=30, show_default=True, help='Drop a donor from a cell type below this')
@click.option(
    '--min-median-count',
    default=10.0,
    show_default=True,
    help='Keep a gene when the median kept donor has at least this many summed counts',
)
@click.option(
    '--implementation',
    default='autoencoder',
    show_default=True,
    type=click.Choice(['autoencoder', 'pca']),
    help='OUTRIDER confounder control. Use autoencoder for results; pca is only a fast check that the job runs',
)
@click.option(
    '--q',
    default='auto',
    show_default=True,
    help="Encoding dimension (number of hidden factors), or 'auto' for optimal hard thresholding",
)
@click.option('--job-cpu', default=16, show_default=True)
@click.option('--job-memory', default='highmem', show_default=True)
@click.option('--job-storage', default='20G', show_default=True)
def main(
    sum_counts_dir,
    r_image,
    cell_types,
    chromosomes,
    min_cells,
    min_median_count,
    implementation,
    q,
    job_cpu,
    job_memory,
    job_storage,
):
    """OUTRIDER expression outliers, one job per cell type."""
    from cpg_utils import to_path
    from cpg_utils.hail_batch import get_batch, image_path, output_path

    if q != 'auto' and not q.isdigit():
        raise click.BadParameter("--q must be 'auto' or a whole number")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'outrider_run.R'), encoding='utf-8') as handle:
        r_source = handle.read()

    r_image = r_image or image_path('outrider')
    print(f'image: {r_image}')
    b = get_batch(name='Expression outliers: OUTRIDER')
    n_jobs = 0
    for cell_type in cell_types.split(','):
        # one folder per setting, so runs with different filters or implementations sit side by side
        tag = f'{implementation}_q{q}_cells{min_cells}_count{min_median_count:g}'
        destinations = {
            key: output_path(f'outrider/{tag}/{cell_type}.{suffix}') for key, suffix in OUTPUTS.items()
        }
        if to_path(destinations['results']).exists():
            print(f'{cell_type}: results exist, skipped')
            continue
        j = b.new_job(name=f'OUTRIDER [{cell_type}]')
        j.image(r_image)
        j.cpu(job_cpu)
        j.memory(job_memory)
        j.storage(job_storage)
        files = [
            b.read_input(f'{sum_counts_dir}/{cell_type}/{cell_type}_chr{chrom}_sum_counts.csv.gz')
            for chrom in chromosomes.split(',')
        ]
        out = {key: j[key] for key in OUTPUTS}
        j.command(build_command(r_source, files, out, min_cells, min_median_count, implementation, q, job_cpu))
        # results last: its existence marks the cell type as done
        for key in ('summary', 'ods', 'results'):
            b.write_output(j[key], destinations[key])
        n_jobs += 1
    print(f'{n_jobs} jobs submitted')
    if n_jobs:
        b.run(wait=False)


if __name__ == '__main__':
    main()
