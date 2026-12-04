#!/usr/bin/env python3
# pylint: disable=no-value-for-parameter
"""
Step 1 of the expression outlier analysis: the rare SV set of ONE cohort and who carries each SV.

Frequencies are recomputed in the job, so they describe exactly the samples in the VCF (or in
`--sample-id-file`, when given). Autosomes only. Two kinds of record are kept, and they need different
definitions of "rare" and of "carrier":

BIALLELIC SVs (FILTER == PASS)
    Genotypes are meaningful. Rare site: AC > 0 and AF < --max-af (default 0.01), from
    `bcftools +fill-tags`. Carrier: any genotype with an ALT allele. Sites where the ALT allele is the
    common one (AF > 0.99) are not treated as rare.

MULTIALLELIC CNVs (FILTER == MULTIALLELIC)
    GT is not meaningful; the call is the copy number in FORMAT/CN. There is no single ALT allele, so
    rarity is defined per COPY STATE: a sample is a carrier when its copy number is not the site's most
    common one AND fewer than --max-af of the called samples share it. A site is kept when it has at
    least one such carrier. This covers a CNV that is rare altogether and also a rare copy state at a
    common CNV (e.g. CN = 6 where nearly everyone has 2 to 4). The site table gives the full copy-state
    counts and the fraction of samples off the most common state, so either kind can be selected later.
    Note the threshold is a fraction of SAMPLES here and of ALLELES for biallelic SVs.

Outputs, under `{output-dir}/{cohort}`:

    .rare_sites.tsv.gz     one row per rare SV: coordinates, class, AC/AN/AF, F_MISSING and ALT (which
                           carries the mobile element class, e.g. <INS:ME:ALU>; SVTYPE is just INS), plus,
                           when the VCF has them: SVLEN, ALGORITHMS, EVIDENCE, NCR, the site quality flags,
                           the CPX/CTX placement fields, the gnomAD-SV v4.1 frequency of the matched site,
                           and the svtk PREDICTED_* gene consequences
    .rare_carriers.tsv.gz  one row per (SV, carrier): ID, sample, GT, plus the per-genotype quality and
                           evidence fields (GQ, SL, EV, RD_CN, RD_GQ, PE_GT, PE_GQ, SR_GT, SR_GQ) when the
                           VCF has them
    .rare_missing.tsv.gz   one row per (SV, sample) with a no-call genotype: ID, sample, GT. These samples
                           are left out of the non-carrier group instead of counted as non-carriers.
                           GATK-SV sets genotypes that fail its quality filter to no-call, so some are
                           carriers whose call was filtered. A half-called carrier (./1) is in this table
                           and in the carrier table; non-carriers = samples - carriers - missing
    .rare_cnv_sites.tsv.gz     one row per multiallelic CNV with a rare copy state: coordinates and the
                               same optional INFO fields, plus n_called, n_missing, modal_cn, cn_counts
                               (e.g. 1:3,2:950,3:15), nonmodal_freq and n_rare_carriers
    .rare_cnv_carriers.tsv.gz  one row per (CNV, sample with a rare copy state): ID, sample, CN, the
                               per-genotype depth fields (CNQ, RD_CN, RD_GQ, ECN) when present, then
                               modal_cn and cn_freq (the fraction of called samples with that copy state)
    .rare_cnv_missing.tsv.gz   one row per (CNV, sample) with no copy number, for the kept CNVs
    .samples.txt           the samples the frequencies were computed over (the denominator)

Nothing is filtered on missingness or genotype quality here: F_MISSING and the per-carrier FORMAT
fields are exported so those thresholds are set in the downstream analysis.

THE CARRIER AND MISSING TABLES ARE INDIVIDUAL-LEVEL DATA. They are written to the dataset's main
bucket and must not leave the analysis environment.

analysis-runner --dataset "tenk10k-sv" --access-level "test" \
    --description "BioHEART rare SV carriers" \
    --output-dir "pub-analysis/expression_outliers/rare_sv/v1" \
    python3 extract_rare_sv_carriers.py \
    --vcf-path=gs://cpg-tenk10k-sv-test/pub-analysis/final-vcf/filtered/bioheart_rare_maf_lt_1pct.vcf.gz \
    --cohort=bioheart
"""

import click

AUTOSOMES = ','.join(f'chr{i}' for i in range(1, 23))

# INFO fields added to the site table when the VCF header declares them.
OPTIONAL_INFO_FIELDS = [
    'SVLEN',
    'ALGORITHMS',
    'EVIDENCE',
    # no-call rate as GATK-SV recorded it (F_MISSING is the same quantity recomputed here)
    'NCR',
    # site-level quality flags: 1 when set, '.' when not
    'BOTHSIDES_SUPPORT',
    'HIGH_SR_BACKGROUND',
    'PESR_GT_OVERDISPERSION',
    # needed to place complex SVs and translocations
    'CPX_TYPE',
    'CPX_INTERVALS',
    'CHR2',
    'END2',
    # external frequency of the overlapping gnomAD-SV site, when GATK-SV matched one
    'gnomad_v4.1_sv_SVID',
    'gnomad_v4.1_sv_AF',
    'gnomad_v4.1_sv_EUR_AF',
    'PREDICTED_LOF',
    'PREDICTED_COPY_GAIN',
    'PREDICTED_DUP_PARTIAL',
    'PREDICTED_PARTIAL_EXON_DUP',
    'PREDICTED_PARTIAL_DISPERSED_DUP',
    'PREDICTED_INTRAGENIC_EXON_DUP',
    'PREDICTED_TSS_DUP',
    'PREDICTED_INTRONIC',
    'PREDICTED_UTR',
    'PREDICTED_PROMOTER',
    'PREDICTED_BREAKEND_EXONIC',
    'PREDICTED_INV_SPAN',
    'PREDICTED_MSV_EXON_OVERLAP',
    'PREDICTED_NEAREST_TSS',
    'PREDICTED_INTERGENIC',
    'PREDICTED_NONCODING_SPAN',
    'PREDICTED_NONCODING_BREAKPOINT',
]

# FORMAT fields added to the carrier table when the VCF header declares them.
OPTIONAL_FORMAT_FIELDS = ['GQ', 'SL', 'EV', 'RD_CN', 'RD_GQ', 'PE_GT', 'PE_GQ', 'SR_GT', 'SR_GQ']

# FORMAT fields added to the multiallelic CNV carrier table when the VCF header declares them.
OPTIONAL_CNV_FORMAT_FIELDS = ['CNQ', 'RD_CN', 'RD_GQ', 'ECN']

# Reads its parameters from the environment (VCF, AUTOSOMES, MAX_AF, KEEP_SAMPLES, OPTIONAL_INFO,
# OPTIONAL_FORMAT, OPTIONAL_CNV_FORMAT and the OUT_* paths), so the same text runs in the Batch job and
# against a small test VCF on a laptop.
COMMAND = r"""
set -euo pipefail

SUBSET=()
if [ -n "${KEEP_SAMPLES:-}" ]; then
  # the sample files are CSVs of IDs, any number per line
  tr ',' '\n' < "$KEEP_SAMPLES" | tr -d '\r' | sed '/^$/d' > keep.txt
  echo "restricting to $(wc -l < keep.txt) samples from the sample ID file"
  SUBSET=(-S keep.txt)
fi

echo "=== 1/5 autosomal PASS and MULTIALLELIC records ==="
# FILTER="X" is an exact match, so a record that is MULTIALLELIC plus another filter is not kept
bcftools view -t "$AUTOSOMES" -i 'FILTER="PASS" || FILTER="MULTIALLELIC"' \
  ${SUBSET[@]+"${SUBSET[@]}"} -Ob -o kept.bcf "$VCF"
echo "PASS records:         $(bcftools view -H -i 'FILTER="PASS"' kept.bcf | wc -l)"
echo "MULTIALLELIC records: $(bcftools view -H -i 'FILTER="MULTIALLELIC"' kept.bcf | wc -l)"

echo "--- rare biallelic SVs (AC > 0, AF < $MAX_AF)"
bcftools view -i 'FILTER="PASS"' -Ou kept.bcf \
  | bcftools +fill-tags -Ou -- -t AC,AN,AF,F_MISSING \
  | bcftools view -i "AC>0 && AF<$MAX_AF" -Ob -o rare.bcf
bcftools view -h rare.bcf > header.txt
bcftools query -l rare.bcf > "$OUT_SAMPLES"
echo "samples: $(wc -l < "$OUT_SAMPLES")"

echo "=== 2/5 biallelic site table ==="
INFO_FMT=""
INFO_HEADER=""
for f in $OPTIONAL_INFO; do
  if grep -q "^##INFO=<ID=${f}," header.txt; then
    INFO_FMT="${INFO_FMT}\t%INFO/${f}"
    INFO_HEADER="${INFO_HEADER}\t${f}"
  else
    echo "  INFO/${f} not in header, column omitted"
  fi
done
printf 'ID\tchrom\tpos\tend\tsvtype\tac\tan\taf\tf_missing\talt%b\n' "$INFO_HEADER" > sites.tsv
bcftools query \
  -f "%ID\t%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%INFO/AC\t%INFO/AN\t%INFO/AF\t%INFO/F_MISSING\t%ALT${INFO_FMT}\n" \
  rare.bcf >> sites.tsv
gzip -c sites.tsv > "$OUT_SITES"

echo "=== 3/5 biallelic carrier table ==="
FORMAT_FMT=""
FORMAT_HEADER=""
for f in $OPTIONAL_FORMAT; do
  if grep -q "^##FORMAT=<ID=${f}," header.txt; then
    FORMAT_FMT="${FORMAT_FMT}\t%${f}"
    FORMAT_HEADER="${FORMAT_HEADER}\t${f}"
  else
    echo "  FORMAT/${f} not in header, column omitted"
  fi
done
printf 'ID\tsample\tgt%b\n' "$FORMAT_HEADER" > carriers.tsv
# GT~"1", not GT="alt": "alt" skips a half-called carrier (./1), whose allele AC still counts
bcftools query -i 'GT~"1"' -f "[%ID\t%SAMPLE\t%GT${FORMAT_FMT}\n]" rare.bcf >> carriers.tsv
gzip -c carriers.tsv > "$OUT_CARRIERS"

echo "=== 4/5 biallelic missing genotypes ==="
# any no-call allele, so a half-called carrier (./1) is in this table AND in the carrier table
printf 'ID\tsample\tgt\n' > missing.tsv
bcftools query -i 'GT="mis"' -f '[%ID\t%SAMPLE\t%GT\n]' rare.bcf >> missing.tsv
gzip -c missing.tsv > "$OUT_MISSING"

echo "=== 5/5 multiallelic CNVs: rare copy states (fraction of samples < $MAX_AF) ==="
bcftools view -i 'FILTER="MULTIALLELIC"' -Ob -o mcnv.bcf kept.bcf
printf 'ID\tchrom\tpos\tend\tsvtype\talt%b' "$INFO_HEADER" > cnv_sites.tsv
printf '\tn_called\tn_missing\tmodal_cn\tcn_counts\tnonmodal_freq\tn_rare_carriers\n' >> cnv_sites.tsv
printf 'ID\tsample\n' > cnv_missing.tsv
if ! grep -q "^##FORMAT=<ID=CN," header.txt; then
  echo "  FORMAT/CN not in header: multiallelic CNVs cannot be read, the CNV tables are left empty"
  printf 'ID\tsample\tcn\tmodal_cn\tcn_freq\n' > cnv_carriers.tsv
else
  CNV_FMT=""
  CNV_HEADER=""
  for f in $OPTIONAL_CNV_FORMAT; do
    if grep -q "^##FORMAT=<ID=${f}," header.txt; then
      CNV_FMT="${CNV_FMT}\t%${f}"
      CNV_HEADER="${CNV_HEADER}\t${f}"
    fi
  done
  printf 'ID\tsample\tcn%b\tmodal_cn\tcn_freq\n' "$CNV_HEADER" > cnv_carriers.tsv
  bcftools query -f "%ID\t%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%ALT${INFO_FMT}\n" mcnv.bcf > cnv_sites_all.tsv
  # every sample of every multiallelic CNV: copy-state frequencies need the whole distribution
  bcftools query -f "[%ID\t%SAMPLE\t%CN${CNV_FMT}\n]" mcnv.bcf > cnv_long.tsv
  N_LONG=$(wc -l < cnv_long.tsv)
  N_EXPECTED=$(($(wc -l < cnv_sites_all.tsv) * $(wc -l < "$OUT_SAMPLES")))
  if [ "$N_LONG" -ne "$N_EXPECTED" ]; then
    echo "ERROR: $N_LONG per-sample CNV rows, expected sites x samples = $N_EXPECTED" >&2
    exit 1
  fi
  cat > cnv.awk <<'AWK'
# file 1: one row per multiallelic CNV. file 2: one row per (CNV, sample), grouped by CNV.
BEGIN { FS = OFS = "\t" }
NR == FNR { site[$1] = $0; next }
function flush(   k, i, a, called, modal, modal_n, states, max_cn, rare, miss, freq, nonmodal,
               carrier_rows, missing_rows) {
  if (cur == "") return
  called = 0; modal_n = -1; max_cn = 0
  for (k in cnt) {
    called += cnt[k]
    if (k + 0 > max_cn) max_cn = k + 0
    # most common copy state; ties go to the lower copy number so the choice is deterministic
    if (cnt[k] > modal_n || (cnt[k] == modal_n && k + 0 < modal + 0)) { modal_n = cnt[k]; modal = k }
  }
  rare = 0; miss = 0; carrier_rows = ""; missing_rows = ""
  for (i = 1; i <= n; i++) {
    split(row[i], a, "\t")
    if (a[3] == ".") { miss++; missing_rows = missing_rows a[1] OFS a[2] "\n"; continue }
    freq = cnt[a[3]] / called
    if (a[3] != modal && freq < max_af) {
      rare++
      carrier_rows = carrier_rows row[i] OFS modal OFS sprintf("%.6g", freq) "\n"
    }
  }
  if (rare > 0) {
    states = ""
    for (k = 0; k <= max_cn; k++) if (k in cnt) states = states (states == "" ? "" : ",") k ":" cnt[k]
    nonmodal = sprintf("%.6g", (called - modal_n) / called)
    print site[cur], called, miss, modal, states, nonmodal, rare >> sites_out
    printf "%s", carrier_rows >> carriers_out
    printf "%s", missing_rows >> missing_out
  }
  split("", cnt); n = 0
}
{
  if ($1 != cur) { flush(); cur = $1 }
  row[++n] = $0
  if ($3 != ".") cnt[$3]++
}
END { flush() }
AWK
  awk -v max_af="$MAX_AF" -v sites_out=cnv_sites.tsv -v carriers_out=cnv_carriers.tsv \
    -v missing_out=cnv_missing.tsv -f cnv.awk cnv_sites_all.tsv cnv_long.tsv
fi
gzip -c cnv_sites.tsv > "$OUT_CNV_SITES"
gzip -c cnv_carriers.tsv > "$OUT_CNV_CARRIERS"
gzip -c cnv_missing.tsv > "$OUT_CNV_MISSING"

echo "=== summary ==="
echo "multiallelic CNVs with a rare copy state: $(($(wc -l < cnv_sites.tsv) - 1))"
echo "rare copy-state carrier rows:             $(($(wc -l < cnv_carriers.tsv) - 1))"
# nonmodal_freq is the second-last column
N_CNV_RARE_SITE=$(awk -F'\t' -v m="$MAX_AF" 'NR > 1 && $(NF - 1) < m {n++} END {print n + 0}' cnv_sites.tsv)
echo "of those CNVs, rare altogether (nonmodal_freq < $MAX_AF): $N_CNV_RARE_SITE"
echo "rare SVs:              $(($(wc -l < sites.tsv) - 1))"
echo "carrier rows:          $(($(wc -l < carriers.tsv) - 1))"
echo "missing-genotype rows: $(($(wc -l < missing.tsv) - 1))"
echo "rare SVs by class and allele count (1, 2, 3+):"
awk -F'\t' 'NR > 1 {k = $6 >= 3 ? "3+" : $6; n[$5 "\t" k]++} END {for (i in n) print "  " i "\t" n[i]}' sites.tsv | sort
# Consistency checks, so a wrong carrier or missing table cannot be written silently (e.g. a bcftools
# version that prints every sample of a matching site instead of only the matching samples):
#   1. every carrier row has an ALT allele, and every missing row has a no-call allele
#   2. the ALT alleles in the carrier table add up to the summed AC of the site table
#   3. the no-call alleles in the missing table add up to the summed (2N - AN) of the site table
N_SAMPLES=$(wc -l < "$OUT_SAMPLES")
NOT_CARRIER=$(awk -F'\t' 'NR > 1 && $3 !~ /1/' carriers.tsv | wc -l)
NOT_MISSING=$(awk -F'\t' 'NR > 1 && $3 !~ /\./' missing.tsv | wc -l)
AC_SITES=$(awk -F'\t' 'NR > 1 {n += $6} END {print n + 0}' sites.tsv)
AC_CARRIERS=$(awk -F'\t' 'NR > 1 {n += gsub(/1/, "", $3)} END {print n + 0}' carriers.tsv)
NOCALL_SITES=$(awk -F'\t' -v n="$N_SAMPLES" 'NR > 1 {m += 2 * n - $7} END {print m + 0}' sites.tsv)
NOCALL_MISSING=$(awk -F'\t' 'NR > 1 {n += gsub(/\./, "", $3)} END {print n + 0}' missing.tsv)
echo "carrier rows without an ALT allele: $NOT_CARRIER (expect 0)"
echo "missing rows without a no-call allele: $NOT_MISSING (expect 0)"
echo "summed AC:        $AC_SITES in the site table, $AC_CARRIERS in the carrier table"
echo "no-call alleles:  $NOCALL_SITES in the site table, $NOCALL_MISSING in the missing table"
if [ "$NOT_CARRIER" -ne 0 ] || [ "$NOT_MISSING" -ne 0 ] \
  || [ "$AC_SITES" -ne "$AC_CARRIERS" ] || [ "$NOCALL_SITES" -ne "$NOCALL_MISSING" ]; then
  echo "ERROR: the carrier / missing tables do not agree with the site table" >&2
  exit 1
fi
"""


@click.command()
@click.option(
    '--vcf-path',
    required=True,
    help='GCS path to the GATK-SV VCF of one cohort (full, or pre-filtered to rare SVs)',
)
@click.option('--cohort', required=True, help='Cohort label, used in the output filenames')
@click.option(
    '--max-af',
    default=0.01,
    show_default=True,
    help='Rare: allele frequency (biallelic) or copy-state sample fraction (CNV) below this',
)
@click.option(
    '--sample-id-file',
    default=None,
    help='Optional CSV of sample IDs to restrict to before frequencies are computed. Fails if an ID is not in the VCF',
)
@click.option('--job-storage', default='50G')
@click.option('--job-cpu', default=2)
def main(vcf_path, cohort, max_af, sample_id_file, job_storage, job_cpu):
    """Extract one cohort's rare SVs and rare CNV copy states, and their carriers."""
    # imported here so COMMAND can be imported and tested without the CPG stack
    from cpg_utils.config import get_config, output_path  # pylint: disable=import-outside-toplevel
    from cpg_utils.hail_batch import get_batch  # pylint: disable=import-outside-toplevel

    b = get_batch(name=f'Rare SV carriers ({cohort})')

    j = b.new_job(name=f'rare SV carriers [{cohort}]')
    j.image(get_config()['images']['bcftools'])
    j.storage(job_storage)
    j.cpu(job_cpu)
    j.declare_resource_group(
        out={
            'rare_sites.tsv.gz': '{root}.rare_sites.tsv.gz',
            'rare_carriers.tsv.gz': '{root}.rare_carriers.tsv.gz',
            'rare_missing.tsv.gz': '{root}.rare_missing.tsv.gz',
            'rare_cnv_sites.tsv.gz': '{root}.rare_cnv_sites.tsv.gz',
            'rare_cnv_carriers.tsv.gz': '{root}.rare_cnv_carriers.tsv.gz',
            'rare_cnv_missing.tsv.gz': '{root}.rare_cnv_missing.tsv.gz',
            'samples.txt': '{root}.samples.txt',
        },
    )

    j.command(f'export VCF={b.read_input(vcf_path)}')
    j.command(f'export KEEP_SAMPLES={b.read_input(sample_id_file) if sample_id_file else ""}')
    j.command(f'export AUTOSOMES={AUTOSOMES} MAX_AF={max_af}')
    j.command(f'export OPTIONAL_INFO="{" ".join(OPTIONAL_INFO_FIELDS)}"')
    j.command(f'export OPTIONAL_FORMAT="{" ".join(OPTIONAL_FORMAT_FIELDS)}"')
    j.command(f'export OUT_SITES={j.out["rare_sites.tsv.gz"]} OUT_CARRIERS={j.out["rare_carriers.tsv.gz"]}')
    j.command(f'export OUT_MISSING={j.out["rare_missing.tsv.gz"]} OUT_SAMPLES={j.out["samples.txt"]}')
    j.command(f'export OPTIONAL_CNV_FORMAT="{" ".join(OPTIONAL_CNV_FORMAT_FIELDS)}"')
    j.command(f'export OUT_CNV_SITES={j.out["rare_cnv_sites.tsv.gz"]}')
    j.command(f'export OUT_CNV_CARRIERS={j.out["rare_cnv_carriers.tsv.gz"]}')
    j.command(f'export OUT_CNV_MISSING={j.out["rare_cnv_missing.tsv.gz"]}')
    j.command(COMMAND)

    # main bucket, not the analysis bucket: the carrier and missing tables are individual-level
    b.write_output(j.out, output_path(cohort))
    b.run(wait=False)


if __name__ == '__main__':
    main()
