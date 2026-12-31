#!/bin/bash
set -e

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
VERITIG="$SCRIPT_DIR/../build/veritig"
TEST_DIR="$SCRIPT_DIR"
OUT_DIR="$TEST_DIR/output"

# Fail the test if grep doesn't find $3 lines matching $1 in $2.
assert_count() {
    local pattern="$1"
    local file="$2"
    local expected="$3"
    local actual
    actual=$(grep -c -E "$pattern" "$file" || true)
    if [ "$actual" -ne "$expected" ]; then
        echo "  FAIL: expected $expected lines matching /$pattern/ in $file, got $actual"
        exit 1
    fi
    echo "  pass: $actual x /$pattern/ in $(basename "$file")"
}

rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR/veritig_results/paf"

# Copy pre-made PAF files
cp "$TEST_DIR/H1_svtig.paf" "$OUT_DIR/veritig_results/paf/test.svtig.H1.paf"
cp "$TEST_DIR/H2_svtig.paf" "$OUT_DIR/veritig_results/paf/test.svtig.H2.paf"

echo "=== Test 1: concordance (default output) ==="
$VERITIG --concordance \
    --h1 dummy_h1.fa \
    --h2 dummy_h2.fa \
    --svtig1 "$TEST_DIR/svtigs.fa" \
    --skip-mapping \
    --out "$OUT_DIR/" \
    --sample test \
    --threads 4 \
    --min-map-ratio 0.85 \
    --min-identity 0.85

echo ""
echo "=== Output files (default) ==="
find "$OUT_DIR/veritig_results" -type f | sort

echo ""
echo "=== svtig Report ==="
cat "$OUT_DIR/veritig_results/test.svtig.report.tsv"

echo ""
echo "=== Concordance ==="
cat "$OUT_DIR/veritig_results/test.svtig.concordance.tsv"

# Per-svtig summary: 5 of the 6 svtigs are concordant with the haplotype assigned to them, 1 with both;
# the report marks exactly one row per svtig, and for the svtig concordant on both it is the
# row with the higher VeriScore (H2).
assert_count "^svtig1[[:space:]]both[[:space:]]1[[:space:]]6[[:space:]]" "$OUT_DIR/veritig_results/test.svtig.concordance.tsv" 1
assert_count "^svtig1[[:space:]]assigned[[:space:]]5[[:space:]]6[[:space:]]" "$OUT_DIR/veritig_results/test.svtig.concordance.tsv" 1
assert_count "[[:space:]]yes$" "$OUT_DIR/veritig_results/test.svtig.report.tsv" 6
assert_count "^svtig_no_sv[[:space:]].*svtig1_H2.*[[:space:]]yes$" "$OUT_DIR/veritig_results/test.svtig.report.tsv" 1

echo ""
echo "=== Test 1b: concordance --phase, svtigs of the same locus take different haplotypes ==="
rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR/veritig_results/paf"
cp "$TEST_DIR/phased_svtig1_H1.paf" "$OUT_DIR/veritig_results/paf/test.svtig.H1.paf"
cp "$TEST_DIR/phased_svtig1_H2.paf" "$OUT_DIR/veritig_results/paf/test.svtig.H2.paf"
cp "$TEST_DIR/phased_svtig2_H1.paf" "$OUT_DIR/veritig_results/paf/test.svtig2.H1.paf"
cp "$TEST_DIR/phased_svtig2_H2.paf" "$OUT_DIR/veritig_results/paf/test.svtig2.H2.paf"

$VERITIG --concordance --phase \
    --h1 dummy_h1.fa \
    --h2 dummy_h2.fa \
    --svtig1 "$TEST_DIR/phased_h1_svtigs.fa" \
    --svtig2 "$TEST_DIR/phased_h2_svtigs.fa" \
    --skip-mapping \
    --out "$OUT_DIR/" \
    --sample test \
    --threads 4

cat "$OUT_DIR/veritig_results/test.svtig.report.tsv"
cat "$OUT_DIR/veritig_results/test.svtig.concordance.tsv"

# locA: H1-locA fits both haplotypes (best on H2) and H2-locA fits H2 only, so H1-locA takes H1
#       and both are concordant. The single best match alone would send H1-locA to H2.
# locB: both svtigs fit H1 only. The best match (H1-locB on H1) decides, H2-locB takes H2 and is
#       not concordant: the two svtigs of a locus are never both credited to the same haplotype.
# solo: no svtig in the other set, fits H2 only, so it is assigned to H2.
PREP="$OUT_DIR/veritig_results/test.svtig.report.tsv"
PCONC="$OUT_DIR/veritig_results/test.svtig.concordance.tsv"
assert_count "^H1-locA[[:space:]].*svtig1_H1.*[[:space:]]yes$" "$PREP" 1
assert_count "^H2-locA[[:space:]].*svtig2_H2.*[[:space:]]yes$" "$PREP" 1
assert_count "^H1-locB[[:space:]].*svtig1_H1.*[[:space:]]yes$" "$PREP" 1
assert_count "^H2-locB[[:space:]].*svtig2_H2.*[[:space:]]no[[:space:]].*[[:space:]]yes$" "$PREP" 1
assert_count "^H1-solo[[:space:]].*svtig1_H2.*[[:space:]]yes$" "$PREP" 1
assert_count "[[:space:]]yes$" "$PREP" 5
assert_count "^svtig1[[:space:]]assigned[[:space:]]3[[:space:]]3[[:space:]]" "$PCONC" 1
assert_count "^svtig2[[:space:]]assigned[[:space:]]1[[:space:]]2[[:space:]]" "$PCONC" 1
assert_count "^all[[:space:]]assigned[[:space:]]4[[:space:]]5[[:space:]]" "$PCONC" 1
assert_count "^paired_loci[[:space:]]2$" "$PCONC" 1

echo ""
echo "=== Test 2: concordance (--detailed output) ==="
rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR/veritig_results/paf"
cp "$TEST_DIR/H1_svtig.paf" "$OUT_DIR/veritig_results/paf/test.svtig.H1.paf"
cp "$TEST_DIR/H2_svtig.paf" "$OUT_DIR/veritig_results/paf/test.svtig.H2.paf"

$VERITIG --concordance \
    --h1 dummy_h1.fa \
    --h2 dummy_h2.fa \
    --svtig1 "$TEST_DIR/svtigs.fa" \
    --skip-mapping \
    --out "$OUT_DIR/" \
    --sample test \
    --threads 4 \
    --detailed

echo ""
echo "=== Output files (detailed) ==="
find "$OUT_DIR/veritig_results" -type f | sort

echo ""
echo "=== Details (H1) ==="
cat "$OUT_DIR/veritig_results/detailed/test.svtig.svtig1_H1.details.tsv"

echo ""
echo "=== Summary (H1) ==="
cat "$OUT_DIR/veritig_results/detailed/test.svtig.svtig1_H1.summary.tsv"

echo ""
echo "=== Size bins (H1) ==="
cat "$OUT_DIR/veritig_results/detailed/test.svtig.svtig1_H1.size_bins.tsv"

echo ""
echo "=== Test 3: validate (default output) ==="
rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR/veritig_results/paf"
cp "$TEST_DIR/H1_sv.paf" "$OUT_DIR/veritig_results/paf/test.sv.H1.paf"
cp "$TEST_DIR/H2_sv.paf" "$OUT_DIR/veritig_results/paf/test.sv.H2.paf"

$VERITIG --validate \
    --h1 dummy_h1.fa \
    --h2 dummy_h2.fa \
    --fasta "$TEST_DIR/svs.fa" \
    --skip-mapping \
    --out "$OUT_DIR/" \
    --sample test \
    --threads 4

echo ""
echo "=== SV Report ==="
cat "$OUT_DIR/veritig_results/test.sv.report.tsv"

echo ""
echo "=== SV Concordance ==="
cat "$OUT_DIR/veritig_results/test.sv.concordance.tsv"

echo ""
echo "=== Test 4: validate (--detailed output) ==="
rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR/veritig_results/paf"
cp "$TEST_DIR/H1_sv.paf" "$OUT_DIR/veritig_results/paf/test.sv.H1.paf"
cp "$TEST_DIR/H2_sv.paf" "$OUT_DIR/veritig_results/paf/test.sv.H2.paf"

$VERITIG --validate \
    --h1 dummy_h1.fa \
    --h2 dummy_h2.fa \
    --fasta "$TEST_DIR/svs.fa" \
    --skip-mapping \
    --out "$OUT_DIR/" \
    --sample test \
    --threads 4 \
    --detailed

echo ""
echo "=== SV Detailed files ==="
find "$OUT_DIR/veritig_results" -type f | sort

echo ""
echo "=== SV Details (H1) ==="
cat "$OUT_DIR/veritig_results/detailed/test.sv.H1.details.tsv"

echo ""
echo "=== Test 5: stats mode ==="
rm -rf "$OUT_DIR"

$VERITIG --stats \
    --svtig1 "$TEST_DIR/svtigs.fa" \
    --out "$OUT_DIR/" \
    --sample test

echo ""
echo "=== Stats output ==="
find "$OUT_DIR/veritig_results" -type f | sort
cat "$OUT_DIR/veritig_results/test.stats.tsv"

echo ""
echo "=== Test 6: filter mode ==="
rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR/veritig_results/paf"
cp "$TEST_DIR/H1_svtig.paf" "$OUT_DIR/veritig_results/paf/test.filter.paf"

$VERITIG --filter \
    --h1 dummy_h1.fa \
    --svtig1 "$TEST_DIR/svtigs.fa" \
    --skip-mapping \
    --out "$OUT_DIR/" \
    --sample test \
    --threads 4

echo ""
echo "=== Filter output ==="
find "$OUT_DIR/veritig_results" -type f | sort
echo ""
echo "=== Filtered FASTA ==="
cat "$OUT_DIR/veritig_results/test.filtered.fa"

echo ""
echo "=== Test 7: compare mode ==="
rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR/veritig_results/paf"
cp "$TEST_DIR/H1_svtig.paf" "$OUT_DIR/veritig_results/paf/test.compare.svtig1.paf"
cp "$TEST_DIR/H2_svtig.paf" "$OUT_DIR/veritig_results/paf/test.compare.svtig2.paf"

$VERITIG --compare \
    --h1 dummy_h1.fa \
    --svtig1 "$TEST_DIR/svtigs.fa" \
    --svtig2 "$TEST_DIR/svtigs.fa" \
    --skip-mapping \
    --out "$OUT_DIR/" \
    --sample test \
    --threads 4

echo ""
echo "=== Compare output ==="
cat "$OUT_DIR/veritig_results/test.compare.tsv"

echo ""
echo "=== Test 7b: project mode, order of svtigs and INV rule (ready-made alignments) ==="
for run in all less; do
    rm -rf "$OUT_DIR/$run"
    mkdir -p "$OUT_DIR/$run/veritig_results/paf"
done
cp "$TEST_DIR/rules_test.paf" "$OUT_DIR/all/veritig_results/paf/test.project.paf"
grep -v "^other_del" "$TEST_DIR/rules_test.paf" > "$OUT_DIR/less/veritig_results/paf/test.project.paf"
for run in all less; do
    $VERITIG --project \
        --ref "$TEST_DIR/ref_test.fa" \
        --svtig1 "$TEST_DIR/rules_test.fa" \
        --skip-mapping \
        --out "$OUT_DIR/$run/" \
        --sample test
done
RULES_VCF="$OUT_DIR/all/veritig_results/test.projected.vcf"
# Svtigs that give the same call are listed by name, and the call has the sequence of the first.
NAMES=$(printf '\\|t%02d' $(seq 1 40))
assert_count "SVTYPE=INS.*SVTIG=${NAMES#??};SVTIG_COUNT=40;" "$RULES_VCF" 1
T01_INS=$(awk -F'\t' '$1=="t01"{sub(/.*\+/,"",$14); sub(/:.*/,"",$14); print toupper($14)}' "$TEST_DIR/rules_test.paf")
assert_count "[[:space:]]N${T01_INS}[[:space:]]" "$RULES_VCF" 1
# Leaving out an unrelated svtig changes no other call (ID is a running number).
for run in all less; do
    grep -v "^#" "$OUT_DIR/$run/veritig_results/test.projected.vcf" | grep -v "SVTIG=other_del" | cut -f1,2,4- > "$OUT_DIR/$run.txt"
done
assert_count "SVTIG=other_del" "$RULES_VCF" 1
if ! cmp -s "$OUT_DIR/all.txt" "$OUT_DIR/less.txt"; then
    echo "  FAIL: calls changed when an unrelated svtig was left out"
    exit 1
fi
echo "  pass: same calls without the unrelated svtig"
# An INV is called only if the svtig holds the interval in the opposite orientation.
assert_count "SVTYPE=INV.*SVTIG=inv_plain;" "$RULES_VCF" 1
assert_count "SVTYPE=INV.*SVTIG=inv_long;" "$RULES_VCF" 1
assert_count "SVTYPE=INV.*SVTIG=inv_copy;" "$RULES_VCF" 1
assert_count "SVTYPE=INV" "$RULES_VCF" 3

echo ""
echo "=== Test 7c: verify mode, missing arguments give an error exit code ==="
for args in "--ref r.fa --h1 h1.fa" "--vcf c.vcf --h1 h1.fa" "--vcf c.vcf --ref r.fa"; do
    if $VERITIG --verify $args --out "$OUT_DIR/" --sample test; then
        echo "  FAIL: --verify $args ended with exit code 0"
        exit 1
    fi
    echo "  pass: error exit code for --verify $args"
done

echo ""
if ! command -v minimap2 >/dev/null 2>&1; then
    echo "=== Tests 8-9 skipped: minimap2 not in PATH ==="
    echo ""
    echo "=== DONE ==="
    exit 0
fi

echo "=== Test 8: project mode (INS + DEL + INV + DUP) ==="
rm -rf "$OUT_DIR"

$VERITIG --project \
    --ref "$TEST_DIR/ref_test.fa" \
    --svtig1 "$TEST_DIR/svtigs_test.fa" \
    --out "$OUT_DIR/" \
    --sample test \
    --threads 2

PROJ_VCF="$OUT_DIR/veritig_results/test.projected.vcf"
echo ""
echo "--- assertions on $PROJ_VCF ---"
# Expect exactly one record per SV type.
assert_count "SVTYPE=INS" "$PROJ_VCF" 1
assert_count "SVTYPE=DEL" "$PROJ_VCF" 1
assert_count "SVTYPE=INV" "$PROJ_VCF" 1
assert_count "SVTYPE=DUP" "$PROJ_VCF" 1
# Records carry their svtig source name.
assert_count "SVTIG=svtig_ins" "$PROJ_VCF" 1
assert_count "SVTIG=svtig_del" "$PROJ_VCF" 1
assert_count "SVTIG=svtig_inv" "$PROJ_VCF" 1
assert_count "SVTIG=svtig_dup" "$PROJ_VCF" 1

echo ""
echo "=== Test 9: verify mode (haplotype assignment) ==="
# h1 carries INS + INV, h2 carries DEL + DUP. Verify should label each accordingly.
rm -rf "$OUT_DIR/verify"

$VERITIG --verify \
    --vcf "$PROJ_VCF" \
    --ref "$TEST_DIR/ref_test.fa" \
    --h1 "$TEST_DIR/h1_test.fa" \
    --h2 "$TEST_DIR/h2_test.fa" \
    --out "$OUT_DIR/verify/" \
    --sample test \
    --threads 2

VER_VCF="$OUT_DIR/verify/veritig_results/test.verified.vcf"
echo ""
echo "--- assertions on $VER_VCF ---"
# All 4 records should pass verification.
assert_count "VERIFIED=yes" "$VER_VCF" 4
assert_count "VERIFIED=no" "$VER_VCF" 0
# Haplotype labels match the carrier-haplotype layout.
assert_count "SVTYPE=INS.*VERIFY_HAP=H1" "$VER_VCF" 1
assert_count "SVTYPE=INV.*VERIFY_HAP=H1" "$VER_VCF" 1
assert_count "SVTYPE=DEL.*VERIFY_HAP=H2" "$VER_VCF" 1
assert_count "SVTYPE=DUP.*VERIFY_HAP=H2" "$VER_VCF" 1

echo ""
echo "=== DONE ==="
