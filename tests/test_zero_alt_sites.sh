#!/bin/bash
# Synthetic tests for -Z (output target sites that have no ALT allele).
#
# Without -Z, -c writes only sites with an ALT allele (unchanged behavior).
# With -Z, a target site whose reads all show the REF base is also written,
# with ALT '.', GT 0/0 and the REF read counts. Sites with no usable reads
# are still omitted.
#
# Needs: samtools and bcftools on PATH. Usage: tests/test_zero_alt_sites.sh [minipileup2]
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
MP2=${1:-$HERE/../minipileup2}
[[ -x $MP2 ]] || { echo "minipileup2 not found at $MP2 (run make first)"; exit 2; }
for t in samtools bcftools; do command -v $t >/dev/null || { echo "$t not on PATH"; exit 2; }; done

T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT

# 80 bp reference. Reads cover 11..50 (1-based). Targets:
#   pos 21: reads show REF only     -> written only with -Z
#   pos 31: one read shows ALT (T)  -> always written
#   pos 41: base quality 2          -> no usable reads at -Q 20, never written
#   pos 71: no reads                -> never written
REFSEQ=ACGTACGTACGTACGTACGTACGTACGTAACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA
printf ">chrT\n%s\n" "$REFSEQ" > "$T/ref.fa"
samtools faidx "$T/ref.fa"

S=${REFSEQ:10:40}
ALTREAD="${S:0:20}T${S:21}"
QUAL=$(printf 'I%.0s' $(seq 40))
QLOW="${QUAL:0:30}#${QUAL:31}"   # BQ 2 at read offset 30 = pos 41
{
    printf "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrT\tLN:%d\n" "${#REFSEQ}"
    printf "r1\t0\tchrT\t11\t60\t40M\t*\t0\t0\t%s\t%s\n"  "$S"       "$QLOW"
    printf "r2\t16\tchrT\t11\t60\t40M\t*\t0\t0\t%s\t%s\n" "$S"       "$QLOW"
    printf "r3\t0\tchrT\t11\t60\t40M\t*\t0\t0\t%s\t%s\n"  "$ALTREAD" "$QLOW"
} | samtools sort -o "$T/a.bam" - 2>/dev/null
samtools index "$T/a.bam"

printf "chrT\t20\t21\nchrT\t30\t31\nchrT\t40\t41\nchrT\t70\t71\n" > "$T/sites.bed"

run() { "$MP2" -f "$T/ref.fa" -b "$T/sites.bed" -c -C -Q 20 -s 0 "$@" "$T/a.bam" 2>/dev/null; }
body() { grep -v '^#' | cut -f2,4,5,10 | tr '\t' ' ' | paste -sd'|' -; }

PASS=0; FAIL=0
check() {
    if [[ $2 == "$3" ]]; then echo "PASS  $1"; PASS=$((PASS+1))
    else echo "FAIL  $1: got '$2', expected '$3'"; FAIL=$((FAIL+1)); fi
}

check "default: only the ALT site" "$(run | body)" "31 C T 0/1:1,1:1,0"
check "-Z: REF-only site added, no-coverage and low-BQ sites still omitted" \
      "$(run -Z | body)" "21 A . 0/0:2:1|31 C T 0/1:1,1:1,0"
check "-Z before -c gives the same result" \
      "$("$MP2" -Z -f "$T/ref.fa" -b "$T/sites.bed" -c -C -Q 20 -s 0 "$T/a.bam" 2>/dev/null | body)" \
      "21 A . 0/0:2:1|31 C T 0/1:1,1:1,0"
check "-Z with -t 2 matches -t 1" "$(run -Z -t 2 | body)" "21 A . 0/0:2:1|31 C T 0/1:1,1:1,0"

# The -Z output must parse as VCF; the REF-only record has no ALT.
run -Z > "$T/z.vcf"
check "bcftools reads -Z output" "$(bcftools query -f '%POS %ALT [%ADF]\n' "$T/z.vcf" | paste -sd'|' -)" "21 . 2|31 T 1,1"

# Without -Z the variants-only filter is unchanged: no ALT "." records.
check "default has no ALT '.' records" "$(run | grep -v '^#' | awk -F'\t' '$5=="."' | wc -l)" "0"

echo "passed $PASS, failed $FAIL"
[[ $FAIL -eq 0 ]]
