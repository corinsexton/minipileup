#!/bin/bash
# Synthetic tests for -D (overlap deduplication) across samples.
#
# -D must pair up the two mates of one fragment *within one input file*.
# Reads from different input files are different molecules, even when their
# coordinates match, so they must never be deduplicated against each other.
# Mates are matched by read name, so two different fragments with the same
# coordinates in one file both count.
#
# Needs: samtools on PATH. Usage: tests/test_dedup_samples.sh [path/to/minipileup2]
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
MP2=${1:-$HERE/../minipileup2}
[[ -x $MP2 ]] || { echo "minipileup2 not found at $MP2 (run make first)"; exit 2; }
command -v samtools >/dev/null || { echo "samtools not on PATH"; exit 2; }

T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT

# 60 bp reference; target site is position 31 (1-based), REF base C.
REFSEQ=ACGTACGTACGTACGTACGTACGTACGTAACGTACGTACGTACGTACGTACGTACGTACG
printf ">chrT\n%s\n" "$REFSEQ" > "$T/ref.fa"
samtools faidx "$T/ref.fa"
REFBASE=${REFSEQ:30:1}

# One 40 bp read starting at pos 11 (1-based) covers the site at read offset 20.
read_with() { # $1 = base at the site
    local s=${REFSEQ:10:40}
    printf "%s%s%s" "${s:0:20}" "$1" "${s:21}"
}
Q40=$(printf 'I%.0s' $(seq 40))   # BQ 40
Q30=$(printf '?%.0s' $(seq 40))   # BQ 30

# Proper pair: R1 forward at 11, R2 reverse at 21; both cover the site.
# Args: sample frag_name base_r1 base_r2 qual_r1 qual_r2
make_pair() {
    local nm=$2 b1=$3 b2=$4 q1=$5 q2=$6
    local s1 s2
    s1=$(read_with "$b1")
    # R2 starts at pos 21; the site is at read offset 10.
    local t=${REFSEQ:20:40}
    s2="${t:0:10}${b2}${t:11}"
    printf "%s\t99\tchrT\t11\t60\t40M\t=\t21\t50\t%s\t%s\n"  "$nm" "$s1" "$q1"
    printf "%s\t147\tchrT\t21\t60\t40M\t=\t11\t-50\t%s\t%s\n" "$nm" "$s2" "$q2"
}

mk_bam() { # $1 = name; stdin = SAM records
    {
        printf "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrT\tLN:%d\n@RG\tID:%s\tSM:%s\n" "${#REFSEQ}" "$1" "$1"
        cat
    } | samtools sort -o "$T/$1.bam" - 2>/dev/null
    samtools index "$T/$1.bam"
}

printf "chrT\t30\t31\n" > "$T/site.bed"

# Output: "AD of sample1;AD of sample2;..." at the site, from -c -C (ADF:ADR summed).
counts() { # args: minipileup2 flags then BAMs
    "$MP2" -f "$T/ref.fa" -b "$T/site.bed" -c -C -s 0 "$@" 2>/dev/null \
    | awk -F'\t' '!/^#/ {
        out = $5
        for (i = 10; i <= NF; i++) {
            split($i, f, ":"); split(f[2], a, ","); split(f[3], r, ",")
            s = ""
            for (k = 1; k in a; k++) s = s (k > 1 ? "," : "") a[k] + r[k]
            out = out ";" s
        }
        print out
    }'
}

PASS=0; FAIL=0
check() { # label got expected
    if [[ $2 == "$3" ]]; then echo "PASS  $1"; PASS=$((PASS+1))
    else echo "FAIL  $1: got '$2', expected '$3'"; FAIL=$((FAIL+1)); fi
}

# Case 1: same fragment coordinates in two samples. Sample A: REF/REF.
# Sample B: ALT/ALT (T). Each sample has one fragment, so each must count
# exactly one read. Before the fix the four reads shared one fingerprint,
# a single read won across both files, and sample A got no reads.
make_pair A frag1 "$REFBASE" "$REFBASE" "$Q40" "$Q40" | mk_bam A
make_pair B frag9 T T "$Q40" "$Q40" | mk_bam B
check "two samples, same fingerprint: each sample counts its own fragment" \
      "$(counts -D "$T/A.bam" "$T/B.bam")" "T;1,0;0,1"

# Case 2: the order of the inputs must not matter.
check "same, inputs reversed" \
      "$(counts -D "$T/B.bam" "$T/A.bam")" "T;0,1;1,0"

# Case 3: ALT sample has the higher BQ; REF sample must still keep its read.
make_pair C frag2 "$REFBASE" "$REFBASE" "$Q30" "$Q30" | mk_bam C
check "lower-BQ REF sample keeps its read" \
      "$(counts -D "$T/C.bam" "$T/B.bam")" "T;1,0;0,1"

# Case 4: within one sample, the two mates are still deduplicated.
check "within one sample, mates still count once" \
      "$(counts -D "$T/B.bam")" "T;0,1"

# Case 5: without -D, every mate counts (unchanged behavior).
check "without -D, both mates count in each sample" \
      "$(counts "$T/A.bam" "$T/B.bam")" "T;2,0;0,2"

# Case 6: same file given twice: each copy is its own input, so each counts one.
check "same file twice counts one fragment per input" \
      "$(counts -D "$T/B.bam" "$T/B.bam")" "T;0,1;0,1"

# Case 7: threads give the same answer.
check "-t 2 matches -t 1" \
      "$(counts -D -t 2 "$T/A.bam" "$T/B.bam")" "T;1,0;0,1"

# Case 8: two different fragments in ONE sample with the same (pos, mate pos).
# Both are ALT; they must count as two fragments. With the old (pos, mpos) key
# they collided and only one read was counted.
{ make_pair D fragX T T "$Q40" "$Q40"; make_pair D fragY T T "$Q40" "$Q40"; } | mk_bam D
check "two fragments, same coordinates, one sample: both count" \
      "$(counts -D "$T/D.bam")" "T;0,2"

# Case 9: one fragment whose mates disagree: still one read, the higher-BQ mate (ALT).
make_pair E fragZ "$REFBASE" T "$Q30" "$Q40" | mk_bam E
check "mates disagree: one read, higher-BQ mate wins" \
      "$(counts -D "$T/E.bam")" "T;0,1"

echo "passed $PASS, failed $FAIL"
[[ $FAIL -eq 0 ]]
