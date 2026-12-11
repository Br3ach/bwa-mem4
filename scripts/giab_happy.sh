#!/usr/bin/env bash
# Phase 11 gate: does byte-identity survive all the way to called variants?
#
# The project's acceptance criterion is that our SAM bytes equal bwa-mem2's. That is the strongest
# statement an aligner can make, and it is the wrong LANGUAGE for the person who has to sign off on
# a clinical pipeline: they ask about precision and recall against a truth set, not about md5sums.
# This script answers in their language. It aligns the same reads with both aligners, calls variants
# from both BAMs with the same caller, and scores both VCFs against the GIAB truth set.
#
# The expected result is not a discovery. If the BAMs are identical the VCFs are identical and the
# two rows of the table are the same row. That IS the deliverable: a reproducible artefact that says
# so, with the numbers, rather than an argument that it must be so.
#
# Two failure modes it can actually catch, which is why it is worth running rather than reasoning
# about:
#   1. Byte-identity holding on the records while something outside them (a header field, the sort
#      order a downstream tool depends on) differs enough to move a caller.
#   2. A future change that keeps `oracle_diff.sh` green on a small fixture while diverging on real
#      data at real depth, where the truth set has coverage and the fixture does not.
#
# Usage:
#   REF=hg38.fa R1=hg002_1.fq.gz R2=hg002_2.fq.gz \
#   TRUTH_VCF=HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
#   TRUTH_BED=HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
#   scripts/giab_happy.sh
#
# Optional:
#   REGION=chr21     restrict calling and scoring to one contig (the CI-sized mode)
#   THREADS=8        default: all cores
#   OUT=work/happy-run   new output directory (must not exist; default: unique work/happy_* path)
#   RESUME=1         continue a matching run in an explicit existing OUT (requires flock and
#                    GNU stat). Keep inputs, outputs, and the tool environment immutable between
#                    attempts on the same host. Only this script should write to OUT.
#                    Checkpointed runs build private FASTA indexes in OUT for calling and scoring.
#   MEM4=...         path to the bwa-mem4 binary (default target/release/bwa-mem4)
#   ORACLE=bwa-mem2  the oracle to compare against, on PATH or as a path
#
# Needs on PATH: samtools, bcftools, one of `rtg` (rtg-tools) or `hap.py`, and the oracle
# (`bwa-mem2`). Exits non-zero when the oracle is missing or when the BAM or VCF records differ.
#
#   micromamba install -c conda-forge -c bioconda samtools bcftools rtg-tools bwa-mem2
set -euo pipefail
script="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)/${0##*/}"
cd "$(dirname "$script")/.."

: "${REF:?set REF to the reference FASTA (the same prefix the index was built from)}"
: "${R1:?set R1 to the first read file}"
: "${R2:?set R2 to the second read file}"
: "${TRUTH_VCF:?set TRUTH_VCF to the GIAB benchmark VCF}"
: "${TRUTH_BED:?set TRUTH_BED to the GIAB confident-regions BED}"
THREADS="${THREADS:-$( (nproc 2>/dev/null || sysctl -n hw.ncpu) )}"
RESUME="${RESUME:-0}"
case "$RESUME" in
  0) OUT="${OUT:-work/happy_$(date +%Y%m%d_%H%M%S)-$$}" ;;
  1) : "${OUT:?set OUT to the existing GIAB directory when RESUME=1}" ;;
  *) echo "RESUME must be 0 or 1" >&2; exit 1 ;;
esac
MEM4="${MEM4:-target/release/bwa-mem4}"
ORACLE="${ORACLE:-bwa-mem2}"
REGION="${REGION:-}"

command -v -- "$ORACLE" > /dev/null || { echo "oracle ($ORACLE) not found" >&2; exit 1; }

# GNU stat supplies subsecond timestamps, so resume need not reread 30x FASTQs.
STAT=stat
if command -v gstat > /dev/null; then STAT=gstat; fi
checkpointing=0
if command -v flock > /dev/null && "$STAT" -Lc '%d' -- . > /dev/null 2>&1; then
  checkpointing=1
fi

if [ "$RESUME" = 1 ]; then
  if [ "$checkpointing" = 0 ]; then
    echo "RESUME=1 requires flock and GNU stat" >&2
    exit 1
  fi
  if [ ! -d "$OUT" ] || [ -L "$OUT" ]; then
    printf 'RESUME=1 requires an existing GIAB directory: %s\n' "$OUT" >&2
    exit 1
  fi
else
  mkdir -p -- "$(dirname -- "$OUT")"
  if ! mkdir -- "$OUT"; then
    printf 'GIAB gate could not create %s. To retry, use a new OUT directory.\n' "$OUT" >&2
    exit 1
  fi
fi

# Use the same checkpoint paths when OUT is supplied as relative or absolute.
# The /. avoids cd's special '-', and the sentinel preserves trailing newlines.
OUT=$(CDPATH= cd -P -- "$OUT/." && printf '%s.' "$PWD")
OUT=${OUT%.}

file_stamp() {
  local file
  for file in "$@"; do
    printf '%q ' "$file"
    if [ -e "$file" ]; then
      [ -f "$file" ] || return 1
      "$STAT" -Lc '%d %i %s %y %z' -- "$file" || return
    else
      echo missing
    fi
  done
}

run_manifest() {
  local name path suffix key
  printf 'threads=%q\nregion=%q\n' "$THREADS" "$REGION"
  printf '%s ' script
  md5sum < "$script" || return
  for name in "$MEM4" "$ORACLE" samtools bcftools; do
    path=$(command -v -- "$name") || return
    [ -f "$path" ] && [ -x "$path" ] || return 1
    printf '%q %q ' "$name" "$path"
    md5sum < "$path" || return
  done
  # The stock MEM2 launcher can execute a sibling ISA-specific binary.
  path=$(command -v -- "$ORACLE") || return
  for path in "$path".{avx512bw,avx2,avx,sse41,sse42}; do
    printf '%q ' "$path"
    if [ -x "$path" ]; then md5sum < "$path" || return; else echo inactive; fi
  done
  for key in "${!BWA4_@}" "${!OMP_@}" "${!GOMP_@}" RAYON_NUM_THREADS LD_LIBRARY_PATH LD_PRELOAD; do
    if [ "${!key+x}" ]; then printf '%q=%q\n' "$key" "${!key}"; fi
  done
  for path in "$REF" "$R1" "$R2" "$TRUTH_VCF" "$TRUTH_BED"; do
    [ -f "$path" ] || return 1
  done
  file_stamp "$REF" "$R1" "$R2" "$TRUTH_VCF" "$TRUTH_BED" || return
  file_stamp "$TRUTH_VCF.tbi" "$TRUTH_VCF.csi" || return
  # HTSlib replaces the last dot in the full path, even in a directory name.
  case "$TRUTH_VCF" in
    ?*.*) file_stamp "${TRUTH_VCF%.*}.tbi" "${TRUTH_VCF%.*}.csi" || return ;;
  esac
  for suffix in amb ann pac 0123 bwt.2bit.64 bwt.8bit.32 alt; do
    file_stamp "$REF.$suffix" "$REF.64.$suffix" || return
  done
}

write_checkpoint() {
  local marker="$1" data="$2"
  # Publish only a complete stamp. A retry can discard a private leftover temporary stamp.
  rm -f -- "$marker.tmp"
  printf '%s\n' "$data" > "$marker.tmp"
  mv -f -- "$marker.tmp" "$marker"
}

score_dir=$OUT
if [ "$checkpointing" = 1 ]; then
  # Lock the directory itself; the OS releases it when the run's descriptors close.
  exec 9< "$OUT"
  if ! flock -n 9; then
    printf 'Could not lock %s for exclusive GIAB use.\n' "$OUT" >&2
    exit 1
  fi
  manifest="$OUT/.giab-run"
  if [ "$RESUME" = 1 ]; then
    # HTSlib may prefer a CSI to the BAI or TBI recorded in the checkpoints.
    for index in "$OUT"/{mem4,oracle}{.bam.csi,.csi,.vcf.gz.csi,.vcf.csi}; do
      if [ -e "$index" ] || [ -L "$index" ]; then
        printf 'Cannot resume with an alternate index: %s\n' "$index" >&2
        exit 1
      fi
    done
    if ! current=$(run_manifest) || [ ! -f "$manifest" ] || [ "$current" != "$(< "$manifest")" ]; then
      printf 'Cannot resume %s: missing or different run inputs, tools, or settings. Use a new OUT.\n' "$OUT" >&2
      exit 1
    fi
  elif current=$(run_manifest); then
    write_checkpoint "$manifest" "$current"
  else
    checkpointing=0
  fi
fi

stage_ready() {
  local marker="$1" stamp
  shift
  [ "$RESUME" = 1 ] && [ -f "$marker" ] && [ ! -L "$marker" ] &&
    stamp=$(file_stamp "$@") && [ "$stamp" = "$(< "$marker")" ]
}

# HTSlib can open a partially written FAI left at its final path. Keep these
# derived indexes in OUT and trust them only after a successful faidx.
calling_ref=$REF
prepare_calling_reference() {
  [ "$checkpointing" = 1 ] || return 0
  local dir="$OUT/.giab-reference" marker="$OUT/.giab-reference.done" target="$REF" stamp
  if [ -L "$dir" ]; then
    printf 'Private GIAB reference path must not be a symlink: %s\n' "$dir" >&2
    return 1
  fi
  mkdir -p -- "$dir"
  calling_ref="$dir/${REF##*/}"
  if [ -L "$calling_ref" ] && [ -s "$calling_ref.fai" ] &&
      stage_ready "$marker" "$calling_ref" "$calling_ref.fai" "$calling_ref.gzi"; then
    return
  fi
  rm -f -- "$marker" "$calling_ref" "$calling_ref.fai" "$calling_ref.gzi"
  case "$target" in /*) ;; *) target="$PWD/$target" ;; esac
  ln -s -- "$target" "$calling_ref"
  samtools faidx -- "$calling_ref"
  [ -s "$calling_ref.fai" ] || { echo "samtools faidx did not produce an index" >&2; return 1; }
  stamp=$(file_stamp "$calling_ref" "$calling_ref.fai" "$calling_ref.gzi")
  write_checkpoint "$marker" "$stamp"
}

echo "== configuration =="
echo "ref=$REF reads=$R1,$R2 threads=$THREADS region=${REGION:-whole genome} out=$OUT"

# Align, sort, index. One function, called once per aligner, so the two arms cannot drift apart in
# anything but the aligner itself: same threads, same sort, same everything downstream.
#
# `-M` is deliberately NOT passed. bwa's supplementary-alignment flagging changes which records a
# caller sees, and the point here is to compare two aligners under the SAME options, whatever they
# are, not to reproduce a particular pipeline's preferences.
align() {
  local label="$1" tool="$2"; shift 2
  local bam="$OUT/$label.bam" stamp
  if [ -s "$bam" ] && [ -s "$bam.bai" ] && stage_ready "$bam.done" "$bam" "$bam.bai"; then
    echo "== $label: reusing $bam =="
    return
  fi
  if [ "$RESUME" = 1 ]; then
    # Invalidate the dependent call before changing the BAM. Never follow leftover output links.
    rm -f -- "$OUT/$label.vcf.gz.done" "$bam.done" "$bam" "$bam.bai" "$OUT/$label.aln.log"
  fi
  echo "== $label: aligning =="
  # Piped straight into `samtools sort`: writing the SAM out and reading it back would double the
  # I/O for no benefit, and on a 30x genome that is hundreds of gigabytes.
  "$tool" mem -t "$THREADS" "$REF" "$R1" "$R2" 2> "$OUT/$label.aln.log" \
    | samtools sort -@ "$THREADS" -o "$bam" -
  samtools index -@ "$THREADS" "$bam"
  if [ "$checkpointing" = 1 ] && [ -s "$bam" ] && [ -s "$bam.bai" ]; then
    stamp=$(file_stamp "$bam" "$bam.bai")
    write_checkpoint "$bam.done" "$stamp"
  fi
}

# Call variants. bcftools rather than GATK or DeepVariant, for one reason: this gate is about the
# DIFFERENCE between two BAMs, and the cheapest caller that is sensitive to that difference is the
# right one. A heavier caller would add hours and its own nondeterminism without making the
# comparison sharper. The absolute precision/recall figures below are therefore bcftools' figures,
# not the best a modern pipeline can do, and the table says so.
call() {
  local label="$1"
  local bam="$OUT/$label.bam" vcf="$OUT/$label.vcf.gz" stamp
  if [ -s "$vcf" ] && [ -s "$vcf.tbi" ] &&
      stage_ready "$vcf.done" "$vcf" "$vcf.tbi" "$bam" "$bam.bai" "$calling_ref.fai" "$calling_ref.gzi"; then
    echo "== $label: reusing $vcf =="
    return
  fi
  if [ "$RESUME" = 1 ]; then
    rm -f -- "$vcf.done" "$vcf" "$vcf.tbi"
  fi
  echo "== $label: calling =="
  # `-a AD` because the scorers want allele depths; `-Ou` between the two so the intermediate BCF is
  # never serialised to text.
  # shellcheck disable=SC2086
  bcftools mpileup -Ou -f "$calling_ref" -a AD ${REGION:+-r "$REGION"} --threads "$THREADS" "$bam" \
    | bcftools call -mv -Oz --threads "$THREADS" -o "$vcf" -
  bcftools index -t "$vcf"
  if [ "$checkpointing" = 1 ] && [ -s "$vcf" ] && [ -s "$vcf.tbi" ]; then
    stamp=$(file_stamp "$vcf" "$vcf.tbi" "$bam" "$bam.bai" "$calling_ref.fai" "$calling_ref.gzi")
    write_checkpoint "$vcf.done" "$stamp"
  fi
}

# Score one VCF against the truth set, inside the confident regions.
#
# `rtg vcfeval` is preferred over `hap.py`: it is a conda package rather than a container, and its
# variant matching is the same haplotype-aware comparison hap.py performs through its engine. When
# only `hap.py` is present it is used instead, and the header of the printed table says which
# produced the numbers, because the two do not always agree to the last decimal on complex indels.
score() {
  local label="$1"
  local vcf="$OUT/$label.vcf.gz"
  echo "== $label: scoring =="
  if command -v rtg > /dev/null; then
    rtg vcfeval -b "$TRUTH_VCF" -c "$vcf" -e "$TRUTH_BED" -t "$score_dir/sdf" \
      ${REGION:+--region "$REGION"} -o "$score_dir/eval-$label" > /dev/null
    echo "-- $label (rtg vcfeval) --"
    cat "$score_dir/eval-$label/summary.txt"
  elif command -v hap.py > /dev/null; then
    mkdir "$score_dir/eval-$label"
    hap.py "$TRUTH_VCF" "$vcf" -f "$TRUTH_BED" -r "$calling_ref" \
      ${REGION:+-l "$REGION"} -o "$score_dir/eval-$label/happy" > /dev/null
    echo "-- $label (hap.py) --"
    # The summary CSV's first columns are type, filter, then the counts; the whole file is small
    # enough to print rather than parse.
    cat "$score_dir/eval-$label/happy.summary.csv"
  else
    echo "neither rtg nor hap.py on PATH: cannot score $label" >&2
    return 1
  fi
}

align mem4 "$MEM4"
align oracle "$ORACLE"
DIFFER=0

# The identity check, before any scoring: if this passes, the rest of the script is a formality and
# the table below is guaranteed to have two identical rows. If it FAILS, the table is the
# interesting part, so the script continues rather than exiting.
echo "== record-level identity of the two BAMs =="
a=$(samtools view "$OUT/mem4.bam" | md5sum | cut -d' ' -f1)
b=$(samtools view "$OUT/oracle.bam" | md5sum | cut -d' ' -f1)
if [ "$a" = "$b" ]; then
  echo "BAM records identical ($a)"
else
  echo "BAM records DIFFER: mem4=$a oracle=$b"
  echo "(the table below is then a real comparison, not a formality)"
  DIFFER=1
fi

prepare_calling_reference
call mem4
call oracle

echo "== VCF identity =="
# Compares the CALLS, not the file: a gzip member's bytes depend on the compressor's state and
# every VCF carries the command line that produced it in its header.
va=$(bcftools view -H "$OUT/mem4.vcf.gz" | md5sum | cut -d' ' -f1)
vb=$(bcftools view -H "$OUT/oracle.vcf.gz" | md5sum | cut -d' ' -f1)
if [ "$va" = "$vb" ]; then echo "VCF records identical ($va)"; else echo "VCF records DIFFER: mem4=$va oracle=$vb"; DIFFER=1; fi

if [ "$RESUME" = 1 ]; then score_dir=$(mktemp -d -- "$OUT/score.XXXXXXXX"); fi

# Build one SDF from this run's reference and share it across both RTG scores.
if command -v rtg > /dev/null; then
  rtg format -o "$score_dir/sdf" "$calling_ref" > /dev/null
fi
score mem4
score oracle

echo
echo "== what this table is =="
echo "Precision and recall are bcftools' numbers on this data, not a statement about the best"
echo "achievable pipeline. The load-bearing claim is that the two arms agree, which is what makes"
echo "byte-identity mean something to a variant-calling user."

# The scores above are printed either way; any record difference fails the gate.
[ "$DIFFER" = 0 ] || { echo "GIAB GATE: FAIL (records differ)"; exit 1; }
echo "GIAB GATE: PASS"
