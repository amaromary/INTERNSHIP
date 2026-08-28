#!/usr/bin/env bash
#SBATCH --job-name=teprof2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=teprof2_%j.log

set -eo pipefail
unset R_HOME

# Resolve paths from config.sh rather than hardcoding them.
_here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$_here/config.sh"

ARM="${1:?usage: teprof2_run.sh <PE|SEhalf> <results_dir> [stop_after] [--label NAME] [--samples ...]}"
RESULTS="${2:?need results dir with .gtf + .bam}"
STOP_AFTER="${3:-8}"
START_FROM="${START_FROM:-1}"

SAMPLES=""
shift $(( $# >= 3 ? 3 : $# )) || true
while [ $# -gt 0 ]; do
  case "$1" in
    --samples) SAMPLES="$2"; shift 2 ;;
    --label)   LABEL_ARG="$2"; shift 2 ;;
    *) shift ;;
  esac
done

TEBIN="$TEPROF2_BIN"
REF="$REF_DIR"
ARGS="$TEPROF2_ARGS"
GENCODE="$GENCODE_GTF"
MAXJOBS=6

LABEL="${LABEL_ARG:-${LABEL:-sample}}"

if [ "$ARM" = "SEhalf" ]; then FILTER_SCRIPT="commandsmax_speed_se.py"
else FILTER_SCRIPT="commandsmax_speed.py"; fi

# Cluster-optimized Conda loading
module load anaconda/2024.10
source /opt/ohpc/pub/apps/anaconda3/etc/profile.d/conda.sh
conda activate "$ENV_TEPROF2"

export PATH="$TEBIN:$PATH"

# Bypassing conda env list lookup with absolute paths from config.sh
BENCHBIN="$ENV_BENCH/bin"
export PATH="$PATH:$BENCHBIN"

TE2PREFIX="$ENV_TEPROF2"
PY2="$TE2PREFIX/bin/python"
"$PY2" -c 'import sys; sys.exit(0 if sys.version_info[0]==2 else 1)' || { echo "ERROR: $PY2 not python2"; exit 1; }
echo "python2: $PY2 ($("$PY2" --version 2>&1))"

if [ -n "$SAMPLES" ]; then IFS=',' read -ra SEL <<< "$SAMPLES"; tag="$(echo "$SAMPLES" | tr ',' '-')"
else SEL=(); tag="all"; fi

WORK="$RESULTS/teprof2_${ARM}_${tag}"
mkdir -p "$WORK" "$WORK/aligned"

if [ "$START_FROM" -le 1 ]; then
  matched=0
  for gtf in "$RESULTS"/*.gtf; do
    [ -e "$gtf" ] || { echo "no GTFs in $RESULTS"; exit 1; }
    base="$(basename "${gtf%.gtf}")"
    if [ ${#SEL[@]} -gt 0 ]; then keep=0; for s in "${SEL[@]}"; do [[ "$base" == *"$s"* ]] && keep=1; done; [ "$keep" -eq 1 ] || continue; fi
    cp "$gtf" "$WORK"/
    [ -e "$RESULTS/$base.bam" ] && cp "$RESULTS/$base.bam" "$WORK/aligned/"
    matched=$((matched+1))
  done
  [ "$matched" -gt 0 ] || { echo "no GTFs matched --samples '$SAMPLES'"; exit 1; }
fi
[ "$ARGS" = "$TEBIN/arguments.txt" ] || cp "$ARGS" "$TEBIN/arguments.txt"
cd "$WORK"
echo "== TEProf2 [$ARM] samples=[$tag] START_FROM=$START_FROM STOP_AFTER=$STOP_AFTER in $WORK =="

s1() {
  rm -f 1_annotationCommands.txt
  for f in *.gtf; do echo "$PY2 $TEBIN/rmskhg38_annotate_gtf_update_test_tpm.py $f" >> 1_annotationCommands.txt; done
  parallel -j $MAXJOBS < 1_annotationCommands.txt
}
s2() {
  rm -f 2_processAnnotationCommands.txt
  find . -name "*_annotated_filtered_test_all" | while read f; do echo "$PY2 $TEBIN/annotationtpmprocess.py $f" >> 2_processAnnotationCommands.txt; done
  parallel -j $MAXJOBS < 2_processAnnotationCommands.txt
}
s3() {
  conda run -p "$ENV_TEPROF2" Rscript "$TEBIN/aggregateProcessedAnnotation.R" -e "$LABEL"
}
s4() {
  mkdir -p filterreadstats
  for b in aligned/*.bam; do [ -s "$b.bai" ] || samtools index "$b"; done
  "$PY2" "$TEBIN/$FILTER_SCRIPT" filter_combined_candidates.tsv aligned/
  if [ "$ARM" = "SEhalf" ]; then CMDF="filterreadcommands_se.txt"; else CMDF="filterreadcommands.txt"; fi
  [ -s "$CMDF" ] || { echo "ERROR: $CMDF not produced by $FILTER_SCRIPT"; ls -la *command* 2>/dev/null; exit 1; }
  sed -i -E "s#(^|[|;&] *)([^ ]*/)?(rmsk_annotate_bed(pe|se)_speed\.py)#\1$PY2 $TEBIN/\3#g" "$CMDF"
  parallel -j $MAXJOBS < "$CMDF"
  find ./filterreadstats -name "*.stats" -type f -maxdepth 1 -print0 | xargs -0 -n128 -P1 grep -H e > resultgrep_filterreadstatsdone.txt
  sed 's/\:/\t/g' resultgrep_filterreadstatsdone.txt > filter_read_stats.txt
  conda run -p "$ENV_TEPROF2" Rscript "$TEBIN/filterReadCandidates.R" -r 5
}
s5() {
  gffread -E candidate_transcripts.gff3 -T -o candidate_transcripts.gtf
  echo candidate_transcripts.gtf > cuffmergegtf.list
  "$PY2" "$ENV_TEPROF2/bin/cuffmerge" -p 6 -o ./merged_asm_full -g "$GENCODE" cuffmergegtf.list
  mv ./merged_asm_full/merged.gtf reference_merged_candidates.gtf
  gffread -E reference_merged_candidates.gtf -o- > reference_merged_candidates.gff3
  "$PY2" "$TEBIN/rmskhg38_annotate_gtf_update_test_tpm_cuff.py" reference_merged_candidates.gff3
}
s6() {
  rm -f quantificationCommands.txt
  # Set the stringtie strand flag dynamically based on configuration
  SFLAG=""
  if [ "$LIB_STRAND" = "rf" ]; then SFLAG="--rf"; fi
  if [ "$LIB_STRAND" = "fr" ]; then SFLAG="--fr"; fi
  for file in aligned/*bam; do xbase=${file##*/}
    echo "samtools view -q 255 -h $file | stringtie - -o ${xbase%.*}.gtf -e -b ${xbase%.*}_stats -p 2 $SFLAG -m 100 -c 1 -G reference_merged_candidates.gtf" >> quantificationCommands.txt
  done
  parallel -j $MAXJOBS < quantificationCommands.txt
  conda run -p "$ENV_TEPROF2" Rscript "$TEBIN/mergeAnnotationProcess.R"
}
s7() {
  find . -name "*i_data.ctab" > ctab_i.txt
  cat ctab_i.txt | while read ID; do fid=$(echo "$ID" | awk -F "/" '{print $2}')
    cat <(printf 'chr\tstrand\tstart\tend\t'${fid/_stats/}'\n') <(grep -f candidate_introns.txt "$ID" | awk -F'\t' '{print $2"\t"$3"\t"$4"\t"$5"\t"$6}') > "${ID}_cand"; done
  cat <(find . -name "*i_data.ctab_cand" | head -1 | while read f; do awk '{print $1"\t"$2"\t"$3"\t"$4}' "$f"; done) > table_i_all
  find . -name "*i_data.ctab_cand" | while read f; do paste -d'\t' <(cat table_i_all) <(awk '{print $5}' "$f") > t.tmp; mv t.tmp table_i_all; done
  ls ./*stats/t_data.ctab > ctablist.txt
  rm -f stringtieExpressionFracCommands.txt
  cat ctablist.txt | while read f; do echo "$PY2 $TEBIN/stringtieExpressionFrac.py $f" >> stringtieExpressionFracCommands.txt; done
  parallel -j $MAXJOBS < stringtieExpressionFracCommands.txt
  ls ./*stats/t_data.ctab_frac_tot > ctab_frac_tot_files.txt; ls ./*stats/t_data.ctab_tpm > ctab_tpm_files.txt
  cat <(echo "TranscriptID") <(find . -name "*ctab_frac_tot" | head -1 | while read f; do sort "$f" | awk '{print $1}'; done) > table_frac_tot
  cat ctab_frac_tot_files.txt | while read f; do fid=$(echo "$f" | awk -F "/" '{print $2}'); paste -d'\t' <(cat table_frac_tot) <(cat <(echo ${fid/_stats/}) <(sort "$f" | awk '{print $2}')) > t.tmp; mv t.tmp table_frac_tot; done
  cat <(echo "TranscriptID") <(find . -name "*ctab_tpm" | head -1 | while read f; do sort "$f" | awk '{print $1}'; done) > table_tpm
  cat ctab_tpm_files.txt | while read f; do fid=$(echo "$f" | awk -F "/" '{print $2}'); paste -d'\t' <(cat table_tpm) <(cat <(echo ${fid/_stats/}) <(sort "$f" | awk '{print $2}')) > t.tmp; mv t.tmp table_tpm; done
  cat <(head -1 table_frac_tot) <(grep -Ff candidate_names.txt table_frac_tot) > table_frac_tot_cand
  cat <(head -1 table_tpm) <(grep -Ff candidate_names.txt table_tpm) > table_tpm_cand
}
s8() {
  conda run -p "$ENV_TEPROF2" Rscript "$TEBIN/finalStatisticsOutput.R" -e "$LABEL"
}

DESC=( "" "annotate GTFs" "process annotation TPM" "aggregate" "filter on reads [$FILTER_SCRIPT]" "cuffmerge + annotate merged" "quantify (stringtie -e)" "expression fraction tables" "final statistics" )

for n in 1 2 3 4 5 6 7 8; do
  [ "$START_FROM" -le "$n" ] || { echo "-- skip stage $n (START_FROM=$START_FROM) --"; continue; }
  echo; echo "########## STAGE $n/8: ${DESC[$n]} ##########"
  s$n
  [ "$STOP_AFTER" -le "$n" ] && { echo "STOP_AFTER=$STOP_AFTER reached."; exit 0; }
done
echo "== TEProf2 [$ARM] complete. Outputs in $WORK =="
[mamaro@kla-ac-hpc-02 pipeline]$
