#!/usr/bin/env bash
#SBATCH --job-name=sim2fredy
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/etc/ace-data/home/mamaro/INTERNSHIP/simulation/fp/logs/sim2fredy_%j.out

set -eo pipefail

# ---- 0. Load Required Modules & Environment ----
module load apptainer || true

RDIR="${1:?need reads dir}"
RESULTS="${2:?need output results dir}"
ARM="${3:?need PE or SEhalf}"
THREADS=8

# ---- Reference & Container Paths ----
CONTAINER=/etc/ace-data/home/mamaro/containers/fredy.sif
GTF=/etc/ace-data/home/mamaro/cervical_lct/db/human_gv36.gtf
GENOME=/etc/ace-data/home/mamaro/cervical_lct/db/human.fa
EVENTS=/etc/ace-data/home/mamaro/cervical_lct/refs/L1_hg38.bed
INDEX_DIR=/etc/ace-data/home/mamaro/cervical_lct/db/star_index
PEPTIDE_DB=/etc/ace-data/home/mamaro/cervical_lct/db/human.pep.fa
RNASAMBA_MODEL=/etc/ace-data/home/mamaro/cervical_lct/db/model.hdf5
PFAM_DATABASE=/etc/ace-data/home/mamaro/cervical_lct/db/Pfam-A.hmm

mkdir -p "$RESULTS" "$RESULTS/fq" "$RESULTS/tmp"

R1F="$RDIR/sample_01_1.fasta"
R2F="$RDIR/sample_01_2.fasta"
[ -s "$R1F" ] || { echo "ERROR: missing $R1F"; exit 1; }

# ---- 1. FASTA -> FASTQ Conversion ----
if [ -f "/opt/anaconda3/etc/profile.d/conda.sh" ]; then
    source "/opt/anaconda3/etc/profile.d/conda.sh"
    conda activate bench || true
fi

R1="$RESULTS/fq/sim_1.fastq"
R2="$RESULTS/fq/sim_2.fastq"
[ -s "$R1" ] || seqtk seq -F 'I' "$R1F" > "$R1"
if [ "$ARM" = "PE" ]; then
  [ -s "$R2" ] || seqtk seq -F 'I' "$R2F" > "$R2"
fi

# Write FASTQ list file for FREDY
FASTQ_LIST="$RESULTS/fastq_list.txt"
echo "${R1}" > "$FASTQ_LIST"
if [ "$ARM" = "PE" ]; then
  echo "${R2}" >> "$FASTQ_LIST"
fi

# ---- 2. Align (STAR via FREDY container) ----
LAYOUT_FLAG="-s"
if [ "$ARM" = "PE" ]; then
  LAYOUT_FLAG="-p"
fi

echo "Starting STAR Alignment ($ARM)..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy star \
    -o "${RESULTS}" \
    -i "${INDEX_DIR}" \
    -t "${THREADS}" \
    $LAYOUT_FLAG \
    -f "${FASTQ_LIST}"

# ---- 3. Assemble (StringTie via FREDY container) ----
echo "Starting StringTie Assembly..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy string \
    -o "${RESULTS}" \
    -a "${GTF}" \
    -t "${THREADS}"

# ---- 4. Chimeric Detection ----
echo "Starting Chimeric Detection..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy chimeric \
    -o "${RESULTS}" \
    -a "${GTF}" \
    -g "${GENOME}" \
    -e "${EVENTS}" \
    -R \
    -T "${RESULTS}/tmp"

# ---- 5. Coding Potential Prediction ----
echo "Starting Coding Potential prediction..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy coding \
    -o "${RESULTS}" \
    -m "${RNASAMBA_MODEL}" \
    -d "${PEPTIDE_DB}"

# ---- 6. Pfam Domain Analysis ----
echo "Starting Pfam Domain Analysis..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy pfam \
    -o "${RESULTS}" \
    -M "${PFAM_DATABASE}" \
    -t "${THREADS}"

# ---- 7. Expression Quantification ----
echo "Starting Expression Quantification..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy expression \
    -o "${RESULTS}" \
    -t "${THREADS}"

# ---- 8. Compile Final Results ----
echo "Compiling Results..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy results \
    -o "${RESULTS}"

# ---- 9. Inspect Candidate Calls ----
CAND="${RESULTS}/results.tsv"
if [ -s "$CAND" ]; then
  FP_COUNT=$(( $(wc -l < "$CAND") - 1 ))
  echo "RESULT seed $ARM false_positives: $FP_COUNT"
else
  echo "RESULT: No results.tsv found or file is empty => 0 false positives"
fi
