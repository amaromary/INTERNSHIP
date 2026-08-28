#!/bin/bash
#SBATCH --job-name=download_samples
#SBATCH --output=job.out
#SBATCH --error=job.err
#SBATCH --time=6:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=8G

# ---- load anaconda module (available on this cluster) ----
module load anaconda/2024.10

ENV_NAME=sra_env
if ! conda env list | grep -q "${ENV_NAME}"; then
    echo "Creating conda environment ${ENV_NAME}..."
    conda create -y -n ${ENV_NAME} -c bioconda -c conda-forge sra-tools
fi

source activate ${ENV_NAME}


ACC_LIST="SRR_Acc_5.txt"
OUTDIR=fastq
mkdir -p ${OUTDIR}

# ---- download loop ----
while read -r srr; do
  
    [ -z "$srr" ] && continue
  prefetch "${srr}" --output-directory "${OUTDIR}"
  fasterq-dump "${OUTDIR}/${srr}/${srr}.sra" \
        --split-files \
        --threads ${SLURM_NTASKS} \
        -O "${OUTDIR}"

    rm -rf "${OUTDIR}/${srr}"

done < "${ACC_LIST}"

