#!/bin/bash
#SBATCH --job-name=fastqc
#SBATCH --output=fast.out
#SBATCH --error=fast.err
#SBATCH --time=05:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=16G


module load anaconda/2024.10

ENV_NAME=qc_env
if ! conda env list | grep -q "${ENV_NAME}"; then
    echo "Creating conda environment ${ENV_NAME}..."
    conda create -y -n ${ENV_NAME} -c bioconda -c conda-forge fastqc multiqc
fi

source activate ${ENV_NAME}

FASTQ_DIR=fastq
OUTDIR=fastqc_results
mkdir -p ${OUTDIR}


fastqc ${FASTQ_DIR}/*.fastq \
    --outdir ${OUTDIR} \
    --threads ${SLURM_NTASKS}

multiqc ${OUTDIR} -o ${OUTDIR}/multiqc_report

