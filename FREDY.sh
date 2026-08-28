#!/bin/bash
#SBATCH --job-name=fredy_pe_pipeline
#SBATCH --output=fredy_pe_%j.out
#SBATCH --error=fredy_pe_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G            

module load apptainer

CONTAINER=/etc/ace-data/home/mamaro/containers/fredy.sif
GTF=/etc/ace-data/home/mamaro/cervical_lct/db/human_gv36.gtf
GENOME=/etc/ace-data/home/mamaro/cervical_lct/db/human.fa
EVENTS=/etc/ace-data/home/mamaro/cervical_lct/refs/L1_hg38.bed
INDEX_DIR=/etc/ace-data/home/mamaro/cervical_lct/db/star_index

# Reference database files for downstream steps
PEPTIDE_DB=/etc/ace-data/home/mamaro/cervical_lct/db/human.pep.fa
RNASAMBA_MODEL=/etc/ace-data/home/mamaro/cervical_lct/db/model.hdf5
PFAM_DATABASE=/etc/ace-data/home/mamaro/cervical_lct/db/Pfam-A.hmm

# Outputs & Inputs
OUTDIR=/etc/ace-data/home/mamaro/INTERNSHIP/PE/fredy_out
FASTQ_DIR=/etc/ace-data/home/mamaro/INTERNSHIP/PE

mkdir -p ${OUTDIR}/tmp

ls -1 ${FASTQ_DIR}/*.fastq.gz | sort > ${OUTDIR}/fastq_list.txt
cat ${OUTDIR}/fastq_list.txt

# ---- Step 2: STAR Alignment 
echo "Starting STAR Alignment (Paired-End)..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy star \
    -o ${OUTDIR} \
    -i ${INDEX_DIR} \
    -t 4 \
    -p \
    -f ${OUTDIR}/fastq_list.txt

# ---- Step 3: StringTie Assembly & Merging ----
echo "Starting StringTie Assembly and Merge..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy string \
    -o ${OUTDIR} \
    -a ${GTF} \
    -t 4

# ---- Step 4: Chimeric Transcript Detection ----
echo "Starting Chimeric Transcript Detection..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy chimeric \
    -o ${OUTDIR} \
    -a ${GTF} \
    -g ${GENOME} \
    -e ${EVENTS} \
    -R \
    -T ${OUTDIR}/tmp

# ---- Step 5: Coding potential prediction (RNASamba) ----
echo "Starting Coding Potential prediction..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy coding \
    -o ${OUTDIR} \
    -m ${RNASAMBA_MODEL} \
    -d ${PEPTIDE_DB}

# ---- Step 6: Pfam domain analysis (HMMER) ----
echo "Starting Pfam Domain Analysis..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy pfam \
    -o ${OUTDIR} \
    -M ${PFAM_DATABASE} \
    -t 4

# ---- Step 7: Expression Quantification ----
echo "Starting Expression Quantification..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy expression \
    -o ${OUTDIR} \
    -t 4

# ---- Step 8: Compile Results ----
echo "Compiling final pipeline results..."
apptainer exec -B /etc/ace-data ${CONTAINER} fredy results \
    -o ${OUTDIR}

echo "Full FREDY pipeline complete for paired-end data!"
[mamaro@kla-ac-hpc-02 PE]$
