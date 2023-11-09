# SAGs pipeline

## 0. Preprocessing

### Check general statistics of raw files

0.1-seqkit.sh

`ksdkasdkaskdaskdmkasmdks kamdkmsakdmkasmdk`

`
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=seqkit
#SBATCH --cpus-per-task=24
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/seqkit_%J.out
#SBATCH --error=seq1/data/logs/seqkit_%J.err

DATA=seq1/data/raw/*.fastq.gz # change to your filepath
THREADS=24
OUT=seq1/data/clean/seqclean.txt

module load seqkit

seqkit stats \
  ${DATA} \
  -j ${THREADS} > ${OUT}
`

### Clean files

0.2-trimgalore.sh

`
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=trimgalore
#SBATCH --cpus-per-task=6
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/trimgalore_seq1%A_%a.out
#SBATCH --error=seq1/data/logs/trimgalore_seq1%A_%a.err
#SBATCH --array=1-256%24 #put 2 times the number of sags you have

# Load module

module load cutadapt

source activate cutadapt

module load fastqc


# Variables

DATA_PATH="seq1/data/raw/"
OUT_DIR="seq1/data/clean/trimgalore_seq1"
SAMPLES_FILE=seq1/data/raw/samples_file_seq1.txt # file with sample names to process, one per line, with no pair (forward/reverse) info
SAMPLE=$(cat ${SAMPLES_FILE} | awk "NR == ${SLURM_ARRAY_TASK_ID}")
THREADS=6


# Run trimgalore


/mnt/lustre/repos/bio/projects/MassanaLab/Programs/TrimGalore-0.6.6/trim_galore  \
  --paired ${DATA_PATH}/${SAMPLE}.R1.fastq.gz ${DATA_PATH}/${SAMPLE}.R2.fastq.gz -o ${OUT_DIR} \
  --length 75
`

### Check general statistics for clean files

0.3-seqkit_stats_clean.sh

`
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=seqkit
#SBATCH --cpus-per-task=24
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/seqkit_clean_%J.out
#SBATCH --error=seq1/data/logs/seqkit_clean_%J.err

DATA=seq1/data/clean/trimgalore_seq1/*.gz # change to your filepath
THREADS=24
OUT=seq1/data/clean/seqkit_clean_seq1.txt

module load seqkit

seqkit stats \
  ${DATA} \
  -j ${THREADS} > ${OUT}
`

## 1. mTags pipeline

Check general taxonomy using 18S-V4 fragments (mTags).

### Extract reads containing 18S-V4 region signal

1.1-extraction_blast.sh

### Classify them

1.2-mtags_classification.sh

## 2. Assembly rna use trinity; DNA use spaces

### Assemble with SPAdes

2-spades_assembly.sh

### Filter to keep >=1000bp contigs.

2.1-filter_length_contigs.sh

## Statistics

Run scripts for all and from >1000bp contigs.

3.1-quast_busco_tiara.sh

3.2-quast_busco_tiara_min1000bp.sh

Create reports, in this case just run it interactively as follows (using 'bash' command). Inside the scripts there are some R commands to reformat tiara report.

bash 3.3-report_quast_busco_tiara.sh

bash 3.4-report_quast_busco_tiara_min1000bp.sh