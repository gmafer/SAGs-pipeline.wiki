# Illumina pipeline

## 0. Preprocessing

### Check general statistics of raw files

0.1-seqkit_stats.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=seqkit
#SBATCH --cpus-per-task=24
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/seqkit_%J.out
#SBATCH --error=seq1/data/logs/seqkit_%J.err

DATA=data/raw/*.fastq.gz # change to your filepath
THREADS=24
OUT=data/clean/seqkit_illumina.txt

module load seqkit

seqkit stats \
  ${DATA} \
  -j ${THREADS} > ${OUT}
```

### Clean files

0.2-trimgalore.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=trimgalore
#SBATCH --cpus-per-task=6
#SBATCH --ntasks-per-node=1
#SBATCH --output=data/logs/trimgalore_%A_%a.out
#SBATCH --error=data/logs/trimgalore_%A_%a.err
#SBATCH --array=1-16%8

# Load module

module load cutadapt

source activate cutadapt

module load fastqc


# Variables

DATA_PATH="data/raw/"
OUT_DIR="data/clean/trimgalore"
SAMPLES_FILE=data/raw/samples_file.txt # file with sample names to process, one per line, with no pair (forward/reverse) info
SAMPLE=$(cat ${SAMPLES_FILE} | awk "NR == ${SLURM_ARRAY_TASK_ID}")
THREADS=6


# Run trimgalore

/mnt/lustre/repos/bio/projects/MassanaLab/Programs/TrimGalore-0.6.6/trim_galore  \
  --paired ${DATA_PATH}/${SAMPLE}.R1.fastq.gz ${DATA_PATH}/${SAMPLE}.R2.fastq.gz -o ${OUT_DIR} \
  --length 75
```

### Check general statistics for clean files

0.3-seqkit_stats_clean.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=seqkit_clean
#SBATCH --cpus-per-task=24
#SBATCH --ntasks-per-node=1
#SBATCH --output=data/logs/seqkit__clean_%J.out
#SBATCH --error=data/logs/seqkit_clean_%J.err

DATA=data/clean/trimgalore/*.gz # change to your filepath
THREADS=24
OUT=data/clean/seqkit_illumina_clean.txt

module load seqkit

seqkit stats \
  ${DATA} \
  -j ${THREADS} > ${OUT}
```

### Concatenate

0.5-concatenate.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=fastqc
#SBATCH --cpus-per-task=24
#SBATCH --ntasks-per-node=1
#SBATCH --output=data/logs/fastqc_%J.out
#SBATCH --error=data/logs/fastqc_%J.err

# Load module

module load fastqc/0.11.7

module load multiqc/1.11

source activate

# Variables

DATA="data/clean/trimgalore/*.gz" # change to your filepath
OUT_DIR="data/clean/fastQC_out"
THREADS=24

# FASTQC

fastqc \
  ${DATA} \
  --outdir ${OUT_DIR} \
  --threads ${THREADS}

# Join all fastQC reports into one

multiqc ${OUT_DIR}
```

