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

## 2. DNA Assembly

### Assemble with SPAdes

2-spades_assembly_ALEIX_only_assembler.sh

Unify forward and reverse sequences in order to obtain the whole genome. Use the 'only assembler' option t reduce memory usage.

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=spades
#SBATCH --cpus-per-task=24
#SBATCH --ntasks-per-node=1
#SBATCH --output=data/logs/spades_%A_%a.out
#SBATCH --error=data/logs/spades_%A_%a.err 
#SBATCH --array=1-4%4
#SBATCH --mem=750G

#================================================

##########VARIABLES#########

# Load modules

module load spades

# Path to files

DATA_DIR='data/clean/concatenate/'

#00_Kapa_SAGs, text file with SAGs codes of reads files

SAMPLE=$(ls ${DATA_DIR} | cut -f1 -d'_' | sort -u | awk "NR == ${SLURM_ARRAY_TASK_ID}")

OUT_DIR="data/clean/assembly2/${SAMPLE}"

mkdir ${OUT_DIR}

# Parameters

NUM_THREADS=48

###########SCRIPT###########

spades.py \
 -1 ${DATA_DIR}/${SAMPLE}_1.fq.gz \
 -2 ${DATA_DIR}/${SAMPLE}_2.fq.gz \
 -t ${NUM_THREADS} \
 -m 1500 \
 --meta \
 --only-assembler \
 -k 21,33,55,77,99 \
 -o ${OUT_DIR}
```

## Post-Assembly Statistics: QUAST, BUSCO & Tiara

3.1-QBT.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=qbt
#SBATCH --cpus-per-task=6
#SBATCH --ntasks-per-node=1
#SBATCH --output=data/logs/qbt_%A_%a.out
#SBATCH --error=data/logs/qbt_%A_%a.err 
#SBATCH --mem=150G
#SBATCH --array=1-4%4

#================================================

##########VARIABLES#########

# Path to files

DATA_DIR='data/clean/assembly_all/'

mkdir -p data/clean/qbt/quast
mkdir -p data/clean/qbt/busco
mkdir -p data/clean/qbt/tiara

SAMPLE=$(ls ${DATA_DIR} | awk "NR == ${SLURM_ARRAY_TASK_ID}")

BUSCO_db=/mnt/lustre/scratch/eukaryota_odb10/

NUM_THREADS=6

module load quast

quast.py \
 --contig-thresholds 0,1000,3000,5000 \
 -o data/clean/qbt/quast/${SAMPLE} \
 -t ${NUM_THREADS} \
 ${DATA_DIR}/${SAMPLE}/contigs.fasta


module load busco

cd data/clean/qbt/busco/

export AUGUSTUS_CONFIG_PATH="../../../../../PACBIO/data/clean/config/"

run_BUSCO.py \
 --in ../../../../${DATA_DIR}/${SAMPLE}/contigs.fasta \
 -o ${SAMPLE} \
 -l ${BUSCO_db} \
 -m geno

cd ../../../../

module load tiara

tiara \
 -i ${DATA_DIR}/${SAMPLE}/contigs.fasta \
 -o data/clean/qbt/tiara/${SAMPLE}
```

3.3-QBT_reports.sh

```
#!/bin/sh

DATA_DIR=data/clean/qbt/busco/
OUT_FILE=data/clean/qbt/all_reports/busco_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | grep 'run' | head -1)
HEADERS=$(cat ${DATA_DIR}/${HEADERS_SAMPLE}/short_summary_*txt | grep -v '^#' | sed '/^$/d' | grep -v '%' | perl -pe 's/.*\d+\s+//' | tr '\n' '\t')

echo -e "Sample\t${HEADERS}" > ${OUT_FILE}

for SAMPLE in $(ls ${DATA_DIR} | grep run | cut -f2,3 -d'_')
do
  REPORT=$(cat ${DATA_DIR}/run_${SAMPLE}/short_summary_${SAMPLE}.txt | \
  grep -v '^#' | perl -pe 's/^\n//' | awk '{print $1}' | tr '\n' '\t')
  echo -e "${SAMPLE}\t${REPORT}" >> ${OUT_FILE}
done

DATA_DIR=data/clean/qbt/tiara/
OUT_FILE=data/clean/qbt/all_reports/tiara_report.txt


for SAMPLE in $(ls ${DATA_DIR} | grep 'log')
do
  cat ${DATA_DIR}/${SAMPLE} | \
  grep -e 'archaea' -e 'bacteria' -e 'eukarya' -e 'organelle' -e 'unknown' | \
  awk -v var=${SAMPLE} '{print var$0}' OFS='\t' \
  >> ${OUT_FILE}
done


DATA_DIR=data/clean/qbt/quast/
OUT_FILE=data/clean/qbt/all_reports/quast_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | head -1)
HEADERS=$(cat ${DATA_DIR}/${HEADERS_SAMPLE}/transposed_report.tsv | head -1)

echo -e "Sample\t${HEADERS}" > ${OUT_FILE}

for SAMPLE in $(ls ${DATA_DIR})
do
  REPORT=$(cat ${DATA_DIR}/${SAMPLE}/transposed_report.tsv | tail -1)
  echo -e "${SAMPLE}\t${REPORT}" >> ${OUT_FILE}
done
```

Run it interactively as follows: 

```
bash 3.3-QBT_reports.sh
```  

## R script to summarize all QUAST, BUSCO & Tiara reports into a single report file

qbt_summary.R

```
### Load libraries

library(readr)
library(tidyverse)
library(readxl)

### Main directory

DATA_DIR <- "data/clean/qbt/all_reports/"

# eliminate duplicates in tiara

tiara <- read_tsv(sprintf("%stiara_report.txt", DATA_DIR), col_names = FALSE)

tiara <- separate(tiara, X2, c("type", "num"))

tiaradf <- as.data.frame(tiara)

vec <- c()

for (x in 1:(nrow(tiaradf)-1)) {
   
    if (tiaradf[x,2] ==  tiaradf[x+1,2]){
        tiaradf[x,3] <- as.integer(tiaradf[x,3]) + as.integer(tiaradf[x+1,3])
        vec <- append(vec, x+1)
    }
}

if (length(vec) != 0){
    tiaraclean <- tiaradf[-vec,]
} else {
    tiaraclean <- tiaradf
}

### Re-format TIARA

write_tsv(tiaraclean, sprintf("%stiara_report.tsv", DATA_DIR))

tiara_new <- read_tsv(sprintf("%stiara_report.tsv", DATA_DIR))

data_wide <- spread(tiara_new, type, num)

write_tsv(data_wide, sprintf("%stiara_report_GOOD.tsv", DATA_DIR))


### Read QUAST, BUSCO & TIARA report files

rm(list = ls())

DATA_DIR <- "data/clean/qbt/all_reports/"


quast <- read_tsv(sprintf("%squast_report.txt", DATA_DIR))


base <- data.frame(matrix(NA, nrow = nrow(quast), ncol = 17))

colnames(base) <- c("Sample", "Mb (>= 0 )", "Mb (> =1k)", "Mb (>= 3kb)", "Mb (>= 5Kb)", "contigs (>= 1Kb)", "contigs (>= 3Kb)", "contigs (>= 5Kb)", "Largest contig", "GC (%)", "N50", "Complete BUSCOs", "Fragmented BUSCOs", "Completeness (%) (out of 255)", "%-bact", "%-euk", "all tiara")


busco <- read_tsv(sprintf("%sbusco_report.txt", DATA_DIR))
tiara <- read_tsv(sprintf("%stiara_report_GOOD.tsv", DATA_DIR))

### QUAST 

base$Sample <- quast$Sample

base[2:5] <- quast[7:10] / 1000000

base[6:8] <- quast[4:6]

base$`Largest contig` <- quast$`Largest contig`

base$`GC (%)` <- quast$`GC (%)`

base$N50 <- quast$N50


### BUSCO

base$`Complete BUSCOs` <- busco$`Complete and single-copy BUSCOs (S)`

base$`Fragmented BUSCOs` <- busco$`Missing BUSCOs (M)`

base$`Completeness (%) (out of 255)` <- round(100*(base$`Complete BUSCOs` + base$`Fragmented BUSCOs`)/255, 2)


### TIARA

for (i in 1:dim(tiara)[1]){
  for (j in 1:dim(tiara)[2]){
    if (is.na(tiara[i,j]) == TRUE){
      tiara[i,j] = 0
    }
  }
}

### check if bacteria and archaea have representation

if(!"bacteria" %in% colnames(tiara) ){tiara$bacteria = 0}
if(!"archaea" %in% colnames(tiara) ){tiara$archaea = 0}


base$`all tiara` <- tiara$bacteria + tiara$archaea + tiara$eukarya + tiara$organelle + tiara$unknown

base$`%-bact` <- round(100* tiara$bacteria / base$`all tiara`, 1)

base$`%-euk` <- round(100* tiara$eukarya / base$`all tiara`, 1)


### Write final summary table

write_tsv(base, sprintf("%sqbt_illumina_summary.tsv", DATA_DIR))
```

# PACBIO pipeline

## Cutadapt

cutadapt.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=cutadapt
#SBATCH --cpus-per-task=24
#SBATCH --ntasks-per-node=1
#SBATCH --mem=50G
#SBATCH --output=data/logs/cutadapt_%A_%a.out
#SBATCH --error=data/logs/cutadapt_%A_%a.err
#SBATCH --array=1-3%3

SAMPLE=$(cat data/clean/samples_file.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

module load cutadapt

source activate cutadapt

cutadapt \
 -g AAGCAGTGGTATCAACGCAGAGTACT \
 -o data/clean/cutadapt/${SAMPLE}_ccs_cutadapt_5.fasta \
 data/clean/${SAMPLE}/${SAMPLE}*_ccs0P.fasta

cutadapt \
 -a AGTACTCTGCGTTGATACCACTGCTT \
 -o data/clean/cutadapt/${SAMPLE}_ccs_cutadapt_5_3_try1.fasta \
 data/clean/cutadapt/${SAMPLE}_ccs_cutadapt_5.fasta
```
## Compute statistics after cutadapt: QUAST & Tiara

quast_tiara_cutadapt.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=qt_cutadapt
#SBATCH --cpus-per-task=6
#SBATCH --ntasks-per-node=1
#SBATCH --mem=100G
#SBATCH --output=data/logs/qt_cutadapt_%A_%a.out
#SBATCH --error=data/logs/qt_cutadapt_%A_%a.err
#SBATCH --array=1-3%3

#================================================

##########VARIABLES#########

# Path to files

DATA_DIR='data/clean/'

SAMPLE=$(cat data/clean/samples_file.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

NUM_THREADS=6

module load quast

quast.py \
 --contig-thresholds 0,1000,3000,5000 \
 -o ${DATA_DIR}/qt/quast_post_cutadapt/${SAMPLE} \
 -t ${NUM_THREADS} \
 ${DATA_DIR}/cutadapt/${SAMPLE}_ccs_cutadapt_3000.fasta


module load tiara

tiara \
 -i ${DATA_DIR}/cutadapt/${SAMPLE}_ccs_cutadapt_3000.fasta \
 -o ${DATA_DIR}/qt/tiara_post_cutadapt/${SAMPLE}

```

report_quast_tiara_cutadapt.sh

```
#!/bin/sh

DATA_DIR=data/clean/qt/tiara_post_cutadapt/
OUT_FILE=data/clean/qt/all_reports/tiara_post_cutadapt_report.txt

for SAMPLE in $(ls ${DATA_DIR} | grep 'log')
do
  cat ${DATA_DIR}/${SAMPLE} | \
  grep -e 'archaea' -e 'bacteria' -e 'eukarya' -e 'organelle' -e 'unknown' | \
  awk -v var=${SAMPLE} '{print var$0}' OFS='\t' \
  >> ${OUT_FILE}
done


DATA_DIR=data/clean/qt/quast_post_cutadapt/
OUT_FILE=data/clean/qt/all_reports/quast_post_cutadapt_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | grep '01' | head -1)
HEADERS=$(cat ${DATA_DIR}/${HEADERS_SAMPLE}/transposed_report.tsv | head -1)

echo -e "Sample\t${HEADERS}" > ${OUT_FILE}

for SAMPLE in $(ls ${DATA_DIR} | grep '01')
do
  REPORT=$(cat ${DATA_DIR}/${SAMPLE}/transposed_report.tsv | tail -1)
  echo -e "${SAMPLE}\t${REPORT}" >> ${OUT_FILE}
done
```

Run it interactively as follows: 

```
bash report_quast_tiara_cutadapt.sh
```  

## R script to summarize all QUAST, BUSCO & Tiara reports into a single report file

qt_summary_post_cutadapt.R

```
### Load libraries

library(readr)
library(tidyverse)
library(readxl)

### Main directory

DATA_DIR <- "data/clean/qt/all_reports/"


### Re-format + clean unknowks from TIARA

tiara <- read_tsv(sprintf("%stiara_post_cutadapt_report.txt", DATA_DIR), col_names = FALSE)

tiara <- separate(tiara, X2, c("type", "num"))

tiaradf <- as.data.frame(tiara)

vec <- c()

for (x in 1:(nrow(tiaradf)-1)) {
    
    if (tiaradf[x,2] ==  tiaradf[x+1,2]){
        tiaradf[x,3] <- as.integer(tiaradf[x,3]) + as.integer(tiaradf[x+1,3])
        vec <- append(vec, x+1)
    }
}

if (length(vec) != 0){
    tiaraclean <- tiaradf[-vec,]
} else {
    tiaraclean <- tiaradf
}

tiaraclean <- tiaradf[-vec,]

write_tsv(tiaraclean, sprintf("%stiara_post_cutadapt_report.tsv", DATA_DIR))


tiara_new <- read_tsv(sprintf("%stiara_post_cutadapt_report.tsv", DATA_DIR))


data_wide <- spread(tiara_new, type, num)

write_tsv(data_wide, sprintf("%stiara_post_cutadapt_report_GOOD.tsv", DATA_DIR))


### Read QUAST, BUSCO & TIARA report files

rm(list = ls())

DATA_DIR <- "data/clean/qt/all_reports/"


base <- data.frame(matrix(NA, nrow = 3, ncol = 17))

colnames(base) <- c("Sample", "Mb (>= 0 )", "Mb (> =1k)", "Mb (>= 3kb)", "Mb (>= 5Kb)", "contigs (>= 1Kb)", "contigs (>= 3Kb)", "contigs (>= 5Kb)", "Largest contig", "GC (%)", "N50", "Complete BUSCOs", "Fragmented BUSCOs", "Completeness (%) (out of 255)", "%-bact", "%-euk", "all tiara")

quast <- read_tsv(sprintf("%squast_post_cutadapt_report.txt", DATA_DIR))
#busco <- read_tsv(sprintf("%sbusco_ccs_report.txt", DATA_DIR))
tiara <- read_tsv(sprintf("%stiara_post_cutadapt_report_GOOD.tsv", DATA_DIR))


### QUAST 

base$Sample <- quast$Sample

base[2:5] <- quast[7:10] / 1000000

base[6:8] <- quast[4:6]

base$`Largest contig` <- quast$`Largest contig`

base$`GC (%)` <- quast$`GC (%)`

base$N50 <- quast$N50


### BUSCO

#base$`Complete BUSCOs` <- busco$`Complete and single-copy BUSCOs (S)`

#base$`Fragmented BUSCOs` <- busco$`Missing BUSCOs (M)`

#base$`Completeness (%) (out of 255)` <- round(100*(base$`Complete BUSCOs` + base$`Fragmented BUSCOs`)/255, 2)


### TIARA

for (i in 1:dim(tiara)[1]){
  for (j in 1:dim(tiara)[2]){
    if (is.na(tiara[i,j]) == TRUE){
      tiara[i,j] = 0
    }
  }
}

base$`all tiara` <- tiara$bacteria + tiara$archaea + tiara$eukarya + tiara$organelle + tiara$unknown

base$`%-bact` <- round(100* tiara$bacteria / base$`all tiara`, 1)

base$`%-euk` <- round(100* tiara$eukarya / base$`all tiara`, 1)


### Write final summary table

write_tsv(base, sprintf("%sQT_post_cutadapt_full_summary.tsv", DATA_DIR))
```