## 0.1-seqkit_stats.sh

```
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
```

## 0.2-trimgalore.sh

```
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
```

## 0.3-seqkit_stats_clean.sh

```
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
```

## 0.5-concatenate.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=concatenate
#SBATCH --cpus-per-task=2
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/concatenate_%A_%a.out
#SBATCH --error=seq1/data/logs/concatenate_%A_%a.err
#SBATCH --array=1-256%48

SAMPLES_FILE=seq1/data/raw/samples_file_short_seq1.txt
SAMPLE=$(cat ${SAMPLES_FILE} | awk "NR == ${SLURM_ARRAY_TASK_ID}")
DATA_DIR="seq1/data/clean/trimgalore_seq1"
OUT_DIR='seq1/data/clean/concatenate'

# concatenate

cat ${DATA_DIR}/${SAMPLE}*_1.fq.gz > ${OUT_DIR}/${SAMPLE}_1.fq.gz
cat ${DATA_DIR}/${SAMPLE}*_2.fq.gz > ${OUT_DIR}/${SAMPLE}_2.fq.gz
```

## 1.1-extraction_blast.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=extraction
#SBATCH --cpus-per-task=4
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/extract_BLAST_ALEIX_%A_%a.out
#SBATCH --error=seq1/data/logs/extract_BLAST_ALEIX_%A_%a.err
#SBATCH --array=1-128%48 #CUIDADO EL NUMERO ESTE
#SBATCH --exclude=c[01-10]

#================================================

##########VARIABLES#########

# Load modules and apps

module load blast/2.7.1
module load seqkit

# Path to files

DATA_DIR=seq1/data/clean/concatenated/

FASTA_OUT_DIR=seq1/data/mtags
BLAST_OUT_DIR=seq1/data/blast

SAMPLE=$(ls ${DATA_DIR} | grep '^GC' | cut -f1,2 -d'_' | sort -u | awk "NR == ${SLURM_ARRAY_TASK_ID}")

DB_BLAST="../04-Databases/eukaryotesV4_extraction/Mitags_V4_ref_v15_BLAST"

# Parameters

NUM_THREADS=4

###########SCRIPT###########

seqs_original=$(echo $(zcat ${DATA_DIR}/${SAMPLE}*.fq*.gz | wc -l) / 4 | bc) # count total seqs in the clean fastq file

date
echo '# Convert to fasta'

zcat ${DATA_DIR}/${SAMPLE}*.fq*.gz | \
paste - - - - | \
cut -f 1,2 | \
sed 's/^@/>/' | \
sed 's/ /\//' | \
tr "\t" "\n" > ${FASTA_OUT_DIR}/${SAMPLE}.temp.fasta

seqs_fasta=$(grep -c '^>' ${FASTA_OUT_DIR}/${SAMPLE}.temp.fasta)

if [ "$seqs_fasta" != "$seqs_original" ]; then
echo 'WARNING: Number of sequences in fastq and fasta do not match'
fi

date
echo '# Mapping'
blastn \
 -max_target_seqs 1 \
 -db ${DB_BLAST} \
 -outfmt '6 qseqid sseqid pident length qcovhsp qstart qend sstart send evalue' \
 -perc_identity 90 \
 -qcov_hsp_perc 70 \
 -query ${FASTA_OUT_DIR}/${SAMPLE}.temp.fasta \
 -out ${BLAST_OUT_DIR}/${SAMPLE}.blast \
 -num_threads ${NUM_THREADS}

date
echo '# Blast finished'

mtags_map=$(awk '{print $1}' ${BLAST_OUT_DIR}/${SAMPLE}.blast | sort -u | wc -l)

echo '# Take hits'

awk '{print $1}' ${BLAST_OUT_DIR}/${SAMPLE}.blast | sort -u > ${BLAST_OUT_DIR}/${SAMPLE}.hits

date
echo '# Extracting sequences with seqkit'

seqkit \
grep -f ${BLAST_OUT_DIR}/${SAMPLE}.hits \
${FASTA_OUT_DIR}/${SAMPLE}.temp.fasta > ${FASTA_OUT_DIR}/${SAMPLE}.nolabel.fna

mtags_fna=$(grep -c '^>' ${FASTA_OUT_DIR}/${SAMPLE}.nolabel.fna)

if [ "$mtags_map" != "$mtags_fna" ]; then
echo 'WARNING: Total extracted sequences do not match with those in map'
fi

echo '# Remove wrapping and add barcodelabel'

SAMPLE_NOPAIR=$(echo ${SAMPLE} | sed 's/-r[12]//')
# SAMPLE_NOPAIR=$(echo ${SAMPLE} | sed 's/_[12]//')

cat ${FASTA_OUT_DIR}/${SAMPLE}.nolabel.fna | \
  awk '/^>/ {printf("%s%s\t",(N>0?"\n":""),$0);N++;next;} {printf("%s",$0);} END {printf("\n");}' | \
  tr '\t' '\n' | \
  sed "s/>.*/&;barcodelabel=${SAMPLE_NOPAIR};/" \
  > ${FASTA_OUT_DIR}/${SAMPLE}.mtags.fna

mtags_fna_label=$(grep -c '^>' ${FASTA_OUT_DIR}/${SAMPLE}.mtags.fna)

if [ "$mtags_fna" != "$mtags_fna_label" ]; then
echo 'WARNING: Fastas with and without label contain different sequences'
fi

#Removing intermediate files

rm ${FASTA_OUT_DIR}/${SAMPLE}.temp.fasta
rm ${FASTA_OUT_DIR}/${SAMPLE}.nolabel.fna

#Summary

echo "SUMMARY SAMPLE ${SAMPLE}; Initial seqs: $seqs_original; Fasta seqs: $seqs_fasta; mTags retrieved: $mtags_fna_label"
```

## 1.2-mtags_classification.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=classification
#SBATCH --cpus-per-task=24
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/classify_105_%J.out
#SBATCH --error=seq1/data/logs/classify_105_%J.err 

# mTags classification

# Load modules

module load usearch/9.2.64
module load python/3.8.5

# Files and paths

DATA_DIR='seq1/data/mtags'
DB='../04-Databases/eukaryotesV4_v5/eukaryotesV4_v5.fasta'
OUT_TABLE='seq1/data/'
OUT_MAP='seq1/data/uc_files'
OUT_NAME='easig_sags_105'
MTAGS_CONSENSUS_TAXONOMY=../03-Scripts/scripts_sags/mtags_consensus_tax_v2.py # python script to filter map
MAKE_OTU_TABLE=../03-Scripts/scripts_sags/make_otu_table.py # python script to create OTU table
FASTA=${DATA_DIR}/${OUT_NAME}_mtags.fasta

# Concatenate

cat ${DATA_DIR}/*mtags.fna > ${FASTA}

# Top hits map

usearch \
-usearch_local ${FASTA} \
-db ${DB} \
-uc ${OUT_MAP}/${OUT_NAME}_tophits.uc \
-id 0.97 \
-mincols 105 \ #original was 70
-strand both \
-top_hits_only \
-maxaccepts 0 \
-maxrejects 0 \
-threads 24

# Make consensus taxonomy

${MTAGS_CONSENSUS_TAXONOMY} \
  --tax_separator '_' \
  --tax_sense 'asc' \
  --pair_separator '/' \
  --output_file ${OUT_MAP}/${OUT_NAME}.uc \
  ${OUT_MAP}/${OUT_NAME}_tophits.uc

# Make otu table

${MAKE_OTU_TABLE} \
  --sample_identifier 'barcodelabel=' \
  --output_file ${OUT_TABLE}/${OUT_NAME}_otuTable.txt \
  ${OUT_MAP}/${OUT_NAME}.uc
```

## 1.3-process_OTU.R

```
library(tidyverse)
library(reshape2)
library(readr)
library(stringr)
library(readxl)
library(dplyr)

getwd()

seq_easig_sags_A105_otuTable <- read_delim("seq2_easig_sags_A105_otuTable.txt", 
                                           "\t", escape_double = FALSE, trim_ws = TRUE)

otu <- seq_easig_sags_A105_otuTable

#sapply(otu, class) 

otus_melt <- melt(seq_easig_sags_A105_otuTable)

names <- separate(otus_melt, OTUId,
                  into = c("taxa", "group", "supergroup"), sep = "_")

names$variable <- sapply(names$variable, as.character)
names$value <- sapply(names$value, as.integer)

names <- arrange(names, desc(value))

#base <- read.table("names2.txt", header = TRUE)

names <- names[,c(4,1,2,3,5)]
colnames(names) <- c("sample", "specie", "group", "supergroup", "mtags")

base <- names
nozero <- which(base$mtags != 0)
base <- base[nozero,] # keep only rows with value > 0

NAs <- which(base$group == "NA")
base <- base[-NAs,] # remove NAs in group column

bsort <- base[with(base, order(sample,-mtags)),]

#head(bsort)

#write.csv(bsort, "bsort2_og.csv")

## 3 LISTS ##

# CHARACTER LIST

lgroup <- list()

for (x in bsort$sample){
  g <- c()
  w <- which(bsort$sample == x)
  g <- append(g, as.character(bsort[w, "group"]))
  lgroup[[x]] <- g
}

#head(lgroup)

# MTAGS LIST

lmtags <- list()

for (x in bsort$sample){
  g <- c()
  w <- which(bsort$sample == x)
  g <- append(g, as.character(bsort[w, "mtags"]))
  lmtags[[x]] <- g
}

#head(lmtags)

# get list with row nums of each sample

l2 <- list()

for (x in bsort$sample){
  g <- c()
  w <- which(bsort$sample == x)
  g <- append(g, w)
  l2[[x]] <- g
  
}

###################
# NEW CLEAN TABLE #
###################

total_n <- length(unique(bsort$sample))
newdf2 <- data_frame(data.frame(matrix(nrow = 0, ncol = 0)))  

for(n in 1:total_n){
    
    sample <- unique(bsort$sample)[n]
    total_n <- length(unique(bsort$sample))
    
    x <- unique(lgroup[[n]])[1] 
        
    a <- l2[[n]][1]
    b <- l2[[n]][length(l2[[n]])]
        
    t <- which(bsort[a:b,"group"] == x)
          
    values <- bsort[a:b, "mtags"][t]
          
    suma <- sum(bsort[a:b,"mtags"][t])
    suma_total <- sum(bsort[a:b,"mtags"])
     
    purity <- round(100*suma/suma_total,1)
    
    len <- length(as.character(bsort[a:b, "specie"][t]))
            
    NAS <- which(is.na(as.character(bsort[a:b, "specie"][t])) == TRUE)
    
    nc <- c()
    
    for(g in unique(lgroup[[n]])[-1]){
        j <- which(bsort[a:b,"group"] == g)
        
        o <- bsort[a:b,"mtags"][j]
        
        p <- paste0(lgroup[[n]][j], "(", o, ")")
        
        nc <-  append(nc, p) 
    }
    
    rest_group <-  paste(nc, collapse=",")
    
    if (len > 1){
        
        if (is.na(as.character(bsort[a:b, "specie"][t][1]))){
            
            if(length(unique(lgroup[[n]])) > 1){
                if(unique(lgroup[[n]])[1] != unique(lgroup[[n]])[2]){
                    main_group <- unique(lgroup[[n]])[1]
                } else{
                    main_group <- unique(lgroup[[n]])
                    }
            } else{
                if(lgroup[[n]][1] != lgroup[[n]][2]){
                    main_group <- unique(lgroup[[n]])[1]
                } else{
                    main_group <- unique(lgroup[[n]])
                }
            }
        
        own <- values[2] 
        extra <- values[NAS][1]
        
        main_specie <- bsort[a:b, "specie"][t][2]
        
        c <- c()
        c <- append(c, c(sample, suma_total, main_group, suma, purity, main_specie, own, extra, rest_group))
        
        newdf2 <- rbind(newdf2, c)
        
    } else{
        
        main_group <- unique(lgroup[[n]])[1]
        
        own <- values[1] 
        extra <- values[NAS][1]
        
        main_specie <- bsort[a:b, "specie"][t][1]
        
        c <- c()
        c <- append(c, c(sample, suma_total, main_group, suma, purity, main_specie, own, extra, rest_group))
        
        newdf2 <- rbind(newdf2, c)
    }
        
    } else{
        main_group <- unique(lgroup[[n]])[1]
        
        own <- values[NAS][1]
        extra <- ""
        
        main_specie <- bsort[a:b, "specie"][t][1]
        
        c <- c()
        c <- append(c, c(sample, suma_total, main_group, suma, purity, main_specie, own, purity, rest_group))
        
        newdf2 <- rbind(newdf2, c)
    }
}

colnames(newdf2) <- c("sample", "mtags", "main_group", "total_group", "purity(%)", "main_specie", "own", "from_1st_NA", "other_groups")


#write_csv(newdf2, "seq2_table_clean_v2.csv")
```

## 2-spades_assembly.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=spades
#SBATCH --cpus-per-task=24
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/spades_%A_%a.out
#SBATCH --error=seq1/data/logs/spades_%A_%a.err 
#SBATCH --array=1-128%12

#================================================

##########VARIABLES#########

# Load modules

module load spades

# Path to files

DATA_DIR='seq1/data/clean/concatenated/'

#00_Kapa_SAGs, text file with SAGs codes of reads files

SAMPLE=$(ls ${DATA_DIR} | cut -f1,2 -d'_' | sort -u | awk "NR == ${SLURM_ARRAY_TASK_ID}")
OUT_DIR="seq1/data/clean/assembly/${SAMPLE}"
mkdir ${OUT_DIR}

# Parameters

NUM_THREADS=24

###########SCRIPT###########

spades.py \
 -1 ${DATA_DIR}/${SAMPLE}_1.fq.gz \
 -2 ${DATA_DIR}/${SAMPLE}_2.fq.gz \
 -t ${NUM_THREADS} \
 --sc \
 -k 21,33,55,77,99 \
 -o ${OUT_DIR}
```

## 3.1-quast_busco_tiara_updated.sh 

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=qbt
#SBATCH --cpus-per-task=6
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/quastbusco_%A_%a.out
#SBATCH --error=seq1/data/logs/quastbusco_%A_%a.err
#SBATCH --array=1-128%16

#================================================

##########VARIABLES#########

# Path to files

DATA_DIR='seq1/data/clean/'
SAMPLE=$(ls ${DATA_DIR} | awk "NR == ${SLURM_ARRAY_TASK_ID}")

BUSCO_db=/mnt/lustre/scratch/eukaryota_odb10/

NUM_THREADS=24

mkdir -p ${DATA_DIR}/qbt

mkdir -p ${DATA_DIR}/qbt/quast/
mkdir -p ${DATA_DIR}/qbt/busco/
mkdir -p ${DATA_DIR}/qbt/tiara/

#QUAST

module load quast

quast.py \
 --contig-thresholds 0,1000,3000,5000 \
 -o ${DATA_DIR}/qbt/quast/${SAMPLE} \
 -t ${NUM_THREADS} \
 ${DATA_DIR}/assembly/${SAMPLE}/scaffolds.fasta


#BUSCO

module load busco/5.4.6
conda activate busco-5.4.6

cd ${DATA_DIR}/qbt/busco/

export AUGUSTUS_CONFIG_PATH="../../config/" # find config file in easig_sags/xabi_sags/all/data/clean/config/

busco \
 --in ../../assembly/${SAMPLE}/scaffolds.fasta \
 -o ${SAMPLE} \
 -l ${BUSCO_db} \
 -m geno

cd ../../../../

#TIARA

module load tiara

tiara \
 -i ${DATA_DIR}/assembly/${SAMPLE}/scaffolds.fasta \
 -o ${DATA_DIR}/qbt/tiara/${SAMPLE}
```

## 3.3-report_quast_busco_tiara_updated.sh

```
#!/bin/sh

mkdir -p data/clean/qbt/all_reports

####

DATA_DIR=data/clean/qbt/busco/
OUT_FILE=data/clean/qbt/all_reports/busco_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | grep 'GC' | head -1)
HEADERS=$(cat ${DATA_DIR}/${HEADERS_SAMPLE}/short_summary_*txt | grep -v '^#' | sed '/^$/d' | grep -v '%' | perl -pe 's/.*\d+\s+//' | tr '\n' '\t')

echo -e "Sample\t${HEADERS}" > ${OUT_FILE}
 
for SAMPLE in $(ls ${DATA_DIR} | grep '^GC')
do
  REPORT=$(cat ${DATA_DIR}/${SAMPLE}/short_summary_*txt | \
  grep -v '^#' | perl -pe 's/^\n//' | awk '{print $1}' | tr '\n' '\t')
  echo -e "${SAMPLE}\t${REPORT}" >> ${OUT_FILE}
done


####

DATA_DIR=data/clean/qbt/tiara/
OUT_FILE=data/clean/qbt/all_reports/tiara_report.txt

for SAMPLE in $(ls ${DATA_DIR} | grep '^GC')
do
  cat ${DATA_DIR}/log_${SAMPLE} | \
  grep -e 'archaea' -e 'bacteria' -e 'eukarya' -e 'organelle' -e 'unknown' | \
  awk -v var=${SAMPLE} '{print var$0}' OFS='\t' \
  >> ${OUT_FILE}
done

####

DATA_DIR=data/clean/qbt/quast/
OUT_FILE=data/clean/qbt/all_reports/quast_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | grep 'GC' | head -1)
HEADERS=$(cat ${DATA_DIR}/${HEADERS_SAMPLE}/transposed_report.tsv | head -1)

echo -e "Sample\t${HEADERS}" > ${OUT_FILE}

for SAMPLE in $(ls ${DATA_DIR} | grep '^GC')
do
  REPORT=$(cat ${DATA_DIR}/${SAMPLE}/transposed_report.tsv | tail -1)
  echo -e "${SAMPLE}\t${REPORT}" >> ${OUT_FILE}
done
```
Run it interactively as follows: 

```
bash 3.3-report_quast_busco_tiara_updated.sh
```  

## 3.4-qbt_summary.R

```
### Load libraries

library(readr)
library(tidyverse)
library(readxl)

getwd()
#setwd("Desktop/ICM-CSIC/easig_sags/BINNING (SOLA_MAGS_Fran_Latorre)/")

### Main directory

DATA_DIR <- "data/clean/qbt/all_reports/"

### Re-format + clean unknowks from TIARA

tiara <- read_tsv(sprintf("%stiara_report.txt", DATA_DIR), col_names = FALSE)

tiara <- separate(tiara, X2, c("type", "num"))

tiaradf <- as.data.frame(tiara)

vec <- c()

for (x in 1:(nrow(tiaradf)-1)) {
    
    if (tiaradf[x,2] ==  tiaradf[x+1,2] && tiaradf[x,1] ==  tiaradf[x+1,1]){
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

write_tsv(tiaraclean, sprintf("%stiara_report.tsv", DATA_DIR))


tiara_new <- read_tsv(sprintf("%stiara_report.tsv", DATA_DIR))


data_wide <- spread(tiara_new, type, num)

tiara_perf <- tiara_new %>% mutate(X1 = factor(X1, levels = unique(X1))) %>% spread(type, num)

write_tsv(tiara_perf, sprintf("%stiara_report_GOOD.tsv", DATA_DIR))


### Read QUAST, BUSCO & TIARA report files

rm(list = ls())

DATA_DIR <- "data/clean/qbt/all_reports/"

quast <- read_tsv(sprintf("%squast_report.txt", DATA_DIR))
busco <- read_tsv(sprintf("%sbusco_report.txt", DATA_DIR))
tiara <- read_tsv(sprintf("%stiara_report_GOOD.tsv", DATA_DIR))

base <- data.frame(matrix(NA, nrow = nrow(quast), ncol = 17))

colnames(base) <- c("Sample", "Mb (>= 0 )", "Mb (> =1k)", "Mb (>= 3kb)", "Mb (>= 5Kb)", "contigs (>= 1Kb)", "contigs (>= 3Kb)", "contigs (>= 5Kb)", "Largest contig", "GC (%)", "N50", "Complete BUSCOs", "Fragmented BUSCOs", "Completeness (%) (out of 255)", "%-bact", "%-euk", "all tiara")

### QUAST 

base$Sample <- quast$Sample

base[2:5] <- round(quast[7:10] / 1000000, 2)

base[6:8] <- quast[4:6]

base$`Largest contig` <- quast$`Largest contig`

base$`GC (%)` <- quast$`GC (%)`

base$N50 <- quast$N50


### BUSCO

base$`Complete BUSCOs` <- busco$X5

base$`Fragmented BUSCOs` <- busco$X7

base$`Completeness (%) (out of 255)` <- round(100*(base$`Complete BUSCOs` + base$`Fragmented BUSCOs`)/255, 2)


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

write_tsv(base, sprintf("%sQBT_summary.tsv", DATA_DIR))
```

## filter_length_contigs.sh

```
#!/bin/bash

#SBATCH --account=emm2
#SBATCH --job-name=filter_vsearch
#SBATCH --cpus-per-task=8
#SBATCH --ntasks-per-node=1
#SBATCH --output=data/logs/filter_vsearch_%A_%a.out
#SBATCH --error=data/logs/filter_vsearch_%A_%a.err
#SBATCH --array=1-237%2

#================================================

SAMPLE=$(cat data/clean/237_new_samples.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

module load vsearch

OUT='data/clean/filter1000'

mkdir -p ${OUT}

MIN_LEN=1000

vsearch \
 --fastx_filter ../assembly/${SAMPLE}/scaffolds.fasta \
 --fastq_minlen ${MIN_LEN} \
 --fastaout ${OUT}/${SAMPLE}_filter1000.fasta
```

### tiara_only.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=tiara2
#SBATCH --cpus-per-task=8
#SBATCH --ntasks-per-node=1
#SBATCH --output=data/logs/tiara2_%A_%a.out
#SBATCH --error=data/logs/tiara2_%A_%a.err
#SBATCH --array=1-384%4

#================================================

##########VARIABLES#########

# Path to files

DATA_DIR='data/clean/'

SAMPLE=$(cat ${DATA_DIR}/samples_file.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")


NUM_THREADS=6


mkdir -p ${DATA_DIR}/qbt/tiara2/


module load tiara

tiara \
 -i ../assembly/${SAMPLE}/scaffolds.fasta \
 -o data/clean/qbt/tiara2/${SAMPLE}
```


## grep_remove_bac_arch_pro.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=grep_remove_scaff
#SBATCH --cpus-per-task=8
#SBATCH --ntasks-per-node=1
#SBATCH --output=data/logs/grepremove_%A_%a.out
#SBATCH --error=data/logs/grepremove_%A_%a.err
#SBATCH --array=1-237%2

#================================================

SAMPLE=$(cat data/clean/237_new_samples.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

mkdir -p data/clean/toremove
mkdir -p data/clean/tiara_clean_filter1000

grep bacteria data/clean/qbt/tiara2/${SAMPLE} | awk '{print $1}' > data/clean/toremove/${SAMPLE}_toremove.txt

grep archaea data/clean/qbt/tiara2/${SAMPLE} | awk '{print $1}' >> data/clean/toremove/${SAMPLE}_toremove.txt

grep prokarya data/clean/qbt/tiara2/${SAMPLE} | awk '{print $1}' >> data/clean/toremove/${SAMPLE}_toremove.txt


module load seqkit
seqkit grep \
 -v data/clean/filter1000/${SAMPLE}_filter1000.fasta \
 -f data/clean/toremove/${SAMPLE}_toremove.txt > data/clean/tiara_clean_filter1000/${SAMPLE}_clean_filter1000.fasta
```

## 0-blast_SAGs_pr2.sh

```

#SBATCH --account=emm2
#SBATCH --job-name=blast_pr2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --output=data/logs/blast_SAGS_pr2_%J.out
#SBATCH --error=data/logs/blast_SAGS_pr2_%J.err
#SBATCH --array=1-384%8

# Load modules

module load blast


SAMPLE=$(cat data/clean/samples_file.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

# Blast DB's

DB_BLAST="../../../04-Databases/pr2/blastdb/pr2_version_4.14.0_SSU_taxo_long"

# Run name

RUN_NAME=$(echo ${SAMPLE} | awk -F'/' '{print $NF}') # take run name from fasta

# Out dir and filenames

DB_NAME=$(echo ${DB_BLAST} | awk -F'/' '{print $NF}') # take db name from db

OUT_DIR="data/clean/blast_pr2/blast_results/"

mkdir -p ${OUT_DIR}

THREADS=24

# BLAST

date
echo "Blast against all ${DB_NAME}"
blastn \
 -max_target_seqs 1 \
 -db ${DB_BLAST} \
 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue stitle slen qlen' \
 -perc_identity 90 \
 -query ../assembly/${SAMPLE}/scaffolds.fasta \
 -out ${OUT_DIR}/${SAMPLE}.out \
 -evalue 1e-150 \
 -num_threads ${THREADS}

### Best hit

LC_ALL=C sort \
 -k1,1 -k9,9g \
 ${OUT_DIR}/${SAMPLE}.out | \
 sort -u -k1,1 --merge > ${OUT_DIR}/${SAMPLE}_best_hit.txt

date
echo 'Blast finished'
```

## 1-concatenate_blast_pr2_sample_add_col.sh

```
#!/bin/bash

#SBATCH --account=emm2
#SBATCH --job-name=blast
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24


for SAMPLE in $(cat data/clean/samples_file.txt);
do

 awk -v S=$SAMPLE '{print S,$0}' data/clean/blast_pr2/blast_results/${SAMPLE}_best_hit.txt >> data/clean/blast_pr2/conc_blast_pr2.txt

done
```

## 2-get_sample_node_get_scaffolds_pr2.sh

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=copy_contig
#SBATCH --cpus-per-task=6
#SBATCH --ntasks-per-node=1
#SBATCH --mem=200G

module load seqkit

DATA_DIR=data/clean/blast_pr2

awk '{print $1"\t"$2}' ${DATA_DIR}/conc_blast_pr2.txt | uniq > ${DATA_DIR}/sample_node_pr2.txt

for SAMPLE in $(awk '{print $1}' data/clean/samples_file.txt);
do

 NODE=$(grep $SAMPLE ${DATA_DIR}/sample_node_pr2.txt | awk '{print $2}');

 for x in $(echo $NODE);
 do

  KEY=$(echo ${x%_length*});

  for k in $(echo $KEY);
  do

   seqkit grep -rp ${x} ../assembly/${SAMPLE}/scaffolds.fasta | sed "s|${x}|${SAMPLE}_${KEY}|g" >> ${DATA_DIR}/scaffolds_blast_pr2.fasta;

  done;
 done;
done;
```



## 03_Augustus_prediction_DLE.slurm

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=aug
#SBATCH --cpus-per-task=18
#SBATCH --mem=100G
#SBATCH --ntasks-per-node=1
#SBATCH --output=data/logs/aug_%A_%a.out
#SBATCH --error=data/logs/aug_%A_%a.err 
#SBATCH --array=1-239%10

#================================================	

##########VARIABLES#########

SAMPLE=$(cat data/clean/samples_file_239_sorted.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

ASS_DIR=../assembly/
BUS_DIR=../all/data/clean/qbt/busco/

RES_DIR=/data/clean/augustus_results/

mkdir -p RES_DIR

# Load modules

module load blast/2.7.1

# Parameters
		
NUM_THREADS=18

###########SCRIPT###########

#cd ${DATA_DIR}

#Runing Augustus

#export PATH=$PATH:/mnt/lustre/repos/bio/projects/MassanaLab/Programs/augustus/bin
#export PATH=$PATH:/mnt/lustre/repos/bio/projects/MassanaLab/Programs/augustus/scripts/
#export AUGUSTUS_CONFIG_PATH=seq1/data/clean/augustus/config/
#export AUGUSTUS_CONFIG_PATH=/mnt/lustre/repos/bio/projects/MassanaLab/Programs/augustus/config/

export AUGUSTUS_CONFIG_PATH=/mnt/lustre/repos/bio/projects/MassanaLab/easig_sags/seq2/data/clean/augustus/config
export PATH=$PATH:/mnt/lustre/repos/bio/projects/MassanaLab/easig_sags/seq2/data/clean/augustus/bin
export PATH=$PATH:/mnt/lustre/repos/bio/projects/MassanaLab/easig_sags/seq2/data/clean/augustus/scripts


export PATH=$PATH:/mnt/lustre/repos/bio/projects/MassanaLab/Programs/scipio/


#Runing Augustus
module load perl

##Preparing training files

mkdir -p ${RES_DIR}/${SAMPLE}

cd ${RES_DIR}/${SAMPLE}

cat ${BUS_DIR}/run_${SAMPLE}/single_copy_busco_sequences/*.faa | sed "s/\:.*asta\:/_/g" > ${SAMPLE}_busco.fasta

perl /mnt/lustre/repos/bio/projects/MassanaLab/Programs/scipio/scipio.pl ${ASS_DIR}/${SAMPLE}/scaffolds.fasta ${SAMPLE}_busco.fasta > ${SAMPLE}_scipiout

cat ${RES_DIR}/${SAMPLE}/${SAMPLE}_scipiout | perl /mnt/lustre/repos/bio/projects/MassanaLab/Programs/augustus/scripts/yaml2gff.1.4.pl --filterstatus=\"incomplete\"> ${SAMPLE}_yamlout.gff

perl /mnt/lustre/repos/bio/projects/MassanaLab/Programs/augustus/scripts/scipiogff2gff.pl --in=${RES_DIR}/${SAMPLE}/${SAMPLE}_yamlout.gff --out=${SAMPLE}_traingenes.gff

##generating training file

perl /mnt/lustre/repos/bio/projects/MassanaLab/Programs/augustus/scripts/autoAug_DLEEE2.pl --species=${SAMPLE} --genome=${ASS_DIR}/${SAMPLE}/scaffolds.fasta --trainingset=${SAMPLE}_traingenes.gff

##runing Augustus
/mnt/lustre/repos/bio/projects/MassanaLab/Programs/augustus/bin/augustus --species=${SAMPLE} ${ASS_DIR}/${SAMPLE}/scaffolds.fasta > ${SAMPLE}_augustus.gff

##Generating protein and transcript sequences from gff file
perl /mnt/lustre/repos/bio/projects/MassanaLab/Programs/augustus/scripts/getAnnoFasta.pl ${RES_DIR}/${SAMPLE}/${SAMPLE}_augustus.gff --seqfile=${ASS_DIR}/${SAMPLE}/scaffolds.fasta  --chop_cds

##Parsing sequences and adding Species name on each transcript and protein

cat ${SAMPLE}_augustus.codingseq | sed "s/>/>${SAMPLE}_/g" > ${SAMPLE}_cdna.fna

cat ${SAMPLE}_augustus.aa | sed "s/>/>${SAMPLE}_/g" > ${SAMPLE}_prot.faa

#cd ../	
```

## 09_eggnog.slurm

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=eggnog
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/egg_%A_%a.out
#SBATCH --error=seq1/data/logs/egg_%A_%a.err
#SBATCH --array=1-69%5

#================================================

##########VARIABLES#########

SAMPLE=$(cat seq1/data/clean/keep.txt  | awk "NR == ${SLURM_ARRAY_TASK_ID}")

DATA_SAG=/mnt/lustre/repos/bio/projects/MassanaLab/easig_sags/seq1/data/clean/results/

#hay que definir un DATA_OUT, crear una carpeta especifica para output de eggnog (o meterlo en results)

DATA_OUT=/mnt/lustre/repos/bio/projects/MassanaLab/easig_sags/seq1/data/clean/eggnog_output/

cd ${DATA_OUT}

module load eggnog-mapper
source activate eggnog-mapper

emapper.py -i ${DATA_SAG}/${SAMPLE}/${SAMPLE}*.faa -o ${DATA_SAG}/${SAMPLE}/${SAMPLE}_eggnog --cpu 8
```

# CESGA

## spades_67_lustre_scratch.sh

```
#!/bin/bash

#SBATCH --time=6:00:00
#SBATCH --job-name=spades67
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=100GB
#SBATCH --output=data/logs/spades67_ltscratch_%A_%a.out
#SBATCH --error=data/logs/spades67_ltscratch_%A_%a.err
#SBATCH --array=51-67%10

module load spades

DATA_DIR='~/store/67_raw/'

SAMPLE=$(cat /home/csic/eyg/gmf/data/clean/samples_file_67.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

#actually, its better if outputs are stored in $STORE rather than $LUSTRE. Or keep it as it is, but remember to later move 'spades67'  folder to $STORE .

OUT_DIR_S=${LUSTRE}/spades67/scaffolds
OUT_DIR_C=${LUSTRE}/spades67/contigs

mkdir -p ${OUT_DIR_S}
mkdir -p ${OUT_DIR_C}

NUM_THREADS=24

cd $LUSTRE_SCRATCH
mkdir -p spades
cd spades

spades.py \
 -1 ${DATA_DIR}/${SAMPLE}_1.fq.gz \
 -2 ${DATA_DIR}/${SAMPLE}_2.fq.gz \
 -t ${NUM_THREADS} \
 -m 100 \
 --sc \
 -k 21,33,55,77,99,127 \
 -o ${SAMPLE}


cp ${LUSTRE_SCRATCH}/spades/${SAMPLE}/scaffolds.fasta ${OUT_DIR_S}/${SAMPLE}_scaffolds.fasta
cp ${LUSTRE_SCRATCH}/spades/${SAMPLE}/contigs.fasta ${OUT_DIR_C}/${SAMPLE}_contigs.fasta
```

## qbt_summary.R

```
rm(list = ls())

### Load libraries

library(readr)
#library(tidyverse)
library(dplyr)
library(tidyr)
library(readxl)

### Main directory

DATA_DIR <- "data/clean/qbt/all_reports/"

### Re-format + clean unknowks from TIARA

tiara <- read_tsv(sprintf("%stiara_report.txt", DATA_DIR), col_names = FALSE)

tiara <- separate(tiara, X2, c("type", "num"))

tiaradf <- as.data.frame(tiara)

tiaradf$num <- as.numeric(tiaradf$num)

summed_data <- tiaradf %>%
    group_by(X1, type) %>%
    summarise(num = sum(num))

data_wide <- spread(summed_data, type, num)

write_tsv(data_wide, sprintf("%stiara_report_GOOD.tsv", DATA_DIR))

#################################################################################################################
### Read QUAST, BUSCO & TIARA report files
#################################################################################################################

rm(list = ls())

DATA_DIR <- "data/clean/qbt/all_reports/"

quast <- read_tsv(sprintf("%squast_report.txt", DATA_DIR))
busco <- read_tsv(sprintf("%sbusco_report.txt", DATA_DIR))
tiara <- read_tsv(sprintf("%stiara_report_GOOD.tsv", DATA_DIR))

base <- data.frame(matrix(NA, nrow = nrow(quast), ncol = 21))


colnames(base) <- c("Sample", "Mb (>= 0 )", "Mb (> =1k)", "Mb (>= 3kb)", "Mb (>= 5Kb)", "contigs (>= 1Kb)", "contigs (>= 3Kb)", "contigs (>= 5Kb)", "Largest contig", "GC (%)", "N50", "Complete BUSCOs", "Fragmented BUSCOs", "Completeness (%) (out of 255)", "%-bact", "%-euk", "%-mit", "%-org", "%-plas", "%-unk", "all tiara")

### QUAST 

base$Sample <- quast$Sample

base[2:5] <- round(quast[7:10] / 1000000, 2)

base[6:8] <- quast[4:6]

base$`Largest contig` <- quast$`Largest contig`

base$`GC (%)` <- quast$`GC (%)`

base$N50 <- quast$N50


### BUSCO

colnames(busco) <- c("Sample", "X", "Results", "Complete", "Complete and Single", "Complete and Duplicated", "Fragmented", "Missing", "X2", "X3", "X4")

#base$`Complete BUSCOs` <- as.numeric(busco[,5])

base$`Complete BUSCOs` <-  busco$Complete

base$`Fragmented BUSCOs` <- busco$Fragmented

base$`Completeness (%) (out of 255)` <- round(100*(base$`Complete BUSCOs` + base$`Fragmented BUSCOs`)/255, 2)


### TIARA

tiara <- read_tsv(sprintf("%stiara_report_GOOD.tsv", DATA_DIR))

for (i in 1:dim(tiara)[1]){
  for (j in 1:dim(tiara)[2]){
    if (is.na(tiara[i,j]) == TRUE){
      tiara[i,j] = 0
    }
  }
}

base$`all tiara` <- rowSums(tiara[,2:ncol(tiara)])

base$`%-euk` <- round(100* tiara$eukarya / base$`all tiara`, 1)

base$`%-mit` <- round(100* tiara$mitochondrion / base$`all tiara`, 1)

base$`%-org` <- round(100* tiara$organelle / base$`all tiara`, 1)

base$`%-plas` <- round(100* tiara$plastid / base$`all tiara`, 1)

base$`%-unk` <- round(100* tiara$unknown / base$`all tiara`, 1)

if ("bacteria" %in% colnames(tiara)) {
    base$`%-bact` <- round(100* tiara$bacteria / base$`all tiara`, 1)
} else {
    base$`%-bact` <- 0
}

### Write final summary table

write_tsv(base, sprintf("%sQBT_summary_252.tsv", DATA_DIR))

```