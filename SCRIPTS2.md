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

## spades_127_sel252.sh 

(CESGA Ramon, MODIFICAR porque ahora es solo P1_P2)

```
#!/bin/bash

#SBATCH --time=24:00:00
#SBATCH --job-name=spades12
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=100GB
#SBATCH --output=data/logs/spades_%J.out
#SBATCH --error=data/logs/spades_%J.err
#SBATCH --array=1-30%10

module load spades

DATA_DIR='~/lustre/sags/'

SAMPLE=$(cat data/clean/ramon_sel_P1_P2.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

OUT_DIR=${LUSTRE}/guillem_spades/data/clean/assembly_P1_P2/${SAMPLE}

mkdir -p ${OUT_DIR}

NUM_THREADS=24

spades.py \
 -1 ${DATA_DIR}/${SAMPLE}_R1_001_val_1.fq.gz \
 -2 ${DATA_DIR}/${SAMPLE}_R2_001_val_2.fq.gz \
 -t ${NUM_THREADS} \
 -m 100 \
 --sc \
 -k 21,33,55,77,99,127 \
 -o ${OUT_DIR}
```

## QBT_DAVID_52.sh 

(en mi CESGA, es el QBT más actual, del 13 de Junio) 

```
#!/bin/bash

#SBATCH --time=00:30:00
#SBATCH --job-name=qbt
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH --mem=5GB
#SBATCH --output=data/logs/qbt_david_52_%A_%a.out
#SBATCH --error=data/logs/qbt_david_52_%A_%a.err
#SBATCH --array=51-52%2

SAMPLE=$(cat store/BL_SAGS_052018/List | awk "NR == ${SLURM_ARRAY_TASK_ID}") # 52

#####################################

mkdir -p ~/lustre/qbt_david_52/quast/

~/store/quast/metaquast.py \
 --contig-thresholds 0,1000,3000,5000 \
 -o ~/lustre/qbt_david_52/quast/${SAMPLE} \
 ~/store/BL_SAGS_052018/${SAMPLE}/*_assembly.fasta

#####################################

module load cesga/2020

mkdir -p ~/lustre/qbt_david_52/tiara/

~/.local/bin/tiara \
 -i ~/store/BL_SAGS_052018/${SAMPLE}/*_assembly.fasta \
 -o ~/lustre/qbt_david_52/tiara/${SAMPLE}

#####################################

module load gcc/system busco/5.3.2

mkdir -p ~/lustre/qbt_david_52/busco/

BUSCO_db=eukaryota_odb10

busco \
 --in ~/store/BL_SAGS_052018/${SAMPLE}/*_assembly.fasta \
 -o lustre/qbt_david_52/busco/${SAMPLE} \
 -l ${BUSCO_db} \
 -m genome \
 --cpu ${SLURM_CPUS_PER_TASK}
```

## qbt_david_52_report.sh

```
#!/bin/sh

mkdir -p ~/lustre/qbt_david_52/all_reports


DATA_DIR=~/lustre/qbt_david_52/busco/
OUT_FILE=~/lustre/qbt_david_52/all_reports/busco_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | grep 'A' | head -1)
HEADERS=$(cat ${DATA_DIR}/${HEADERS_SAMPLE}/short_summary.specific.eukaryota_odb10.${HEADERS_SAMPLE}.txt | grep -v '^#' | sed '/^$/d' | grep -v '%' | perl -pe 's/.*\d+\s+//' | tr '\n' '\t')

echo -e "Sample\t${HEADERS}" > ${OUT_FILE}

for SAMPLE in $(ls ${DATA_DIR})
do
  REPORT=$(cat ${DATA_DIR}/${SAMPLE}/short_summary.specific.eukaryota_odb10.${SAMPLE}.txt | \
  grep -v '^#' | perl -pe 's/^\n//' | awk '{print $1}' | tr '\n' '\t')
  echo -e "${SAMPLE}\t${REPORT}" >> ${OUT_FILE}
done


DATA_DIR=~/lustre/qbt_david_52/tiara/
OUT_FILE=~/lustre/qbt_david_52/all_reports/tiara_report.txt

for SAMPLE in $(ls ${DATA_DIR})
do
  cat ${DATA_DIR}/${SAMPLE} | \
  grep -e 'archaea' -e 'bacteria' -e 'eukarya' -e 'organelle' -e 'unknown' -e 'prokarya' -e 'mitochondrion' -e 'plastid' | \
  awk -v var=${SAMPLE} '{print var$0}' OFS='\t' \
  >> ${OUT_FILE}
done


DATA_DIR=~/lustre/qbt_david_52/quast/
OUT_FILE=~/lustre/qbt_david_52/all_reports/quast_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | grep 'A' | head -1)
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
bash qbt_david_52_report.sh
```  

## qbt_david_52_summary.R

```
rm(list = ls())

getwd()
setwd("/home/guillem/Desktop/ICM-CSIC/QBT_DAVID_52/")

library(readr)
library(dplyr)
library(tidyr)
library(readxl)

DATA_DIR <- "all_reports/"

quast <- read_tsv(sprintf("%squast_report.txt", DATA_DIR))
busco <- read_tsv(sprintf("%sbusco_report.txt", DATA_DIR))


tiara <- read_tsv(sprintf("%stiara_report.txt", DATA_DIR), col_names = c('Sample', 'tiara'))

tiara <- tiara[1:166,] %>% 
    separate(tiara, sep = ': ', into = c('tax','n')) %>% 
    mutate(n = as.numeric(n)) %>% 
    group_by(Sample, tax) %>% 
    summarise(n = sum(n)) |> 
    pivot_wider(names_from = tax, values_from = n) |> 
    mutate_at(vars(-Sample), ~replace_na(., 0))
    
    
exclude_cols <- c("Sample", "mitochondrion", "plastid")

# Identify the columns to sum (all columns except those in exclude_cols)
cols_to_sum <- setdiff(colnames(tiara), exclude_cols)

# Sum the existing columns and create a new column
tiara <- tiara %>%
    mutate(all_tiara = rowSums(across(all_of(cols_to_sum)), na.rm = TRUE))


base <- data.frame(matrix(NA, nrow = nrow(quast), ncol = 14))

colnames(base) <- c("Sample", "Mb (>= 0 )", "Mb (> =1k)", "Mb (>= 3kb)", "Mb (>= 5Kb)", "contigs (>= 1Kb)", "contigs (>= 3Kb)", "contigs (>= 5Kb)", "Largest contig", "GC (%)", "N50", "Complete BUSCOs", "Fragmented BUSCOs", "Completeness (%) (out of 255)")


### QUAST 

base$Sample <- quast$Sample

base[2:5] <- round(quast[7:10] / 1000000, 2)

base[6:8] <- quast[4:6]

base$`Largest contig` <- quast$`Largest contig`

base$`GC (%)` <- quast$`GC (%)`

base$N50 <- quast$N50


### BUSCO

colnames(busco) <- c("Sample", "X", "Results", "Complete", "Complete and Single", "Complete and Duplicated", "Fragmented", "Missing", "X2", "X3", "X4")

base$`Complete BUSCOs` <-  busco$Complete

base$`Fragmented BUSCOs` <- busco$Fragmented

base$`Completeness (%) (out of 255)` <- round(100*(base$`Complete BUSCOs` + base$`Fragmented BUSCOs`)/255, 2)


### TIARA

tiara <- select(tiara, Sample, all_of(cols_to_sum), mitochondrion, plastid, all_tiara)

base2 <- left_join(base, tiara, by = "Sample")

### Write final summary table

colnames(base2) <- c("Sample", "Mb (>= 0 )", "Mb (> =1k)", "Mb (>= 3kb)", "Mb (>= 5Kb)", "contigs (>= 1Kb)", "contigs (>= 3Kb)", "contigs (>= 5Kb)", "Largest contig", "GC (%)", "N50", "Complete BUSCOs", "Fragmented BUSCOs", "Completeness (%) (out of 255)", colnames(tiara)[2:ncol(tiara)])

base2[is.na(base2)] <- 0



write.table(base2, file = sprintf("%sQBT_david_summary_52.tsv", DATA_DIR), sep = "\t", row.names = FALSE)


# Ensure the columns are numeric
base2$eukarya <- as.numeric(base2$eukarya)
base2$unknown <- as.numeric(base2$unknown)
base2$organelle <- as.numeric(base2$organelle)

# Create a new column with the sum of "eukarya", "unknown", and "organelle"
rowSums(base2[, c("eukarya", "unknown", "organelle")], na.rm = TRUE)

base2$all_tiara

# Print the first few rows to verify
print(head(base2))


```



# BRAKER (unificartlo todo en uno, estandarizarlo)

## braker_general.sh

```
#!/bin/bash

#SBATCH --time=1-12:00:00
#SBATCH --job-name=braker
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10GB
#SBATCH --output=data/logs/braker_%A_%a.out
#SBATCH --error=data/logs/braker_%A_%a.err
#SBATCH --array=1-x%x

# DOWNLOAD DATABASE !!!!! IT HAS SPACES IN HEADERS, DONT REMOEVE THEM
# wget  https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Eukaryota.fa.gz

# REMEMBER REMOVE /home/csic/eyg/gmf/store/config/species/orthodb_P*

module load cesga/2020 gcc/system braker/2.1.6

SAMPLE=$(cat <samples file> | awk "NR == ${SLURM_ARRAY_TASK_ID}")

AA_DIR=~/lustre/braker/aa/
COD_DIR=~/lustre/braker/codingseq/
GTF_DIR=~/lustre/braker/gtf/
LOG_DIR=~/lustre/braker/logs

mkdir -p ${AA_DIR}
mkdir -p ${COD_DIR}
mkdir -p ${GTF_DIR}
mkdir -p ${LOG_DIR}

SPECIES=${SAMPLE}

GENOME=~/store/spades_essentials/scaffolds/${SAMPLE}_K127_scaffolds.fasta

DB=${STORE}/Eukaryota.fa

#########
######### CHECK $LUSTRE_SCRATCH ls /mnt/lustre/scratch/nvme/SLURM/
#########

cd $LUSTRE_SCRATCH
mkdir -p ${SPECIES}
cd ${SPECIES}

# GeneMark's default contig length is >50kb
# Practically no SAG has contigs this long
# I change it here with flag `--min_contig`

module load seqkit

CONTIGS_10K=$(seqkit seq -m 10000 ${GENOME} | grep -c '^>')
CONTIGS_5K=$(seqkit seq -m 5000 ${GENOME} | grep -c '^>')
CONTIGS_2K=$(seqkit seq -m 2000 ${GENOME} | grep -c '^>')

if (( ${CONTIGS_10K} > 100 ))
then 
    MIN_CONTIG=10000
elif (( ${CONTIGS_5K} > 100 ))
then
    MIN_CONTIG=5000
elif (( ${CONTIGS_2K} > 100 ))
then
    MIN_CONTIG=2000
else
    MIN_CONTIG=1000
fi

braker.pl \
  --min_contig=${MIN_CONTIG} \
  --species=orthodb_${SPECIES} \
  --genome=${GENOME} \
  --AUGUSTUS_CONFIG_PATH=/home/csic/eyg/gmf/store/config/ \
  --AUGUSTUS_BIN_PATH=/opt/cesga/2020/software/Compiler/gcc/system/augustus/3.4.0/bin/ \
  --prot_seq=${DB}

cp ${LUSTRE_SCRATCH}/${SPECIES}/braker/augustus.hints.aa ${AA_DIR}/${SPECIES}_augustus.hints.aa
cp ${LUSTRE_SCRATCH}/${SPECIES}/braker/augustus.hints.codingseq ${COD_DIR}/${SPECIES}_augustus.hints.codingseq
cp ${LUSTRE_SCRATCH}/${SPECIES}/braker/augustus.hints.gtf ${GTF_DIR}/${SPECIES}_augustus.hints.gtf
cp ${LUSTRE_SCRATCH}/${SPECIES}/braker/braker.log ${LOG_DIR}/${SPECIES}_braker.log
```

## braker_redo.sh

```
#!/bin/bash

#SBATCH --time=01-12:00:00
#SBATCH --job-name=braker_v10
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10GB
#SBATCH --output=data/logs/braker_redo_v10_%A_%a.out
#SBATCH --error=data/logs/braker_redo_v10_%A_%a.err
#SBATCH --array=1%1

N=10

# DOWNLOAD DATABASE !!!!! IT HAS SPACES IN HEADERS, DONT REMOEVE THEM !!!!!
# wget  https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Eukaryota.fa.gz

# REMEMBER REMOVE /home/csic/eyg/gmf/store/config/species/orthodb_P*

module load cesga/2020 gcc/system braker/2.1.6

SAMPLE=$(cat data/clean/braker_last_2_remaining.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

rm -r ~/store/config/species/orthodb_${SAMPLE}


#AA_DIR=~/lustre/braker_redo/aa/
#COD_DIR=~/lustre/braker_redo/codingseq/
#GTF_DIR=~/lustre/braker_redo/gtf/
#LOG_DIR=~/lustre/braker_redo/logs

OUT=~/lustre/braker_redo_v${N}

mkdir -p ${OUT}

#mkdir -p ${AA_DIR}
#mkdir -p ${COD_DIR}
#mkdir -p ${GTF_DIR}
#mkdir -p ${LOG_DIR}

SPECIES=${SAMPLE}

GENOME=~/store/spades_essentials_252/scaffolds/${SAMPLE}_K127_scaffolds.fasta

DB=${STORE}/Eukaryota_v${N}.fa

#########
######### CHECK $LUSTRE_SCRATCH ls /mnt/lustre/scratch/nvme/SLURM/
#########

#cd $LUSTRE_SCRATCH
#mkdir -p ${SPECIES}
#cd ${SPECIES}

cd ${OUT}
mkdir -p ${SPECIES}
cd ${SPECIES}

# GeneMark's default contig length is >50kb
# Practically no SAG has contigs this long
# I change it here with flag `--min_contig`

module load seqkit

CONTIGS_10K=$(seqkit seq -m 10000 ${GENOME} | grep -c '^>')
CONTIGS_5K=$(seqkit seq -m 5000 ${GENOME} | grep -c '^>')
CONTIGS_2K=$(seqkit seq -m 2000 ${GENOME} | grep -c '^>')

if (( ${CONTIGS_10K} > 100 ))
then
    MIN_CONTIG=10000
elif (( ${CONTIGS_5K} > 100 ))
then
    MIN_CONTIG=5000
elif (( ${CONTIGS_2K} > 100 ))
then
    MIN_CONTIG=2000
else
    MIN_CONTIG=1000
fi

braker.pl \
  --min_contig=${MIN_CONTIG} \
  --species=orthodb_${SPECIES} \
  --genome=${GENOME} \
  --AUGUSTUS_CONFIG_PATH=/home/csic/eyg/gmf/store/config/ \
  --AUGUSTUS_BIN_PATH=/opt/cesga/2020/software/Compiler/gcc/system/augustus/3.4.0/bin/ \
  --prot_seq=${DB}

#cp ${LUSTRE_SCRATCH}/${SPECIES}/braker/augustus.hints.aa ${AA_DIR}/${SPECIES}_augustus.hints.aa
#cp ${LUSTRE_SCRATCH}/${SPECIES}/braker/augustus.hints.codingseq ${COD_DIR}/${SPECIES}_augustus.hints.codingseq
#cp ${LUSTRE_SCRATCH}/${SPECIES}/braker/augustus.hints.gtf ${GTF_DIR}/${SPECIES}_augustus.hints.gtf
#cp ${LUSTRE_SCRATCH}/${SPECIES}/braker/braker.log ${LOG_DIR}/${SPECIES}_braker.log
```



## ALEIX_BRAKER_Spaln_solution_seqkit_grep_remove.sh

```
module load seqkit

for FAILED in $(ls lustre/braker_redo_v9/*/braker/Spaln/nuc*prot*);
do
  	PROT=$(echo ${FAILED} | perl -pe 's/nuc_\d+_//');
        grep '^>' ${PROT} | tr -d '>';

done > data/clean/remove_prots.txt

seqkit grep -v -f data/clean/remove_prots.txt store/Eukaryota_v9.fa > store/Eukaryota_v10.fa
```

# POST-BRAKER

## 0-tiara.sh

```
#!/bin/bash

#SBATCH --time=0:10:00
#SBATCH --job-name=tiara
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=5GB
#SBATCH --output=data/logs/tiara_leuven_%A_%a.out
#SBATCH --error=data/logs/tiara_leuven_%A_%a.err
#SBATCH --array=51-74%10

SAMPLE=$(cat data/clean/Leuven_SAGs_sel_74.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}") # 74

#####################################

module load cesga/2020

mkdir -p ~/store/tiara_leuven_74/

~/.local/bin/tiara \
 -i ~/store/Leuven_spades_103/scaffolds/${SAMPLE}_scaffolds.fasta \
 -o ~/store/tiara_leuven_74/${SAMPLE}
```

## 1-eggnog_mapper.sh

```
#!/bin/bash

#SBATCH --time=05:00:00
#SBATCH --job-name=eggnog
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=10GB
#SBATCH --output=data/logs/eggnog_leuven_%A_%a.out
#SBATCH --error=data/logs/eggnog_leuven_%A_%a.err
#SBATCH --array=101-150%2

module load cesga/2020  gcccore/system eggnog-mapper/2.1.10


AA=~/lustre/braker_LEUVEN/aa

SAMPLE=$(ls lustre/braker_LEUVEN/aa/ | awk -F "_" '{print $1"_"$2}' | awk "NR == ${SLURM_ARRAY_TASK_ID}") # 61

DATA_OUT=~/lustre/eggnog_LEUVEN/${SAMPLE}

mkdir -p ${DATA_OUT}

cd ${DATA_OUT}

#module load eggnog-mapper
#source activate eggnog-mapper

emapper.py -i ${AA}/${SAMPLE}_augustus.hints.aa -o ${SAMPLE}_eggnog --cpu 8
```

## 2-clean_eggnog_annotation.sh

```
#!/bin/bash

OUT=~/lustre/eggnog_LEUVEN_clean_skip4

mkdir -p ${OUT}

for SAMPLE in $(ls ~/lustre/eggnog_LEUVEN/ | awk -F "_" '{print $1"_"$2}')
do

 tail -n +5 ~/lustre/eggnog_LEUVEN/${SAMPLE}/${SAMPLE}_eggnog.emapper.annotations | sed 's/#//g' > ${OUT}/${SAMPLE}_eggnog.emapper.annotations_clean

done
```

## 3-use_ALEIX_get_prediction_stats.sh

```
#!/bin/bash

#SBATCH --time=00:02:00
#SBATCH --job-name=gtf_leuven_process
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1GB
#SBATCH --output=data/logs/aleix_gtf_LEUVEN_%A_%a.out
#SBATCH --error=data/logs/aleix_gtf_LEUVEN_%A_%a.err
#SBATCH --array=51-61%3


SAMPLE=$(ls lustre/braker_LEUVEN/gtf/ | awk -F "_" '{print $1"_"$2}' | awk "NR == ${SLURM_ARRAY_TASK_ID}") #61

GTF=~/lustre/braker_LEUVEN/gtf
EMAPP=~/lustre/eggnog_LEUVEN_clean_skip4
TIARA=~/store/tiara_61
OUT=~/lustre/aleix_gtf_Leuven_process_out

mkdir -p ${OUT}


GTF_FILE=${GTF}/${SAMPLE}_augustus.hints.gtf

EMAPPER_FILE=${EMAPP}/${SAMPLE}_eggnog.emapper.annotations_clean

TIARA_FILE=${TIARA}/${SAMPLE}

OUT_FILE=${OUT}/${SAMPLE}_gtf_processed.txt


Rscript ~/scripts/leuven/Rscripts/ALEIX_get_prediction_stats.R ${GTF_FILE} ${EMAPPER_FILE} ${TIARA_FILE} ${OUT_FILE}
```

## ALEIX_get_prediction_stats.R

```

#require(tidyverse)
require(readr)
require(tidyr)
require(dplyr)
require(stringr)
require(gtools)

read_gtf <- function(gtf_file){

  gtf_colnames <-
    c('seqname','source','feature','start','end','score','strand','frame','attribute')

  gtf <-
    read_tsv(gtf_file, col_names = gtf_colnames)

  return(gtf)
}

gtf_summarizer <- function(gtf){

  gtf_processed <-
    gtf %>%
    mutate(len = end-start+1,
           seqname = factor(seqname, levels = unique(seqname)),
           gene = if_else(feature == 'gene',attribute, NA_character_),
           gene = factor(gene, levels = unique(gene)),
           transcript = if_else(feature == 'transcript', attribute, NA_character_),
           feature = factor(feature, levels = unique(feature))) %>%
    fill(gene, transcript)

  gene_lengths <-
    gtf_processed %>%
    filter(feature == 'gene') %>%
    select(gene, gene_length = len)

  # NEW
  gene_score <-
      gtf_processed %>%
      filter(feature == 'transcript') %>%
      select(transcript, score)

  gtf_summary <-
    gtf_processed %>%
    filter(feature != 'gene') %>%
    group_by(seqname, gene, transcript, feature) %>%
    summarise(n = n(),
              len = sum(len)) %>%
    pivot_wider(names_from = 'feature',values_from = c('n','len'), values_fill = 0) %>%
    select(-matches('length.*codon')) %>%
    mutate(across(contains('codon'), ~ ifelse(.x == 1, 'yes','no'))) %>%
    left_join(gene_lengths) %>%
    left_join(gene_score) %>% # NEW + ADD SCORE ABAJO EN EL SELECT
    select(contig = seqname, gene, gene_length, transcript, score, len_transcript,
           start_codon = n_start_codon, stop_codon = n_stop_codon,contains('CDS'), contains('exon'), contains('intron')) %>%
    rename_with(~ paste0(str_remove(.x, 'len_'),'_length'), contains('len_')) %>%
    rename_with(~ str_remove(.x, 'n_'), matches('^n_'))


  return(gtf_summary)
}

add_data_to_gtf_summary <- function(gtf_summary, tiara_file, emapper_file){

  emapper_kingdoms <-
      read_tsv(emapper_file) %>%
      select(transcript = 1, annot = 5) %>%
      mutate(emapper_kingdom = case_when(str_detect(annot, 'Bacteria') ~ 'Bacteria',
                                         str_detect(annot, 'Archaea') ~ 'Archaea',
                                         str_detect(annot, 'Viruses|viridae|virales') ~ 'Viruses',
                                         str_detect(annot, 'Eukaryota') ~ 'Eukaryota',
                                         TRUE ~ 'Unknown'))

  tiara_df <-
    read_tsv(tiara_file) %>%
    select(contig = 1, tiara_1 = 2, tiara_3 = 3)

  prediction_stats <-
    gtf_summary %>%
    left_join(emapper_kingdoms) %>%
    left_join(tiara_df) %>% # NEW lo de abajo
      group_by(gene) %>%
      arrange(desc(score), desc(transcript_length)) %>%
      slice(1) %>%
      ungroup()

  return(prediction_stats)

}

get_prediction_stats <- function(gtf_file, emapper_file, tiara_file){

  gtf <-
    read_gtf(gtf_file)

  gtf_summary <-
    gtf_summarizer(gtf)

  add_data_to_gtf_summary(gtf_summary, tiara_file, emapper_file)

}

args <- commandArgs(trailingOnly = T)

gtf_file <- args[1]
emapper_file <- args[2]
tiara_file <- args[3]
out_file <- args[4]

prediction_stats <- get_prediction_stats(gtf_file, emapper_file, tiara_file)

write_tsv(prediction_stats, out_file)

```

## 4-kaiju_faa.sh

```
#!/bin/bash

#SBATCH --time=01:00:00
#SBATCH --job-name=kaiju_faa
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=200G
#SBATCH --output=data/logs/kaiju_faa_61_%A_%a.out
#SBATCH --error=data/logs/kaiju_faa_61_%A_%a.err
#SBATCH --array=1-61%8

SAMPLE=$(ls store/braker_LEUVEN/aa/ | awk -F "_" '{print $1"_"$2}' | awk "NR == ${SLURM_ARRAY_TASK_ID}") #61

# Fasta file

FAA=store/braker_LEUVEN/aa/${SAMPLE}_augustus.hints.aa

# Out dir and filenames

OUT_DIR=lustre/kaiju_leuven_61/${SAMPLE}

mkdir -p ${OUT_DIR}

THREADS=24

# Load modules

module load kaiju

# Run Kaiju

kaiju \
 -t /mnt/netapp2/bio_databases/kaiju_db_nr_euk/nodes.dmp \
 -f /mnt/netapp2/bio_databases/kaiju_db_nr_euk/kaiju_db_nr_euk.fmi \
 -i ${FAA} \
 -p \
 -o ${OUT_DIR}/${SAMPLE}_kaiju_faa.out \
 -z ${THREADS}

kaiju-addTaxonNames \
 -t /mnt/netapp2/bio_databases/kaiju_db_nr_euk/nodes.dmp \
 -n /mnt/netapp2/bio_databases/kaiju_db_nr_euk/names.dmp \
 -p \
 -i ${OUT_DIR}/${SAMPLE}_kaiju_faa.out \
 -o ${OUT_DIR}/${SAMPLE}_kaiju_faa_names.out

kaiju2table \
 -t /mnt/netapp2/bio_databases/kaiju_db_nr_euk/nodes.dmp \
 -n /mnt/netapp2/bio_databases/kaiju_db_nr_euk/names.dmp \
 -r genus \
 -o ${OUT_DIR}/${SAMPLE}_kaiju_faa_summary.tsv ${OUT_DIR}/${SAMPLE}_kaiju_faa.out
```

## 5-grep_C_kaiju.sh

```
OUT=~/store/kaiju_Leuven_grep_C

mkdir -p ${OUT}

for SAMPLE in $(ls store/kaiju_Leuven)
do

        grep -w "C" store/kaiju_Leuven/${SAMPLE}/${SAMPLE}_kaiju_faa_names.out > ${OUT}/${SAMPLE}_kaiju_faa_names_grep_C.out

done
```

## 6-use_kaiju_process_TABLE1_FUNCTIONS_ARG.sh

```
#!/bin/bash

#SBATCH --time=00:10:00
#SBATCH --job-name=kaiju_leuven_table1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=5GB
#SBATCH --output=data/logs/kaiju_leuven_t1_%A_%a.out
#SBATCH --error=data/logs/kaiju_leuven_t1_%A_%a.err
#SBATCH --array=51-74%10


SAMPLE=$(cat data/clean/Leuven_SAGs_sel_74.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}") # 74

OUT=~/lustre/tables1_leuven

mkdir -p ${OUT}

KAIJU_FILE=~/store/kaiju_Leuven_grep_C/${SAMPLE}_kaiju_faa_names_grep_C.out

PROC_GTF_FILE=~/lustre/aleix_gtf_Leuven_process_out/${SAMPLE}_gtf_processed.txt

OUT_FILE=${OUT}/${SAMPLE}_table1.tsv


Rscript ~/scripts/leuven/Rscripts/kaiju_process_TABLE1_FUNCTIONS_ARG.R ${KAIJU_FILE} ${PROC_GTF_FILE} ${OUT_FILE}
```

## kaiju_process_TABLE1_FUNCTIONS_ARG.R

```
require(readr)
require(tidyr)
require(dplyr)
require(stringr)
require(gtools)


read_kaiju <- function(kaiju_file){

    k <- read.table(kaiju_file, fill = TRUE, sep = "\t", header = FALSE) %>%
        separate(V4, c("x1", "x2", "x3")) %>%
        select("transcript" = V2, "Kaiju" = x3) %>%
        mutate(Kaiju = ifelse(grepl("vir", Kaiju), "Viruses", Kaiju)) %>%
        mutate(Kaiju = ifelse(grepl("bact", Kaiju), "Bacteria", Kaiju))

    return(k)
}

read_gtf <- function(processed_gtf_file){

    proc_gtf <- read_tsv(processed_gtf_file) %>%
        select(contig, transcript,
               transcript_length, CDS_length, exon,
               start_codon, stop_codon,
               "eggNOG" = emapper_kingdom, tiara_1, tiara_3)

    return(proc_gtf)
}

create_table1 <- function(kaiju_file, processed_gtf_file){

    proc_gtf <- read_gtf(processed_gtf_file)

    k <- read_kaiju(kaiju_file)

    table1 <- left_join(proc_gtf, k, by = "transcript") %>%
        rename(scaffold = contig)

    return(table1)
}

args <- commandArgs(trailingOnly = T)

kaiju_file <- args[1]
processed_gtf_file <- args[2]
out_file <- args[3]

table1 <- create_table1(kaiju_file, processed_gtf_file)
write_tsv(table1, out_file)
```

# FILTERS

## 7-process_leftovers_new_tiara_leuven.sh

```
FLON=lustre/flon_leuven

TIARA=store/tiara_leuven_74

NEW_TIARA=lustre/new_tiara_leuven


mkdir -p ${FLON}

mkdir -p ${NEW_TIARA}


for SAMPLE in $(cat data/clean/Leuven_SAGs_sel_74.txt)
do

        awk '{print $1}' lustre/aleix_gtf_Leuven_process_out/${SAMPLE}_gtf_processed.txt | tail -n +2 | uniq > ${FLON}/${SAMPLE}_uniq

        grep ">" store/Leuven_spades_103/scaffolds/${SAMPLE}_scaffolds.fasta > ${FLON}/${SAMPLE}_all

        grep -vf ${FLON}/${SAMPLE}_uniq ${FLON}/${SAMPLE}_all | sed 's/>//g' | awk -F '_' '$4 >= 1000 {print $1"_"$2"_"$3"_"$4"_"$5"_"$6}' > ${FLON}/${SAMPLE}_filter_lo_names.txt


        grep -f ${FLON}/${SAMPLE}_filter_lo_names.txt ${TIARA}/${SAMPLE}* > ${NEW_TIARA}/${SAMPLE}_new_tiara.txt


        rm ${FLON}/${SAMPLE}_uniq
        rm ${FLON}/${SAMPLE}_all

done
```

## 8-use_kaiju_process_FUNCTIONS_ARG.sh

```
#!/bin/bash

#SBATCH --time=00:01:00
#SBATCH --job-name=kaiju_process_filters
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1GB
#SBATCH --output=data/logs/kaiju_process_filters_leuven_%A_%a.out
#SBATCH --error=data/logs/kaiju_process_filters_leuven_%A_%a.err
#SBATCH --array=51-74%10

module load cesga/system R/4.2.2


SAMPLE=$(cat data/clean/Leuven_SAGs_sel_74.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}") #74


KAIJU_FILE=~/store/kaiju_Leuven_grep_C/${SAMPLE}_kaiju_faa_names_grep_C.out

PROC_GTF_FILE=~/lustre/aleix_gtf_Leuven_process_out/${SAMPLE}_gtf_processed.txt

NEW_TIARA_FILE=~/lustre/new_tiara_leuven/${SAMPLE}_new_tiara.txt

FLON_FILE=~/lustre/flon_leuven/${SAMPLE}_filter_lo_names.txt


mkdir -p ~/lustre/tables_filter_leuven

OUT_FILE=~/lustre/tables_filter_leuven/${SAMPLE}



Rscript ~/scripts/leuven/Rscripts/kaiju_process_FUNCTIONS_ARG_old_pipe.R ${KAIJU_FILE} ${PROC_GTF_FILE} ${NEW_TIARA_FILE} ${FLON_FILE} ${OUT_FILE}
```

## kaiju_process_FUNCTIONS_ARG_old_pipe.R

```
require(readr)
require(tidyr)
require(dplyr)
require(stringr)
require(gtools)


read_kaiju <- function(kaiju_file){
    
    col_names <- c("V1", "V2", "V3", "V4")
    
    k <- read.table(kaiju_file, fill = TRUE, sep = "\t", header = FALSE, col.names = col_names) %>%
        separate(V4, c("x1", "x2", "x3")) %>%
        select("transcript" = V2, "Kaiju" = x3) %>%
        mutate(Kaiju = ifelse(grepl("vir", Kaiju), "Viruses", Kaiju)) %>%
        mutate(Kaiju = ifelse(grepl("bact", Kaiju), "Bacteria", Kaiju))
    
    return(k)
}

read_gtf <- function(processed_gtf_file){
    
    proc_gtf <- read_tsv(processed_gtf_file) %>% 
        select(contig, transcript, 
               transcript_length, CDS_length, exon, 
               start_codon, stop_codon, 
               "eggNOG" = emapper_kingdom, tiara_1, tiara_3)
    
    return(proc_gtf)
}

read_new_tiara <- function(new_tiara_file){
    
    new_tiara <- read_tsv(new_tiara_file, col_names = c("scaffold", "tiara")) %>% 
        select(scaffold, tiara)
    
    return(new_tiara)
}


read_flon_file <- function(flon_file){
    
    flon <- read_tsv(flon_file, col_names = "scaffold")
    
    return(flon)
}




create_table5 <- function(kaiju_file, processed_gtf_file, new_tiara_file, flon_file){
    
    proc_gtf <- read_gtf(processed_gtf_file)
        
    k <- read_kaiju(kaiju_file)
    
    table1 <- left_join(proc_gtf, k, by = "transcript") %>% 
        rename(scaffold = contig)
    
    table2_Kaiju <- 
        table1 %>% 
        select(scaffold, Kaiju) %>%
        mutate(across(everything(), ~na_if(., ""))) %>%
        replace_na(list(Kaiju = "NA")) %>% 
        group_by(scaffold, Kaiju) %>%
        summarise(count = n()) %>%
        spread(Kaiju, count, fill = 0) %>% 
        mutate(numeric_part = as.numeric(sub("^NODE_(\\d+).*", "\\1", scaffold))) %>%
        arrange(numeric_part) %>%
        select(-numeric_part) %>% 
        rename_with(~if_else(. == "scaffold", ., paste0("K_", .)), -scaffold)
    
    table2_eggNOG <- 
        table1 %>% 
        select(scaffold, eggNOG) %>%
        mutate(across(everything(), ~na_if(., ""))) %>%
        replace_na(list(eggNOG = "NA")) %>% 
        group_by(scaffold, eggNOG) %>%
        summarise(count = n()) %>%
        spread(eggNOG, count, fill = 0) %>% 
        mutate(numeric_part = as.numeric(sub("^NODE_(\\d+).*", "\\1", scaffold))) %>%
        arrange(numeric_part) %>%
        select(-numeric_part) %>% 
        rename_with(~if_else(. == "scaffold", ., paste0("E_", .)), -scaffold)
    
    split_df <- as.data.frame(do.call(rbind, str_split(table2_eggNOG$scaffold, "_")))
    
    # Check if columns are present, add missing columns filled with zeros

    # this how i want my columns
    k_cols <- c("scaffold", "K_Archaea", "K_Bacteria", "K_Eukaryota", "K_NA", "K_Viruses")
    e_cols <- c("scaffold", "E_Archaea", "E_Bacteria", "E_Eukaryota", "E_NA", "E_Viruses")

    if (!all(k_cols %in% colnames(table2_Kaiju))) {
      missing_cols <- setdiff(k_cols, colnames(table2_Kaiju))
      for (col in missing_cols) {
        table2_Kaiju[[col]] <- 0
      }
    }

    if (!all(e_cols %in% colnames(table2_eggNOG))) {
      missing_cols <- setdiff(e_cols, colnames(table2_eggNOG))
      for (col in missing_cols) {
        table2_eggNOG[[col]] <- 0
      }
    }


    
    table3 <- left_join(table2_Kaiju, table2_eggNOG) %>% 
        ungroup() %>% 
        select(-contains("NA"), -scaffold)
    
    ct <- 
        table1 %>% 
        select(scaffold, start_codon, stop_codon) %>% 
        group_by(scaffold) %>%
        summarize(
            count = n(),
            yes_yes_count = sum(start_codon == "yes" & stop_codon == "yes"),
            completeness = round((yes_yes_count / count) * 100)) %>% 
        mutate(numeric_part = as.numeric(sub("^NODE_(\\d+).*", "\\1", scaffold))) %>%
        arrange(numeric_part) %>%
        select(-numeric_part) %>% 
        select(scaffold, completeness)
    
    table4 <- 
        table3 %>% 
        mutate(
            completeness = ct$completeness,
            total_NA = table2_eggNOG$E_NA + table2_Kaiju$K_NA,
            total_nonNA = rowSums(table3),
            sum_Euk = K_Eukaryota + E_Eukaryota, 
            sum_Prok = K_Bacteria + E_Bacteria + K_Archaea + E_Archaea,
            perc_Euk = round(100*sum_Euk/total_nonNA, 0),
            perc_Prok = round(100*sum_Prok/total_nonNA, 0),
            scaffold = table2_eggNOG$scaffold,
            length = as.numeric(split_df$V4)
        ) %>% 
        select(scaffold, length, completeness, total_nonNA, total_NA, sum_Euk, sum_Prok, perc_Euk, perc_Prok) 
    
    tiara <- 
        proc_gtf %>%
        group_by(contig, tiara_1) %>% 
        summarise() %>% 
        mutate(numeric_part = as.numeric(sub("^NODE_(\\d+).*", "\\1", contig))) %>%
        arrange(numeric_part) %>%
        select("scaffold" = contig, "tiara" = tiara_1)
    
    
    new_tiara <- read_new_tiara(new_tiara_file) 
    
    split_df_nt <- as.data.frame(do.call(rbind, str_split(new_tiara$scaffold, "_")))
    
    new_tiara_len <- new_tiara %>% 
        mutate(length = as.numeric(split_df_nt$V4))
    
    flon <- read_flon_file(flon_file)
    
    split_df_flon <- as.data.frame(do.call(rbind, str_split(flon$scaffold, "_")))
    
    flon_len <- flon %>% 
        mutate(length = as.numeric(split_df_flon$V4))
    
    if (nrow(new_tiara) > 0) {
        
        flon_len_tiara <- left_join(flon_len, new_tiara_len)
        
        table5 <- left_join(table4, tiara) %>% 
            mutate(across(where(is.numeric), ~ ifelse(is.nan(.), 0, .))) %>% 
            bind_rows(flon_len_tiara)
        
    } else {
        
        table5 <- left_join(table4, tiara) %>% 
            mutate(across(where(is.numeric), ~ ifelse(is.nan(.), 0, .))) %>% 
            bind_rows(flon_len)
    }
    
    return(table5)
    
}

create_table6_filter1 <- function(table5){
    
    table6_filter1 <- table5 %>%
        filter(!(length < 1000))
    
    return(table6_filter1)
}

create_table6_filter2 <- function(table6_filter1){
    
    table6_filter2 <- 
        table6_filter1 %>%
        filter(!(length >= 3000 & (tiara == "bacteria" | tiara == "archaea" | tiara == "prokarya")))  
    
    return(table6_filter2)
}

create_table6_filter3 <- function(table6_filter2){
    
    table6_filter3 <-
        table6_filter2 %>%
        filter(!(length < 3000 & (perc_Euk == 0 & perc_Prok > 0)) | is.na(perc_Euk) | is.na(perc_Prok))
    
    return(table6_filter3)
}



args <- commandArgs(trailingOnly = T)

kaiju_file <- args[1]
processed_gtf_file <- args[2]
new_tiara_file <- args[3]
flon_file <- args[4]
out_file <- args[5]

table5 <- create_table5(kaiju_file, processed_gtf_file, new_tiara_file, flon_file)

table6_filter1 <- create_table6_filter1(table5)
table6_filter2 <- create_table6_filter2(table6_filter1)
table6_filter3 <- create_table6_filter3(table6_filter2)


write_tsv(table6_filter1, sprintf("%s_table6_filter1.tsv", out_file))
write_tsv(table6_filter2, sprintf("%s_table6_filter2.tsv", out_file))
write_tsv(table6_filter3, sprintf("%s_table6_filter3.tsv", out_file))

```

## 9-seqkit_greps_leuven.sh

```
module load seqkit

TK=lustre/tokeep_leuven

FC=lustre/filters_clean_leuven


mkdir -p ${TK}

mkdir -p ${FC}/filter1
mkdir -p ${FC}/filter2
mkdir -p ${FC}/filter3

for SAMPLE in $(cat data/clean/Leuven_SAGs_sel_74.txt)
do

        awk '{print $1}' lustre/tables_filter_leuven/${SAMPLE}_table6_filter1.tsv | tail -n +2 > ${TK}/${SAMPLE}_filter1_tokeep.txt
        awk '{print $1}' lustre/tables_filter_leuven/${SAMPLE}_table6_filter2.tsv | tail -n +2 > ${TK}/${SAMPLE}_filter2_tokeep.txt
        awk '{print $1}' lustre/tables_filter_leuven/${SAMPLE}_table6_filter3.tsv | tail -n +2 > ${TK}/${SAMPLE}_filter3_tokeep.txt


        seqkit grep -f ${TK}/${SAMPLE}_filter1_tokeep.txt store/Leuven_spades_103/scaffolds/${SAMPLE}_scaffolds.fasta > ${FC}/filter1/${SAMPLE}_filter1_clean.fasta
        seqkit grep -f ${TK}/${SAMPLE}_filter2_tokeep.txt store/Leuven_spades_103/scaffolds/${SAMPLE}_scaffolds.fasta > ${FC}/filter2/${SAMPLE}_filter2_clean.fasta
        seqkit grep -f ${TK}/${SAMPLE}_filter3_tokeep.txt store/Leuven_spades_103/scaffolds/${SAMPLE}_scaffolds.fasta > ${FC}/filter3/${SAMPLE}_filter3_clean.fasta

done

rm ${TK}/*
```

## 10-QBT_test_filterx.sh

```
#!/bin/bash

#SBATCH --time=00:12:00
#SBATCH --job-name=QBT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=10GB
#SBATCH --output=data/logs/QBT_filterx_%A_%a.out
#SBATCH --error=data/logs/QBT_filterx_%A_%a.err
#SBATCH --array=51-74%10

SAMPLE=$(cat data/clean/Leuven_SAGs_sel_74.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}") # 74

N=x

#####################################

mkdir -p ~/lustre/qbt_leuven_filter${N}/quast/

~/store/quast/metaquast.py \
 --contig-thresholds 0,1000,3000,5000 \
 -o ~/lustre/qbt_leuven_filter${N}/quast/${SAMPLE} \
 ~/lustre/filters_clean_leuven/filter${N}/${SAMPLE}_filter${N}_clean.fasta

#####################################

module load cesga/2020

mkdir -p ~/lustre/qbt_leuven_filter${N}/tiara/

~/.local/bin/tiara \
 -i ~/lustre/filters_clean_leuven/filter${N}/${SAMPLE}_filter${N}_clean.fasta \
 -o ~/lustre/qbt_leuven_filter${N}/tiara/${SAMPLE}

#####################################

module load gcc/system busco/5.3.2

mkdir -p ~/lustre/qbt_leuven_filter${N}/busco/

BUSCO_db=eukaryota_odb10

busco \
 --in ~/lustre/filters_clean_leuven/filter${N}/${SAMPLE}_filter${N}_clean.fasta \
 -o lustre/qbt_leuven_filter${N}/busco/${SAMPLE} \
 -l ${BUSCO_db} \
 -m genome \
 --cpu ${SLURM_CPUS_PER_TASK}
```

## 11-QB_cleanning.sh

```
mkdir -p lustre/qbt_leuven_filter1_ess/quast
mkdir -p lustre/qbt_leuven_filter2_ess/quast
mkdir -p lustre/qbt_leuven_filter3_ess/quast

mkdir -p lustre/qbt_leuven_filter1_ess/busco
mkdir -p lustre/qbt_leuven_filter2_ess/busco
mkdir -p lustre/qbt_leuven_filter3_ess/busco


cp -r lustre/qbt_leuven_filter1/tiara/ lustre/qbt_leuven_filter1_ess
cp -r lustre/qbt_leuven_filter2/tiara/ lustre/qbt_leuven_filter2_ess
cp -r lustre/qbt_leuven_filter3/tiara/ lustre/qbt_leuven_filter3_ess


for SAMPLE in $(cat data/clean/Leuven_SAGs_sel_74.txt)
do

        cp lustre/qbt_leuven_filter1/quast/${SAMPLE}/transposed_report.tsv lustre/qbt_leuven_filter1_ess/quast/${SAMPLE}_transposed_report.tsv
        cp lustre/qbt_leuven_filter1/busco/${SAMPLE}/short_summary.specific.eukaryota_odb10.${SAMPLE}.txt lustre/qbt_leuven_filter1_ess/busco/

        cp lustre/qbt_leuven_filter2/quast/${SAMPLE}/transposed_report.tsv lustre/qbt_leuven_filter2_ess/quast/${SAMPLE}_transposed_report.tsv
        cp lustre/qbt_leuven_filter2/busco/${SAMPLE}/short_summary.specific.eukaryota_odb10.${SAMPLE}.txt lustre/qbt_leuven_filter2_ess/busco/

        cp lustre/qbt_leuven_filter3/quast/${SAMPLE}/transposed_report.tsv lustre/qbt_leuven_filter3_ess/quast/${SAMPLE}_transposed_report.tsv
        cp lustre/qbt_leuven_filter3/busco/${SAMPLE}/short_summary.specific.eukaryota_odb10.${SAMPLE}.txt lustre/qbt_leuven_filter3_ess/busco/

done

rm -r lustre/qbt_leuven_filter1
rm -r lustre/qbt_leuven_filter2
rm -r lustre/qbt_leuven_filter3
```

## 12-QBT_report.sh

```
#!/bin/sh

N=x

OUT=~/lustre/qbt_leuven_filter${N}_ess/all_reports${N}

mkdir -p ${OUT}


DATA_DIR=~/lustre/qbt_leuven_filter${N}_ess/busco/
OUT_FILE=${OUT}/busco_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | grep 'G' | head -1 | awk -F "." '{print $4}')
HEADERS=$(cat ${DATA_DIR}/short_summary.specific.eukaryota_odb10.${HEADERS_SAMPLE}.txt | grep -v '^#' | sed '/^$/d' | grep -v '%' | perl -pe 's/.*\d+\s+//' | tr '\n' '\t')

echo -e "Sample\t${HEADERS}" > ${OUT_FILE}

for SAMPLE in $(ls ${DATA_DIR} | grep G | awk -F "." '{print $4}')
do
  REPORT=$(cat ${DATA_DIR}/short_summary.specific.eukaryota_odb10.${SAMPLE}.txt | \
  grep -v '^#' | perl -pe 's/^\n//' | awk '{print $1}' | tr '\n' '\t')
  echo -e "${SAMPLE}\t${REPORT}" >> ${OUT_FILE}
done


DATA_DIR=~/lustre/qbt_leuven_filter${N}_ess/tiara/
OUT_FILE=${OUT}/tiara_report.txt

for SAMPLE in $(ls ${DATA_DIR} | grep '^G')
do
  cat ${DATA_DIR}/log_${SAMPLE} | \
  grep -e 'archaea' -e 'bacteria' -e 'eukarya' -e 'organelle' -e 'unknown' -e 'prokarya' -e 'mitochondrion' -e 'plastid' | \
  awk -v var=${SAMPLE} '{print var$0}' OFS='\t' \
  >> ${OUT_FILE}
done


DATA_DIR=~/lustre/qbt_leuven_filter${N}_ess/quast/
OUT_FILE=${OUT}/quast_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | grep 'G' | head -1 | awk -F "_" '{print $1"_"$2}')
HEADERS=$(cat ${DATA_DIR}/${HEADERS_SAMPLE}_transposed_report.tsv | head -1)

echo -e "Sample\t${HEADERS}" > ${OUT_FILE}

for SAMPLE in $(ls ${DATA_DIR} | grep '^G' | awk -F "_" '{print $1"_"$2}')
do
  REPORT=$(cat ${DATA_DIR}/${SAMPLE}_transposed_report.tsv | tail -1)
  echo -e "${SAMPLE}\t${REPORT}" >> ${OUT_FILE}
```
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!MIRAR SI PONERLE NUMERO O NO, yo creo queue si, cmabiarlos en cesga tbn!!!!!!!!!!!!!!!!!!!!!!!!!

## QBT_LEUVEN_summary_final_filters.R

```
rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(readxl)

#DATA_DIR <- "lustre/qbt_test_filter/all_reports/"

getwd()

#setwd("Desktop/ICM-CSIC/KAIJU//")

rm(list = ls())

for (x in seq(1:3)) {
    
    
    DATA_DIR <- sprintf("all_reports%s/", x)
    
    quast <- read_tsv(sprintf("%squast_report.txt", DATA_DIR))
    busco <- read_tsv(sprintf("%sbusco_report.txt", DATA_DIR))
    tiara <- read_tsv(sprintf("%stiara_report.txt", DATA_DIR), col_names = c('Sample', 'tiara'))
    
    tiara <- 
        tiara %>% 
        separate(tiara, sep = ': ', into = c('tax','n')) %>% 
        mutate(n = as.numeric(n)) %>% 
        group_by(Sample, tax) %>% 
        summarise(n = sum(n)) %>% 
        mutate(perc = 100*n/sum(n),
               all_tiara = sum(n)) %>% 
        select(-n) %>% 
        pivot_wider(names_from = tax, values_from = perc)
    
    tiara2 <- tiara |> 
        mutate_at(vars(3:ncol(tiara)), ~round(., 1))
    
    # %>% 
    #    mutate_at(vars(eukarya, bacteria, archaea, organelle, prokarya, unknown, plastid, mitochondrion), ~round(., 1)) 
    
    
    
    base <- data.frame(matrix(NA, nrow = nrow(quast), ncol = 14))
    
    colnames(base) <- c("Sample", "Mb (>= 0 )", "Mb (> =1k)", "Mb (>= 3kb)", "Mb (>= 5Kb)", "contigs (>= 1Kb)", "contigs (>= 3Kb)", "contigs (>= 5Kb)", "Largest contig", "GC (%)", "N50", "Complete BUSCOs", "Fragmented BUSCOs", "Completeness (%) (out of 255)")
    
    
    ### QUAST 
    
    base$Sample <- quast$Sample
    
    base[2:5] <- round(quast[7:10] / 1000000, 2)
    
    base[6:8] <- quast[4:6]
    
    base$`Largest contig` <- quast$`Largest contig`
    
    base$`GC (%)` <- quast$`GC (%)`
    
    base$N50 <- quast$N50
    
    
    ### BUSCO
    
    colnames(busco) <- c("Sample", "X", "Results", "Complete", "Complete and Single", "Complete and Duplicated", "Fragmented", "Missing", "X2", "X3", "X4")
    
    base$`Complete BUSCOs` <-  busco$Complete
    
    base$`Fragmented BUSCOs` <- busco$Fragmented
    
    base$`Completeness (%) (out of 255)` <- round(100*(base$`Complete BUSCOs` + base$`Fragmented BUSCOs`)/255, 2)
    
    
    ### TIARA
    
    
    tiara <- select(tiara2, Sample, colnames(tiara2)[3:ncol(tiara2)], all_tiara)
    
    base2 <- left_join(base, tiara, by = "Sample")
    
    ### Write final summary table
    
    colnames(base2) <- c("Sample", "Mb (>= 0 )", "Mb (> =1k)", "Mb (>= 3kb)", "Mb (>= 5Kb)", "contigs (>= 1Kb)", "contigs (>= 3Kb)", "contigs (>= 5Kb)", "Largest contig", "GC (%)", "N50", "Complete BUSCOs", "Fragmented BUSCOs", "Completeness (%) (out of 255)", colnames(tiara2)[3:ncol(tiara2)], "all tiara")
    
    base2[is.na(base2)] <- 0
    
    write.table(base2, file = sprintf("QBT_LEUVEN_summary_test_filter%s.tsv", x), sep = "\t", row.names = FALSE)
    
}






```


# GENE LINK & FINAL-FOLDER

## 13-use_filter_scaffold_gene_FUNCTION_ARG.sh

```
#!/bin/bash

#SBATCH --time=00:01:00
#SBATCH --job-name=leuven_filter3_gene_link
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1GB
#SBATCH --output=data/logs/leuven_filter3_gene_link_%A_%a.out
#SBATCH --error=data/logs/leuven_filter3_gene_link_%A_%a.err
#SBATCH --array=51-74%10

module load cesga/system R/4.2.2


SAMPLE=$(cat data/clean/Leuven_SAGs_sel_74.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}") #74



PROC_GTF_FILE=~/lustre/aleix_gtf_Leuven_process_out/${SAMPLE}_gtf_processed.txt

FILTER3=~/lustre/tables_filter_leuven/${SAMPLE}_table6_filter3.tsv


OUT=lustre/filter3_scaffold_gene_link_leuven

mkdir -p ${OUT}


OUT_FILE=${OUT}/${SAMPLE}



Rscript scripts/leuven/Rscripts/filter_scaffold_gene_FUNCTION_ARG.R ${PROC_GTF_FILE} ${FILTER3} ${OUT_FILE}
```

## filter_scaffold_gene_FUNCTION_ARG.R

```
require(readr)
require(tidyr)
require(dplyr)
require(stringr)
require(gtools)

read_gtf <- function(processed_gtf_file){

    proc_gtf <- read_tsv(processed_gtf_file) %>%
        select("scaffold" = contig, transcript)

    return(proc_gtf)
}


read_filter3 <- function(filter3){

    f3 <- read_tsv(filter3) %>%
        select(scaffold)

    return(f3)
}

create_lj <- function(processed_gtf_file, filter3){

    gtf <- read_gtf(processed_gtf_file)

    f3 <- read_filter3(filter3)

    lj <-left_join(f3, gtf) %>%
        na.omit() # HAGO NA OMIT PORQUE ENTRARN SCAFFOLDS QUE NO TIENEN GENES, PORQUE ENTRAN DESDE NEW_TIRA O DE FLON, osea que con filter3 me los quedo porque son buenos, pero no me interesan a la hora de pillar genes porque no tiene gen predicted ascoiado.

    return(lj)
}

args <- commandArgs(trailingOnly = T)

processed_gtf_file <- args[1]
filter3 <- args[2]
out_file <- args[3]

final_lj <- create_lj(processed_gtf_file, filter3)

write_tsv(final_lj, sprintf("%s_filter3_scaffold_gene_link.tsv", out_file))
```

## 14-generate_aa+codingseq_hdr.sh

```
module load seqkit


OUT1=lustre/filter3_gene_lists_leuven

OUT2=lustre/filter3_genes_leuven
OUT3=lustre/filter3_genes_sample_hdr_leuven

mkdir -p ${OUT1}
mkdir -p ${OUT2}
mkdir -p ${OUT3}


OUT4=lustre/filter3_codingseq_leuven
OUT5=lustre/filter3_codingseq_sample_hdr_leuven

mkdir -p ${OUT4}
mkdir -p ${OUT5}


for SAMPLE in $(cat data/clean/Leuven_SAGs_sel_74.txt)
do

        awk '{print $2}' lustre/filter3_scaffold_gene_link_leuven/${SAMPLE}_filter3_scaffold_gene_link.tsv | tail -n +2 > ${OUT1}/${SAMPLE}_filter3_gene_list.txt


        seqkit grep -f ${OUT1}/${SAMPLE}_filter3_gene_list.txt store/braker_LEUVEN/aa/${SAMPLE}_augustus.hints.aa > ${OUT2}/${SAMPLE}_filter3_genes.aa

        sed "s/>\(.*\)/>${SAMPLE}_\1/g" ${OUT2}/${SAMPLE}_filter3_genes.aa > ${OUT3}/${SAMPLE}_filter3_genes_hdr.aa



        seqkit grep -f ${OUT1}/${SAMPLE}_filter3_gene_list.txt store/braker_LEUVEN/codingseq/${SAMPLE}_augustus.hints.codingseq > ${OUT4}/${SAMPLE}_filter3_genes.codingseq

        sed "s/>\(.*\)/>${SAMPLE}_\1/g" ${OUT4}/${SAMPLE}_filter3_genes.codingseq > ${OUT5}/${SAMPLE}_filter3_genes_hdr.codingseq


done

```

## 15-build_leuven_filter3_folders.sh

```
OUT=store/LEUVEN_74_filter3_final_folders


for SAMPLE in $(cat data/clean/Leuven_SAGs_sel_74.txt)
do

        mkdir -p ${OUT}/${SAMPLE}


        cp lustre/filter3_genes_sample_hdr_leuven/${SAMPLE}_filter3_genes_hdr.aa ${OUT}/${SAMPLE}/

        cp lustre/filter3_codingseq_sample_hdr_leuven/${SAMPLE}_filter3_genes_hdr.codingseq ${OUT}/${SAMPLE}/

        cp lustre/filters_clean_leuven/filter3/${SAMPLE}_filter3_clean.fasta ${OUT}/${SAMPLE}/${SAMPLE}_filter3_clean_scaffolds.fasta

        cp store/braker_LEUVEN/gtf/${SAMPLE}_augustus.hints.gtf ${OUT}/${SAMPLE}/

        cp store/SAGS_Leuven/scaffolds/${SAMPLE}_scaffolds.fasta ${OUT}/${SAMPLE}/


done
```
