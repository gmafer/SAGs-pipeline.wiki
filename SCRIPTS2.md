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

## qbt_summary.R

```
AQUI PONER EL MAS ACTUALIZADO QUE ARA MATEIX NO SE CUAL ES, PERO LO TENGO YO EN MI PC, mirar el de DAvid, creo queue habia que cambiar par de cosas.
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


## 1-eggnog_mapper.sh

```
```

## 2-clean_eggnog_annotation.sh

```
```

## 3-use_ALEIX_get_prediction_stats.sh

```
```

## ALEIX_get_prediction_stats.R

```
```

## 4-kaiju_faa.sh

```
```

## 5-grep_C_kaiju.sh

```
```

## 6-use_kaiju_process_TABLE1_FUNCTIONS_ARG.sh

```
```

## kaiju_process_TABLE1_FUNCTIONS_ARG.R

```
```

# FILTERS

## 7-process_leftovers_new_tiara_leuven.sh

```
```

## 8-use_kaiju_process_FUNCTIONS_ARG.sh

```
```

## kaiju_process_FUNCTIONS_ARG_old_pipe.R

```
```

## 9-seqkit_greps_leuven.sh

```
```

## 10-QBT_test_filter1.sh

```
```

## 11-QB_cleanning.sh

```
```

## 12-QBT_report.sh

```
```

# GENE LINK & FINAL-FOLDER

## 13-use_filter_scaffold_gene_FUNCTION_ARG.sh

```
```

## filter_scaffold_gene_FUNCTION_ARG.R

```
```

## 14-generate_aa+codingseq_hdr.sh

```
```

## 15-build_leuven_filter3_folders.sh

```
```
