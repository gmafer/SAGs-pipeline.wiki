# BRAKER

## set1-braker_120_0-10Mb.sh

```
#!/bin/bash

#SBATCH --time=1-12:00:00
#SBATCH --job-name=braker
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10GB
#SBATCH --output=data/logs/braker_0-10_%A_%a.out
#SBATCH --error=data/logs/braker_0-10_%A_%a.err
#SBATCH --array=101-120%10

# DOWNLOAD DATABASE !!!!! IT HAS SPACES IN HEADERS, DONT REMOEVE THEM
# wget  https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Eukaryota.fa.gz

# REMEMBER REMOVE /home/csic/eyg/gmf/store/config/species/orthodb_P*

module load cesga/2020 gcc/system braker/2.1.6

SAMPLE=$(cat data/clean/ramon_sel_120_0-10Mb_1k.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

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

## set2-braker_69_10-20Mb.sh

```
#!/bin/bash

#SBATCH --time=2-00:00:00
#SBATCH --job-name=braker
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10GB
#SBATCH --output=data/logs/braker2_10-20_%A_%a.out
#SBATCH --error=data/logs/braker2_10-20_%A_%a.err
#SBATCH --array=51-69%9

# DOWNLOAD DATABASE !!!!! IT HAS SPACES IN HEADERS, DONT REMOEVE THEM
# wget  https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Eukaryota.fa.gz

# REMEMBER REMOVE /home/csic/eyg/gmf/store/config/species/orthodb_P*

module load cesga/2020 gcc/system braker/2.1.6

SAMPLE=$(cat data/clean/ramon_sel_69_10-20Mb_1k.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

AA_DIR=~/lustre/braker2/aa/
COD_DIR=~/lustre/braker2/codingseq/
GTF_DIR=~/lustre/braker2/gtf/
LOG_DIR=~/lustre/braker2/logs

mkdir -p ${AA_DIR}
mkdir -p ${COD_DIR}
mkdir -p ${GTF_DIR}
mkdir -p ${LOG_DIR}

SPECIES=${SAMPLE}

GENOME=~/store/spades_essentials/scaffolds/${SAMPLE}_K127_scaffolds.fasta

DB=${STORE}/Eukaryota.fa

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

## set3-braker_47_20-40Mb.sh

```
#!/bin/bash

#SBATCH --time=3-00:00:00
#SBATCH --job-name=braker
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10GB
#SBATCH --output=data/logs/braker3_20-40_%A_%a.out
#SBATCH --error=data/logs/braker3_20-40_%A_%a.err
#SBATCH --array=1-47%9

# DOWNLOAD DATABASE !!!!! IT HAS SPACES IN HEADERS, DONT REMOEVE THEM
# wget  https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Eukaryota.fa.gz

# REMEMBER REMOVE /home/csic/eyg/gmf/store/config/species/orthodb_P*

module load cesga/2020 gcc/system braker/2.1.6

SAMPLE=$(cat data/clean/ramon_sel_47_20-40Mb_1k.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

AA_DIR=~/lustre/braker3/aa/
COD_DIR=~/lustre/braker3/codingseq/
GTF_DIR=~/lustre/braker3/gtf/
LOG_DIR=~/lustre/braker3/logs

mkdir -p ${AA_DIR}
mkdir -p ${COD_DIR}
mkdir -p ${GTF_DIR}
mkdir -p ${LOG_DIR}

SPECIES=${SAMPLE}

GENOME=~/store/spades_essentials/scaffolds/${SAMPLE}_K127_scaffolds.fasta

DB=${STORE}/Eukaryota.fa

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

## set4-braker_16_40Mb+.sh

```
#!/bin/bash

#SBATCH --time=3-00:00:00
#SBATCH --job-name=braker
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=15GB
#SBATCH --output=data/logs/braker4_40_%A_%a.out
#SBATCH --error=data/logs/braker4_40_%A_%a.err
#SBATCH --array=1-16%9

# DOWNLOAD DATABASE !!!!! IT HAS SPACES IN HEADERS, DONT REMOEVE THEM
# wget  https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Eukaryota.fa.gz

# REMEMBER REMOVE /home/csic/eyg/gmf/store/config/species/orthodb_P*

module load cesga/2020 gcc/system braker/2.1.6

SAMPLE=$(cat data/clean/ramon_sel_16_40Mb+_1k.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

AA_DIR=~/lustre/braker4/aa/
COD_DIR=~/lustre/braker4/codingseq/
GTF_DIR=~/lustre/braker4/gtf/
LOG_DIR=~/lustre/braker4/logs

mkdir -p ${AA_DIR}
mkdir -p ${COD_DIR}
mkdir -p ${GTF_DIR}
mkdir -p ${LOG_DIR}

SPECIES=${SAMPLE}

GENOME=~/store/spades_essentials_252/scaffolds/${SAMPLE}_K127_scaffolds.fasta

DB=${STORE}/Eukaryota.fa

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
#!/bin/bash

#SBATCH --time=5:00:00
#SBATCH --job-name=eggnog
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=10GB
#SBATCH --output=data/logs/eggnog_redo_%A_%a.out
#SBATCH --error=data/logs/eggnog_redo_%A_%a.err
#SBATCH --array=1-15%8

module load cesga/2020  gcccore/system eggnog-mapper/2.1.10

AA=~/lustre/braker_ALACANT/aa

SAMPLE=$(cat data/clean/eggnog_redo_15.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

DATA_OUT=~/lustre/eggnog_redo/${SAMPLE}

mkdir -p ${DATA_OUT}

cd ${DATA_OUT}

#module load eggnog-mapper
#source activate eggnog-mapper

emapper.py -i ${AA}/${SAMPLE}_augustus.hints.aa -o ${SAMPLE}_eggnog --cpu 8
```

## 2-clean_eggnog_annotation.sh

```
#!/bin/bash

OUT=~/lustre/eggnog_clean_skip4

mkdir -p ${OUT}

for SAMPLE in $(ls ~/lustre/eggnog/ | awk -F "_" '{print $1"_"$2}')
do

 tail -n +5 ~/lustre/eggnog/${SAMPLE}/${SAMPLE}_eggnog.emapper.annotations | sed 's/#//g' > ${OUT}/${SAMPLE}_eggnog.emapper.annotations_clean

done
```

## 3-use_ALEIX_get_prediction_stats.sh

```
#!/bin/bash

#SBATCH --time=00:02:00
#SBATCH --job-name=gtf_process
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1GB
#SBATCH --output=data/logs/aleix_gtf_%A_%a.out
#SBATCH --error=data/logs/aleix_gtf_%A_%a.err
#SBATCH --array=201-227%10


SAMPLE=$(ls ~/lustre/eggnog/ | awk -F "_" '{print $1"_"$2}' | awk "NR == ${SLURM_ARRAY_TASK_ID}") #227

GTF=~/lustre/braker_ALACANT/gtf
EMAPP=~/lustre/eggnog_clean_skip4
TIARA=~/store/tiara_252
OUT=~/lustre/aleix_gtf_process_out

mkdir -p ${OUT}


GTF_FILE=${GTF}/${SAMPLE}_augustus.hints.gtf

EMAPPER_FILE=${EMAPP}/${SAMPLE}_eggnog.emapper.annotations_clean

TIARA_FILE=${TIARA}/${SAMPLE}_*

OUT_FILE=${OUT}/${SAMPLE}_gtf_processed.txt


Rscript ~/scripts/ALEIX_get_prediction_stats.R ${GTF_FILE} ${EMAPPER_FILE} ${TIARA_FILE} ${OUT_FILE}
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

## 4-use_kaiju_process_TABLE1_FUNCTIONS_ARG.sh

```
#!/bin/bash

#SBATCH --time=00:02:00
#SBATCH --job-name=kaiju_table1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1GB
#SBATCH --output=data/logs/kaiju_t1_%A_%a.out
#SBATCH --error=data/logs/kaiju_t1_%A_%a.err
#SBATCH --array=1-50%7


SAMPLE=$(ls ~/lustre/aleix_gtf_process_out/ | awk -F "_" '{print $1"_"$2}' | awk "NR == ${SLURM_ARRAY_TASK_ID}") # 218

OUT=~/lustre/tables1

mkdir -p ${OUT}

KAIJU_FILE=~/lustre/kaiju/${SAMPLE}_kaiju_faa_names.out

PROC_GTF_FILE=~/lustre/aleix_gtf_process_out/${SAMPLE}_gtf_processed.txt

OUT_FILE=${OUT}/${SAMPLE}_table1.tsv


Rscript ~/scripts/kaiju_process_TABLE1_FUNCTIONS_ARG.R ${KAIJU_FILE} ${PROC_GTF_FILE} ${OUT_FILE}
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

# TEST-FILTER

## 1-process_leftovers_new_tiara.sh

```
FLON=lustre/flon

for SAMPLE in $(cat data/clean/Alacant_SAGs_sel_227.txt)
do

        awk '{print $1}' lustre/aleix_gtf_process_out/${SAMPLE}_gtf_processed.txt | tail -n +2 | uniq > ${FLON}/${SAMPLE}_uniq

        grep ">" store/spades_essentials_252/scaffolds/${SAMPLE}_K127_scaffolds.fasta > ${FLON}/${SAMPLE}_all

        grep -vf ${FLON}/${SAMPLE}_uniq ${FLON}/${SAMPLE}_all | sed 's/>//g' | awk -F '_' '$4 >= 1000 {print $1"_"$2"_"$3"_"$4"_"$5"_"$6}' > ${FLON}/${SAMPLE}_filter_lo_names.txt


        grep -f ${FLON}/${SAMPLE}_filter_lo_names.txt lustre/tiara_252/${SAMPLE}* > lustre/new_tiara/${SAMPLE}_new_tiara.txt


        rm ${FLON}/${SAMPLE}_uniq
        rm ${FLON}/${SAMPLE}_all

done
```

## 2-use_kaiju_process_FUNCTIONS_ARG.sh

```
#!/bin/bash

#SBATCH --time=00:01:00
#SBATCH --job-name=kaiju_process_filters
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1GB
#SBATCH --output=data/logs/kaiju_process_filters_%A_%a.out
#SBATCH --error=data/logs/kaiju_process_filters_%A_%a.err
#SBATCH --array=201-227%10

module load cesga/system R/4.2.2


SAMPLE=$(cat data/clean/Alacant_SAGs_sel_227.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}") #227


KAIJU_FILE=~/lustre/kaiju/${SAMPLE}_kaiju_faa_names.out

PROC_GTF_FILE=~/lustre/aleix_gtf_process_out/${SAMPLE}_gtf_processed.txt

NEW_TIARA_FILE=~/lustre/new_tiara/${SAMPLE}_new_tiara.txt

FLON_FILE=~/lustre/flon/${SAMPLE}_filter_lo_names.txt

OUT_FILE=~/lustre/tables_filter/${SAMPLE}



Rscript scripts/test_filter/kaiju_process_FUNCTIONS_ARG_old_pipe.R ${KAIJU_FILE} ${PROC_GTF_FILE} ${NEW_TIARA_FILE} ${FLON_FILE} ${OUT_FILE}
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

## 3-seqkit_greps.sh

```
module load seqkit

for SAMPLE in $(cat data/clean/Alacant_SAGs_sel_227.txt)
do

        awk '{print $1}' lustre/tables_filter/${SAMPLE}_table6_filter1.tsv | tail -n +2 > lustre/tokeep/${SAMPLE}_filter1_tokeep.txt
        awk '{print $1}' lustre/tables_filter/${SAMPLE}_table6_filter2.tsv | tail -n +2 > lustre/tokeep/${SAMPLE}_filter2_tokeep.txt
        awk '{print $1}' lustre/tables_filter/${SAMPLE}_table6_filter3.tsv | tail -n +2 > lustre/tokeep/${SAMPLE}_filter3_tokeep.txt


        seqkit grep -f lustre/tokeep/${SAMPLE}_filter1_tokeep.txt store/spades_essentials_252/scaffolds/${SAMPLE}_K127_scaffolds.fasta > lustre/filters_clean/filter1/${SAMPLE}_filter1_clean.fa>
        seqkit grep -f lustre/tokeep/${SAMPLE}_filter2_tokeep.txt store/spades_essentials_252/scaffolds/${SAMPLE}_K127_scaffolds.fasta > lustre/filters_clean/filter2/${SAMPLE}_filter2_clean.fa>
        seqkit grep -f lustre/tokeep/${SAMPLE}_filter3_tokeep.txt store/spades_essentials_252/scaffolds/${SAMPLE}_K127_scaffolds.fasta > lustre/filters_clean/filter3/${SAMPLE}_filter3_clean.fa>

done

rm lustre/tokeep/*
```

## 4.1_2_3-QBT_test_filter1.sh

```
#!/bin/bash

#SBATCH --time=00:12:00
#SBATCH --job-name=QBT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=10GB
#SBATCH --output=data/logs/QBT_filter_%A_%a.out
#SBATCH --error=data/logs/QBT_filter_%A_%a.err
#SBATCH --array=201-227%10

SAMPLE=$(cat data/clean/Alacant_SAGs_sel_227.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

N=3

#####################################

mkdir -p ~/lustre/qbt_filter${N}/quast/

~/store/quast/metaquast.py \
 --contig-thresholds 0,1000,3000,5000 \
 -o ~/lustre/qbt_filter${N}/quast/${SAMPLE} \
 ~/lustre/filters_clean/filter${N}/${SAMPLE}_filter${N}_clean.fasta

#####################################

module load cesga/2020

mkdir -p ~/lustre/qbt_filter${N}/tiara/

~/.local/bin/tiara \
 -i ~/lustre/filters_clean/filter${N}/${SAMPLE}_filter${N}_clean.fasta \
 -o ~/lustre/qbt_filter${N}/tiara/${SAMPLE}

#####################################

module load gcc/system busco/5.3.2

mkdir -p ~/lustre/qbt_filter${N}/busco/

BUSCO_db=eukaryota_odb10

busco \
 --in ~/lustre/filters_clean/filter${N}/${SAMPLE}_filter${N}_clean.fasta \
 -o lustre/qbt_filter${N}/busco/${SAMPLE} \
 -l ${BUSCO_db} \
 -m genome \
 --cpu ${SLURM_CPUS_PER_TASK}
```

## 5-QBT_test_filter_report.sh

```
#!/bin/sh

N=3

OUT=~/lustre/qbt_filter${N}/all_reports${N}

mkdir -p ${OUT}


DATA_DIR=~/lustre/qbt_filter${N}/busco/
OUT_FILE=${OUT}/busco_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | grep 'P' | head -1)
HEADERS=$(cat ${DATA_DIR}/${HEADERS_SAMPLE}/short_summary.specific.eukaryota_odb10.${HEADERS_SAMPLE}.txt | grep -v '^#' | sed '/^$/d' | grep -v '%' | perl -pe 's/.*\d+\s+//' | tr '\n' '\t')

echo -e "Sample\t${HEADERS}" > ${OUT_FILE}

for SAMPLE in $(ls ${DATA_DIR} | grep P)
do
  REPORT=$(cat ${DATA_DIR}/${SAMPLE}/short_summary.specific.eukaryota_odb10.${SAMPLE}.txt | \
  grep -v '^#' | perl -pe 's/^\n//' | awk '{print $1}' | tr '\n' '\t')
  echo -e "${SAMPLE}\t${REPORT}" >> ${OUT_FILE}
done


DATA_DIR=~/lustre/qbt_filter${N}/tiara/
OUT_FILE=${OUT}/tiara_report.txt

for SAMPLE in $(ls ${DATA_DIR} | grep '^P')
do
  cat ${DATA_DIR}/log_${SAMPLE} | \
  grep -e 'archaea' -e 'bacteria' -e 'eukarya' -e 'organelle' -e 'unknown' -e 'prokarya' -e 'mitochondrion' -e 'plastid' | \
  awk -v var=${SAMPLE} '{print var$0}' OFS='\t' \
  >> ${OUT_FILE}
done


DATA_DIR=~/lustre/qbt_filter${N}/quast/
OUT_FILE=${OUT}/quast_report.txt

HEADERS_SAMPLE=$(ls ${DATA_DIR} | grep 'P' | head -1)
HEADERS=$(cat ${DATA_DIR}/${HEADERS_SAMPLE}/transposed_report.tsv | head -1)

echo -e "Sample\t${HEADERS}" > ${OUT_FILE}

for SAMPLE in $(ls ${DATA_DIR} | grep '^P')
do
  REPORT=$(cat ${DATA_DIR}/${SAMPLE}/transposed_report.tsv | tail -1)
  echo -e "${SAMPLE}\t${REPORT}" >> ${OUT_FILE}
done
```

# GENE LINK & FINAL-FOLDER 

## 1-USE_filter_scaffold_gene_FUNCTION_ARG.sh

```
#!/bin/bash

#SBATCH --time=00:01:00
#SBATCH --job-name=filter3_gene_link
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1GB
#SBATCH --output=data/logs/filter3_gene_link_%A_%a.out
#SBATCH --error=data/logs/filter3_gene_link_%A_%a.err
#SBATCH --array=201-227%4

module load cesga/system R/4.2.2


SAMPLE=$(cat data/clean/Alacant_SAGs_sel_227.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}") #227



PROC_GTF_FILE=~/lustre/aleix_gtf_process_out/${SAMPLE}_gtf_processed.txt

FILTER3=~/lustre/tables_filter/${SAMPLE}_table6_filter3.tsv


OUT_FILE=~/lustre/filter3_scaffold_gene_link/${SAMPLE}



Rscript scripts/filter3_gene_link/filter_scaffold_gene_FUNCTION_ARG.R ${PROC_GTF_FILE} ${FILTER3} ${OUT_FILE}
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

## 2-get_gene_list.sh

```
OUT=lustre/filter3_gene_lists

mkdir -p ${OUT}


for SAMPLE in $(cat data/clean/Alacant_SAGs_sel_227.txt)
do
  	awk '{print $2}' lustre/filter3_scaffold_gene_link/${SAMPLE}_filter3_scaffold_gene_link.tsv | tail -n +2 > ${OUT}/${SAMPLE}_filter3_gene_list.txt

done
```

## 3-seqkit_grep.sh

```
module load seqkit

OUT=lustre/filter3_genes

mkdir -p ${OUT}


for SAMPLE in $(cat data/clean/Alacant_SAGs_sel_227.txt)
do
  	seqkit grep -f lustre/filter3_gene_lists/${SAMPLE}_filter3_gene_list.txt store/braker_ALACANT/aa/${SAMPLE}_augustus.hints.aa > ${OUT}/${SAMPLE}_filter3_genes.aa

done
```

## 4-add_sample_to_gene_header.sh

```
OUT=lustre/filter3_genes_sample_hdr

mkdir -p ${OUT}


SOURCE=lustre/filter3_genes


for SAMPLE in $(cat data/clean/Alacant_SAGs_sel_227.txt)
do

 sed "s/>\(.*\)/>${SAMPLE}_\1/g" ${SOURCE}/${SAMPLE}_filter3_genes.aa > ${OUT}/${SAMPLE}_filter3_genes_hdr.aa

done
```

## 5-seqkit_grep_codingseq.sh

```
module load seqkit

OUT=lustre/filter3_codingseq

mkdir -p ${OUT}


for SAMPLE in $(cat data/clean/Alacant_SAGs_sel_227.txt)
do
  	seqkit grep -f lustre/filter3_gene_lists/${SAMPLE}_filter3_gene_list.txt store/braker_ALACANT/codingseq/${SAMPLE}_augustus.hints.codingseq > ${OUT}/${SAMPLE}_filter3_genes.codingseq

done
```

## 6-add_sample_to_codingseq_header.sh

```
OUT=lustre/filter3_codingseq_sample_hdr

mkdir -p ${OUT}


SOURCE=lustre/filter3_codingseq


for SAMPLE in $(cat data/clean/Alacant_SAGs_sel_227.txt)
do

 sed "s/>\(.*\)/>${SAMPLE}_\1/g" ${SOURCE}/${SAMPLE}_filter3_genes.codingseq > ${OUT}/${SAMPLE}_filter3_genes_hdr.codingseq

done
```

## 7-build_filter3_folders.sh

```
OUT=lustre/filter3_final_folders


for SAMPLE in $(cat data/clean/Alacant_SAGs_sel_227.txt)
do
  	mkdir -p ${OUT}/${SAMPLE}


       	cp lustre/filter3_genes_sample_hdr/${SAMPLE}_filter3_genes_hdr.aa ${OUT}/${SAMPLE}/

       	cp lustre/filter3_codingseq_sample_hdr/${SAMPLE}_filter3_genes_hdr.codingseq ${OUT}/${SAMPLE}/

        cp lustre/filters_clean/filter3/${SAMPLE}_filter3_clean.fasta ${OUT}/${SAMPLE}/${SAMPLE}_filter3_clean_scaffolds.fasta

done
```

## 8-add_gtf_to_final_file.sh

```
for SAMPLE in $(cat data/clean/Alacant_SAGs_sel_227.txt)
do

        cp store/braker_ALACANT/gtf/${SAMPLE}_augustus.hints.gtf store/filter3_final_folders/${SAMPLE}/

done
```

## 9-add_assemblys_to_final_folder.sh

```
for SAMPLE in $(cat data/clean/Alacant_SAGs_sel_227.txt)
do

        cp store/SAGS_Alacant/scaffolds/${SAMPLE}_K127_scaffolds.fasta store/filter3_final_folders/${SAMPLE}/

done
```
