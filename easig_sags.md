# SAGs pipeline

## 0. Preprocessing

### Check general statistics of raw files

[0.1-seqkit_stats.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#01-seqkit_statssh)


### Clean files

[0.2-trimgalore.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#02-trimgaloresh)



### Check general statistics for clean files

[0.3-seqkit_stats_clean.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#03-seqkit_stats_cleansh)

### Concatenate

[0.5-concatenate.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#05-concatenatesh)

## 1. mTags pipeline

Check general taxonomy using 18S-V4 fragments (mTags).

### Extract reads containing 18S-V4 region signal

[1.1-extraction_blast.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#11-extraction_blastsh)

Performs a basic BLAST in order to know what are the sequences we have. Also generates mTAGS, which show the specific sequence of the hits.

Result: 
-data/clean/extraction_blast/* 
*.hits = “identification code” of the hits
*.blast = “identification code” + specie_group_supergroup + data

-data/clean/mtags/*.mtags.fna = “id code” with its entire sequence

### Classify them

[1.2-mtags_classification.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#12-mtags_classificationsh)

Generates OTU table. Some additional R scripts are needed in order to clean and sort the table so it becomes more readable and has a better format for later analyses. 

Result: data/clean/mtags/easig_sags_A105_mtags.fasta & easig_sags_A105_otuTable.txt

### Process OTU table

[1.3-process_OTU.R](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#13-process_OTUR) 

> (could 100% be better optimized)


## 2. DNA Assembly

### Assemble with SPAdes

[2-spades_assembly.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#2-spades_assemblysh)

Unify forward and reverse sequences in order to obtain the whole genome.

Result: data/clean/assembly/*, inside each sample, find contigs and scaffolds.

## Post-Assembly Statistics: QUAST, BUSCO & Tiara

[3.1-quast_busco_tiara_updated.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#31-quast_busco_tiara_updatedsh)
> (there might be some errors due to updates)


    
[3.3-report_quast_busco_tiara_updated.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#33-report_quast_busco_tiara_updatedsh)
> (there might be some errors due to updates)

Run it interactively as follows: 

```
bash 3.3-report_quast_busco_tiara_updated.sh
```  

## R script to summarize all QUAST, BUSCO & Tiara reports into a single report file

[3.4-qbt_summary.R](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#34-qbt_summaryR)


# Bacteria removal using Tiara

```
#!/bin/sh

#SBATCH --account=emm2
#SBATCH --job-name=grep_remove_scaff
#SBATCH --cpus-per-task=24
#SBATCH --ntasks-per-node=1
#SBATCH --output=seq1/data/logs/grep_remove_scaff%A_%a.out
#SBATCH --error=seq1/data/logs/grep_remove_scaff%A_%a.err
#SBATCH --array=1-128%16

#================================================
DATA_DIR='seq1/data/clean/assembly'
SAMPLE=$(cat seq1/data/clean/samples.txt | awk "NR == ${SLURM_ARRAY_TASK_ID}")

grep bacteria seq1/data/clean/quast_busco_tiara/tiara/${SAMPLE} | awk '{print $1}' > seq1/data/clean/all_scaff_toremove/${SAMPLE}_all_scaff.txt
grep archaea seq1/data/clean/quast_busco_tiara/tiara/${SAMPLE} | awk '{print $1}' >> seq1/data/clean/all_scaff_toremove/${SAMPLE}_all_scaff.txt

module load seqkit
seqkit grep \
 -v ${DATA_DIR}/${SAMPLE}/scaffolds.fasta \
 -f seq1/data/clean/all_scaff_toremove/${SAMPLE}_all_scaff.txt > ${DATA_DIR}/${SAMPLE}/scaffolds_mod.fasta

#SAMPLE=$(ls ${DATA_DIR} | awk "NR == ${SLURM_ARRAY_TASK_ID}")
#awk 'BEGIN{while((getline<"seq1/data/clean/all_toremove/${SAMPLE}_all.txt")>0)l[">"$1]=1}/^>/{f=!l[$1]}f' ${DATA_DIR}/${SAMPLE}/contigs.fasta > ${DATA_DIR}/${SAMPLE}/contigs_mod.fasta
```

# Functional Annotation

## Augustus & eggNOG

03_Augustus_prediction_DLE.slurm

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

09_eggnog.slurm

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
