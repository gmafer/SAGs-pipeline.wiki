# SAGs pipeline

## 0. Preprocessing

### Check general statistics of raw files

[0.1-seqkit_stats.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#01-seqkit_statssh)


### Clean files

Clean reads by trimming adapters.

[0.2-trimgalore.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#02-trimgaloresh)


### Check general statistics for clean files

Repeat seqkit for the trimmed reads.

[0.3-seqkit_stats_clean.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#03-seqkit_stats_cleansh)

### Concatenate

In the case of having several repetitions for each SAG, we need to concatenate the files and put reads together.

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

QUAST (Quality Assessment Tool for Genome Assemblies): evaluate the quality of the assembly.

BUSCO (Benchmarking Universal Single-Copy Orthologs): given a database of eukaryote genes, search them inside our assemblies. Then computes how many of them were found, and if they were found complete or fragmented.

Tiara: deep-learning-based approach for the classification of sequences into eukarya, bacteria, archea, organelle...

[3.1-quast_busco_tiara_updated.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#31-quast_busco_tiara_updatedsh)
> (there might be some errors due to updates)

### Create individual reports for each program.

[3.3-report_quast_busco_tiara_updated.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#33-report_quast_busco_tiara_updatedsh)
> (there might be some errors due to updates)


## R script to summarize all QUAST, BUSCO & Tiara reports into a single report file

[3.4-qbt_summary.R](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#34-qbt_summaryR)


# Filter scaffolds by length < 1000bp + Bacteria removal using Tiara

First of all, filter out scaffolds smaller than 1000bp. Then, (if needed) run Tiara individually. Finally, use information from Tiara to remove scaffolds classified as bacterial, archaea, or prokaaryote.

[filter_length_contigs.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#filter_length_contigssh)

[tiara_only.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#tiara_onlysh)

[grep_remove_bac_arch_pro.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#grep_remove_bac_arch_prosh)

# BLAST 18S: PR2 database

Perform Blast using PR2 database.

[0-blast_SAGs_pr2.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#0-blast_sags_pr2sh)

Concatenate all best_hit files and add each sample name.

[1-concatenate_blast_pr2_sample_add_col.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#1-concatenate_blast_pr2_sample_add_colsh)

Get a file with all the scaffolds found to have 18S.

[2-get_sample_node_get_scaffolds_pr2.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#2-get_sample_node_get_scaffolds_pr2sh)

# Functional Annotation

## Augustus & eggNOG

[03_Augustus_prediction_DLE.slurm](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#03_Augustus_prediction_DLEslurm)

[09_eggnog.slurm](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#09_eggnogslurm)


# CESGA

Installing Tiara:

```
mkdir ./local
cd ./local
pip install tiara`
```

Installing Quast:

```
cd $STORE
git clone https://github.com/ablab/quast.git
```
### CESGA Quast, BUSCO & TIARA

(pending)

### CESGA qbt_summary.R

[qbt_summary.R](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#qbt_summaryr)

### CESGA Spades (67)

[spades_67_lustre_scratch.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS#spades_67_lustre_scratchsh)

### CESGA Braker

(pending)