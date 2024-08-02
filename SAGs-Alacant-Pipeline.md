# !!!
# CAMBIAR LINKS POR LOS SCRIPTS QUE CORRESPONDEN EN SCRIPTS2
# !!!

# SAGs Alacant Pipeline

## 0. Preprocessing

### SeqKit
Check general statistics of raw files

[0.1-seqkit_stats.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#01-seqkit_statssh)


### Trim Galore

Automatically detects and removes adapter sequences from reads. It supports single-end and paired-end sequencing data.
Uses Cutadapt for the actual trimming process, ensuring flexibility and reliability.

`--paired` indicates that we have paired-end sequencing data, that is forward and reverse reads. In this line, we just need to indicate whichare the pairs. In our case they are differentiated by R1 and R2 inside the reads name (R1 = forward, R2 = reverse). Notice

`--length` sets the minimum length for retaining reads after trimming. In our case, we put 75.

[0.2-trimgalore.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#02-trimgaloresh)


### Seqkit Post Trim Galore

Just repeat SeqKit but now for the trimmed reads. Check that the trimming has been properly done.

[0.3-seqkit_stats_clean.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#02-trimgaloresh)

### Concatenate

In the case of having several sequencing repetitions for each SAG, we need to concatenate all reads that should go together.

[0.5-concatenate.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#05-concatenatesh)

## 1. mTags pipeline

Check the general taxonomy of your reads using 18S-V4 fragments (mTags).

### Extract reads containing 18S-V4 region signal

[1.1-extraction_blast.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#11-extraction_blastsh)

Performs a basic BLAST of your reads against the eukaryotesV4 blast database. Generates mTags, which show the specific sequence of the hits.

Result: 
-data/clean/extraction_blast/* 
*.hits = “identification code” of the hits
*.blast = “identification code” + specie_group_supergroup + data

-data/clean/mtags/*.mtags.fna = “id code” with its entire sequence

### Classify mTags

[1.2-mtags_classification.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#12-mtags_classificationsh)

Generates OTU table. Some additional R scripts are needed to clean and sort the table so it becomes more readable and has a better format for later analyses. 

Result: data/clean/mtags/easig_sags_A105_mtags.fasta & easig_sags_A105_otuTable.txt

### Process OTU table

[1.3-process_OTU.R](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#13-process_otur) 

> (could 100% be better optimized)

## 2. DNA Assembly

### Assemble with SPAdes

[spades_127_sel252.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#spades_127_sel252sh)

Unify forward and reverse sequences to obtain the whole genome.

Result: data/clean/assembly/*, inside each sample, find contigs and scaffolds.

## Post-Assembly Statistics: QUAST, BUSCO & Tiara

QUAST (Quality Assessment Tool for Genome Assemblies): evaluate the quality of the assembly.

BUSCO (Benchmarking Universal Single-Copy Orthologs): given a database of eukaryote genes, BUSCO searches them inside our assemblies. Then computes how many of them were found, and if they were found complete or fragmented.

Tiara: a deep-learning-based approach for the classification of sequences into eukarya, bacteria, archaea, organelle...

[QBT_DAVID_52.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#qbt_david_52sh)


### Create individual reports for each program.

Takes the most important files of Quast, BUSCO, and Tiara and merges them all to create one report for each program.

[qbt_david_52_report.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#qbt_david_52_reportsh)

## R script to summarize all QUAST, BUSCO & Tiara reports into a single report file

From the 3 reports, we take what we consider to be the most relevant columns and create one single final report.

[qbt_summary.R](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#qbt_summaryr)

# BRAKER

### Important initial steps

1. Download GeneMark license (GeneMark-ES/ET/EP+ ver 4.72_lic): http://topaz.gatech.edu/GeneMark/license_download.cgi
2. Send it to your cluster `home` directory via `scp`.
3. Do `gunzip`.
4. Rename it to to .gm_key.

```
mv <license file> .gm_key
```

5. Download the database for BRAKER.

```
wget  https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Eukaryota.fa.gz
```
## Execute BRAKER

Here is a general ideal script for BRAKER. Notice how in `cd $LUSTRE_SCRATCH` it's changing directory to this `LUSTRE_SCRATCH` kinda limbo space and it will create a folder for each sample. Inside this folder is where all the files (lots of files) will be generated. In the end, if everything is finished well, the most important files (_.aa_, _.codingseq_, _.gtf_, _.log_) will be copied to folders in `lustre`, where they are accessible. 

[braker_general.sh]()

However, it's really common for some samples to fail. In that case, we don't want BRAKER to write things in LUSTRE_SCRATCH because we want to be able to see what is going on. Here is a modified script just for those cases where we don't want to use `LUSTRE_SCRATCH`. It's nothing special, just a script where some lines are commented.

[braker_redo.sh]()

Notice how the script starts with `N=10`. That's the iteration number. Due to the failures, Aleix Obiol discovered a way to fix the problem. It essentially consists of finding the corrupted _nuc\*prot\*_ files inside the **Spaln** folder that BRAKER generates. This _nuc\*prot\*_ file has some numbers that are related to proteins inside the database. With the following script, we can remove those proteins that are being problematic and create a new database without them. So each new database will have its iteration number `N` to be used in the `braker_redo.sh` script.

[ALEIX_BRAKER_Spaln_solution_seqkit_grep_remove.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#aleix_braker_spaln_solution_seqkit_grep_removesh)

# POST-BRAKER

Once we have gene predictions...

[1-eggnog_mapper.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#1-eggnog_mappersh)

[2-clean_eggnog_annotation.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#2-clean_eggnog_annotationsh)

[3-use_ALEIX_get_prediction_stats.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#3-use_aleix_get_prediction_statssh)

[ALEIX_get_prediction_stats.R](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#aleix_get_prediction_statsr)

[4-use_kaiju_process_TABLE1_FUNCTIONS_ARG.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#4-use_kaiju_process_table1_functions_argsh)

[kaiju_process_TABLE1_FUNCTIONS_ARG.R](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#kaiju_process_table1_functions_argr)

***
# TEST-FILTER

[1-process_leftovers_new_tiara.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#1-process_leftovers_new_tiarash)

[2-use_kaiju_process_FUNCTIONS_ARG.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#2-use_kaiju_process_functions_argsh)

[kaiju_process_FUNCTIONS_ARG_old_pipe.R](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#kaiju_process_functions_arg_old_piper)

[3-seqkit_greps.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#3-seqkit_grepssh)

[4.1_2_3-QBT_test_filter1.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#41_2_3-qbt_test_filter1sh)

[5-QBT_test_filter_report.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#5-qbt_test_filter_reportsh)

***
# GENE LINK & FINAL-FOLDER 

[1-USE_filter_scaffold_gene_FUNCTION_ARG.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#1-use_filter_scaffold_gene_function_argsh)

[filter_scaffold_gene_FUNCTION_ARG.R](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#filter_scaffold_gene_function_argr)

[2-get_gene_list.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#2-get_gene_listsh)

[3-seqkit_grep.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#3-seqkit_grepsh)

[4-add_sample_to_gene_header.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#4-add_sample_to_gene_headersh)

[5-seqkit_grep_codingseq.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#5-seqkit_grep_codingseqsh)

[6-add_sample_to_codingseq_header.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#6-add_sample_to_codingseq_headersh)

[7-build_filter3_folders.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#7-build_filter3_folderssh)

[8-add_gtf_to_final_file.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#7-build_filter3_folderssh)

[9-add_assemblys_to_final_folder.sh](https://github.com/gmafer/SAGs-pipeline/wiki/SCRIPTS2#9-add_assemblys_to_final_foldersh)
