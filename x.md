# SAGs pipeline

## 0. Preprocessing

### Check general statistics of raw files

    0.1-seqkit_stats.sh

### Clean files

    0.2-trimgalore.sh

### Check general statistics for clean files

    0.3-seqkit_stats_clean.sh

### Run fastqc to check overall quality

    0.4-fastqc.sh

### Concatenate

Samples tend to be spread into many files, we create a single file for R1 and R2.

    0.5-concatenate.sh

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