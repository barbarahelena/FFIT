#!/bin/bash
nextflow run /home/amir/pipelines/metagenomics_new/metagenomicspipeline/main.nf \
    -profile beast,apptainer \
    --input /media/evgmaster/Data_12Tb/Amir/ERIE_FFIT/FFIT/data/samplesheet_FFIT.csv \
    --genome GRCh38 \
    --outdir /media/evgmaster/Data_12Tb/Amir/ERIE_FFIT/FFIT/results \
    --subsamplelevel 10000000 \
    --skip_kraken \
    -resume