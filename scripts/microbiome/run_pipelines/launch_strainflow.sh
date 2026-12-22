nextflow run /path/to/strainflow/main.nf \
  -profile beast,apptainer \
  --input samplesheet_strainflow_FFIT.tsv \
  --profiles /media/evgmaster/Data_12Tb/Amir/ERIE_FFIT/FFIT/results/metaphlan/combined_table.txt \
  --outdir /media/evgmaster/Data_12Tb/Amir/ERIE_FFIT/FFIT/results/strainflow