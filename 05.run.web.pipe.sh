#!/bin/bash

Rscript 05.retraining.poa.for.web.r \
  --userdata ./data/demo.user.data.csv \
  --ukbbprot ./data/demo.protData.csv \
  --ukbbba ./data/demo.phenobaData.csv \
  --sampleid 1 \
  --protein_from_column 7 \
  --protein_end_column 106 \
  --region_column 5 \
  --sex_column 2 \
  --precise_qc no \
  --output_prediction ./output/poa_body_organ_pred.csv \
  --output_statistics ./output/poa_body_organ_stats.xlsx
