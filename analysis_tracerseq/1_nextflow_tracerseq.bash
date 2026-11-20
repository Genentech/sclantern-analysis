#!/bin/bash
set -euxo pipefail
{
    source paths.sh

    mkdir -p $RESULTS_OUTPUT_PATH/nextflow

    nextflow $SCLANTERN_NF_PATH/main.nf \
             -profile shpc \
             -resume \
             -work-dir $RESULTS_WORK_DIR \
             --sample_sheet $RESULTS_OUTPUT_PATH/nextflow_in/tracerseq_nf.csv \
             --ref_fa $REF_FA_PATH \
             --repeats_bed $REPEATS_BED_PATH \
             --outdir $RESULTS_OUTPUT_PATH/nextflow_out/tracerseq
}
