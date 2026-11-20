#!/bin/bash
set -euxo pipefail
{
    SCRIPT_PATH="$(realpath "${BASH_SOURCE[0]}")"
    SCRIPT_DIR="$(dirname "$SCRIPT_PATH")"
    source $SCRIPT_DIR/bin/paths.sh

    mkdir -p $RESULTS_OUTPUT_PATH/nextflow

    nextflow $SCLANTERN_NF_PATH/main.nf \
             -profile shpc \
             -resume \
             -work-dir $RESULTS_WORK_DIR \
             --sample_sheet $RESULTS_OUTPUT_PATH/nextflow_in/hap1_merged/merged.sample_sheet.csv \
             --ref_fa $REF_FA_PATH \
             --repeats_bed $REPEATS_BED_PATH \
             --cluster_rerun_calling 1 \
             --outdir $RESULTS_OUTPUT_PATH/nextflow_out/hap1
}
