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
             --sample_sheet $RESULTS_OUTPUT_PATH/nextflow_in/hct116_nucleiOnly_nf.csv \
             --ref_fa $REF_FA_PATH \
             --outdir $RESULTS_OUTPUT_PATH/nextflow_out/hct116_nucleiOnly \
             --repeats_bed $REPEATS_BED_PATH \
             --cluster_rerun_calling 1
}
