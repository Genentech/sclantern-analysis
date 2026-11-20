#!/bin/bash
set -euxo pipefail
{
    SCRIPT_PATH="$(realpath "${BASH_SOURCE[0]}")"
    SCRIPT_DIR="$(dirname "$SCRIPT_PATH")"
    
    source $SCRIPT_DIR/bin/paths.sh

    $SCLANTERN_NF_PATH/bin/merge_sample_bams.py \
        --sample_sheet $RESULTS_OUTPUT_PATH/nextflow_in/hap1_nf_unmerged.csv \
        --merged_name merged \
        --outdir $RESULTS_OUTPUT_PATH/nextflow_in/hap1_merged
}
