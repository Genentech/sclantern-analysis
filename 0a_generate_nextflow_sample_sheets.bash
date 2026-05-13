#!/bin/bash
set -euxo pipefail
{
    source paths.sh

    mkdir -p $RESULTS_OUTPUT_PATH/nextflow_in

    sed 's|DATA_HAP1_PATH|'"$DATA_HAP1_PATH"'|g' \
        < nextflow_inputs_templates/hap1_nf.csv \
        > $RESULTS_OUTPUT_PATH/nextflow_in/hap1_nf.csv

    sed 's|DATA_HCT116_PATH|'"$DATA_HCT116_PATH"'|g' \
        < nextflow_inputs_templates/hct116_nf.csv \
        > $RESULTS_OUTPUT_PATH/nextflow_in/hct116_nf.csv

    sed 's|DATA_TRACERSEQ_PATH|'"$DATA_TRACERSEQ_PATH"'|g' \
        < nextflow_inputs_templates/tracerseq_nf.csv \
        > $RESULTS_OUTPUT_PATH/nextflow_in/tracerseq_nf.csv
}
