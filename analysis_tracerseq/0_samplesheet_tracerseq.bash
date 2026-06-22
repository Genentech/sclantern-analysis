#!/bin/bash
set -euxo pipefail
{
    source bin/paths.sh

    mkdir -p $RESULTS_OUTPUT_PATH/nextflow_in

    sed 's|DATA_TRACERSEQ_PATH|'"$DATA_TRACERSEQ_PATH"'|g' \
        < data/nextflow_inputs_templates/tracerseq_nf.csv \
        > $RESULTS_OUTPUT_PATH/nextflow_in/tracerseq_nf.csv
}
