#!/bin/bash
set -euxo pipefail
{
    SCRIPT_PATH="$(realpath "${BASH_SOURCE[0]}")"
    SCRIPT_DIR="$(dirname "$SCRIPT_PATH")"
    
    source $SCRIPT_DIR/bin/paths.sh

    mkdir -p $RESULTS_OUTPUT_PATH/nextflow_in

    sed 's|DATA_TRACERSEQ_PATH|'"$DATA_TRACERSEQ_PATH"'|g' \
        < $SCRIPT_DIR/data/nextflow_inputs_templates/tracerseq_nf.csv \
        > $RESULTS_OUTPUT_PATH/nextflow_in/tracerseq_nf.csv
}
