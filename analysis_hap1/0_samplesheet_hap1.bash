#!/bin/bash
set -euxo pipefail
{
    source bin/paths.sh

    mkdir -p $RESULTS_OUTPUT_PATH/nextflow_in

    sed 's|DATA_HAP1_PATH|'"$DATA_HAP1_PATH"'|g' \
        < data/nextflow_inputs_templates/hap1_nf.csv \
        > $RESULTS_OUTPUT_PATH/nextflow_in/hap1_nf.csv
}
