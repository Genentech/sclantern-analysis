#!/bin/bash
set -euxo pipefail
{
    source bin/paths.sh

    mkdir -p $RESULTS_OUTPUT_PATH/nextflow_in

    sed 's|DATA_HCT116_PATH|'"$DATA_HCT116_PATH"'|g' \
        < data/nextflow_inputs_templates/hct116_nf.csv \
        > $RESULTS_OUTPUT_PATH/nextflow_in/hct116_nf.csv
}
