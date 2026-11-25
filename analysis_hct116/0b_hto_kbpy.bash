#!/bin/bash
set -euxo pipefail
{
    source bin/paths.sh

    HTO_HCT116_DIR="/projects/site/gred/sclantern/hct116/00_raw/illumina_hashtag/241002"
    KBPY_OUTDIR="$RESULTS_OUTPUT_PATH/hashing/hct116"

    mkdir -p $KBPY_OUTDIR

    awk 'NR>1 {gsub(/,/, "\t"); print}' \
        data/hct116.hashgroup2clone.csv |
        sort -t$'\t' -k2,2 \
             > $KBPY_OUTDIR/features.tsv

    cd $KBPY_OUTDIR

    kb ref --workflow kite \
       -i mismatch.idx \
       -f1 mismatch.fa \
       -g t2g.txt \
       features.tsv

    kb count --h5ad -i mismatch.idx -g t2g.txt -x 10xv3 --workflow kite \
       -o cell \
       $HTO_HCT116_DIR/HCT116CellALT*.fastq.gz

    kb count --h5ad -i mismatch.idx -g t2g.txt -x 10xv3 --workflow kite \
       -o nuc \
       $HTO_HCT116_DIR/HCT116NucALT*.fastq.gz
}

