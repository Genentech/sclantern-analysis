#!/usr/bin/env python

import os

import anndata as ad

import pegasusio as pgio
import demuxEM

from Bio.Seq import reverse_complement

with open("bin/paths.sh") as f:
    exec(f.read())

def run_demuxem(in_path, out_path):
    adata = ad.read_h5ad(in_path)

    adata = pgio.MultimodalData(adata)
    adata2 = adata.copy()

    demuxEM.estimate_background_probs(adata2)
    demuxEM.demultiplex(adata, adata2)

    ret = adata.obs
    ret = ret.loc[ret['demux_type'] == 'singlet']

    ret['barcode'] = [reverse_complement(x) for x in ret.index]

    ret.to_csv(out_path, index=False)

run_demuxem(
    os.path.join(RESULTS_OUTPUT_PATH, "hashing/hct116",
                 "cell",
                 "counts_unfiltered/adata.h5ad"),
    "data/hct116_cells_demuxem.csv"
)

run_demuxem(
    os.path.join(RESULTS_OUTPUT_PATH, "hashing/hct116",
                 "nuc",
                 "counts_unfiltered/adata.h5ad"),
    "data/hct116_nuclei_demuxem.csv"
)
