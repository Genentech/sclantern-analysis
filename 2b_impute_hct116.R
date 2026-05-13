library(magrittr)
library(ggplot2)

library(data.table)
library(dplyr)
library(dtplyr)

library(BiocParallel)
BPPARAM <- MulticoreParam()

source("paths.sh")

devtools::load_all(SCLANTERN_R_PATH)

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/hct116")
dir.create(plot_dir, recursive=TRUE)

imputed_dir <- file.path(RESULTS_OUTPUT_PATH, "imputed/hct116")
dir.create(imputed_dir, recursive=TRUE)

# tuning parameters. Number of loci to keep for analysis, and number
# of topics to use for topic/STRUCTURE modelling.

nloc <- 1000
ntopic <- 6

# minimum number of cells present to consider a locus
min_cells <- 100

# read the counts table

deepv_counts <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out/hct116",
        "deepv.combined_allele_read_count.tsv.gz"
    )
)

trgt_counts <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out/hct116",
        "trgt.combined_allele_read_count.tsv.gz"
    )
)

# convert to UmiSummarizedExperimentList.
# deepv can take a few minutes here.

deepv_list_se_umi <- getUmiSummarizedExperimentList(
    deepv_counts, min_cells=min_cells, BPPARAM=BPPARAM
)

trgt_list_se_umi <- getUmiSummarizedExperimentList(
    trgt_counts, min_cells=min_cells, BPPARAM=BPPARAM
)

# get the cells to keep
keep_cells <- c(
    paste0("cells_", read.csv("data/hct116.cell.hashgroup_singlet.csv")$cellbarcode),
    paste0("nuclei_", read.csv("data/hct116.nuclei.hashgroup_singlet.csv")$cellbarcode)
)

# get list of allele count matrices

trgt_cell_allele_cnt <- getCellAlleleCounts(
    trgt_list_se_umi, which.assay='counts',
    # pass the cell names to ensure the output is in the same
    # order as the metadata
    cells=keep_cells,
    BPPARAM=BPPARAM
)

deepv_cell_allele_cnt <- getCellAlleleCounts(
    deepv_list_se_umi, which.assay='counts',
    # pass the cell names to ensure the output is in the same
    # order as the metadata
    cells=keep_cells,
    BPPARAM=BPPARAM
)

# select top loci for each. this may take some time (~45min on my laptop)

trgt_cnt_sub <- subsetInformativeLoci(
    trgt_cell_allele_cnt,
    target_loci = nloc,
    n_topics = ntopic,
    verbose = TRUE
)

deepv_cnt_sub <- subsetInformativeLoci(
    deepv_cell_allele_cnt,
    target_loci = nloc,
    n_topics = ntopic,
    verbose = TRUE
)

# impute the allele frequencies

fit_structure_trgt <- fitStructureModel(
    trgt_cnt_sub,
    n_topics = ntopic,
    BPPARAM=BPPARAM
)

imputed_trgt <- predictStructureModel(
    fit_structure_trgt, trgt_cnt_sub
)

fit_structure_deepv <- fitStructureModel(
    deepv_cnt_sub,
    n_topics = ntopic,
    BPPARAM=BPPARAM
)

imputed_deepv <- predictStructureModel(
    fit_structure_deepv, deepv_cnt_sub
)

# save the imputed frequencies

saveRDS(
    imputed_trgt,
    file.path(imputed_dir, sprintf("trgt_nloc%d_ntopic%d.Rds",
                                   nloc, ntopic))
)

saveRDS(
    imputed_deepv,
    file.path(imputed_dir, sprintf("deepv_nloc%d_ntopic%d.Rds",
                                   nloc, ntopic))
)
