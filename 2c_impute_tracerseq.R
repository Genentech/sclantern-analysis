library(magrittr)
library(ggplot2)

library(data.table)
library(dplyr)
library(dtplyr)

library(BiocParallel)
BPPARAM <- MulticoreParam()

source("paths.sh")

devtools::load_all(SCLANTERN_R_PATH)

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/tracerseq")
dir.create(plot_dir, recursive=TRUE)

imputed_dir <- file.path(RESULTS_OUTPUT_PATH, "imputed/tracerseq")
dir.create(imputed_dir, recursive=TRUE)

# cutoffs for number of umis per cell

deepv_cutoff <- 1200
trgt_cutoff <- 70

# tuning parameters. Number of loci to keep for analysis, and number
# of topics to use for topic/STRUCTURE modelling.

nloc <- 1000
ntopic <- 5

# minimum number of cells present to consider a locus
min_cells <- 50

# read the counts table

deepv_counts <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out/tracerseq",
        "deepv.combined_allele_read_count.tsv.gz"
    )
)

trgt_counts <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out/tracerseq",
        "trgt.combined_allele_read_count.tsv.gz"
    )
)

# convert to UmiSummarizedExperimentList

deepv_list_se_umi <- getUmiSummarizedExperimentList(
    deepv_counts, min_cells=min_cells, BPPARAM=BPPARAM
)

trgt_list_se_umi <- getUmiSummarizedExperimentList(
    trgt_counts, min_cells=min_cells, BPPARAM=BPPARAM
)

# apply cutoffs for number of UMIs per cell

deepv_counts[,c('cell', 'umi')] %>%
    group_by(cell) %>%
    summarize(deepv_numi=n()) ->
    deepv_numi

trgt_counts[,c('cell', 'umi')] %>%
    group_by(cell) %>%
    summarize(trgt_numi=n()) ->
    trgt_numi

full_join(
    deepv_numi, trgt_numi
) %>%
    mutate(deepv_numi=if_else(is.na(deepv_numi), 0, deepv_numi),
           trgt_numi=if_else(is.na(trgt_numi), 0, trgt_numi)) ->
    df_numi

df_numi %>%
    dplyr::filter(
        deepv_numi >= deepv_cutoff,
        trgt_numi >= trgt_cutoff
    ) %>%
    .$cell ->
    keep_cells

# plot the cutoffs

pdf(file.path(plot_dir, "numi_cutoffs.pdf"))
ggplot(df_numi, aes(x=deepv_numi, y=trgt_numi)) +
    geom_point(shape=1) +
    scale_x_log10() +
    geom_vline(xintercept=deepv_cutoff, lty='dashed') +
    geom_hline(yintercept=trgt_cutoff, lty='dashed') +
    scale_y_log10() +
    theme_bw(base_size=16) ->
    p
ggExtra::ggMarginal(p)
dev.off()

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

# select top loci for each. this may take some time.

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
