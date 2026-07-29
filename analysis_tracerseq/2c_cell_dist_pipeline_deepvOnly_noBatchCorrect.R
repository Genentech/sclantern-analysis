## This script is a copy of 2b_cell_dist_pipeline_deepvOnly.R, but
## without the batch correction step. The script has been simplified
## somewhat, in that plots that are identical between the two, or not
## otherwise relevant, are removed (the point of this script is to
## generate PCA, UMAP, NJ plots that are comparable, to demonstrate
## how the batch correction affects those)

library(magrittr)
library(ggplot2)

library(Matrix)

library(data.table)
library(dplyr)
library(dtplyr)

library(ggtree)

#devtools::document('~/devel/sclanternR')
#devtools::load_all('~/devel/sclanternR')

#devtools::install('~/devel/sclanternR')
library(sclanternR)

source("bin/paths.sh")
source("bin/plotting_utils.R")

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/tracerseq_celldistpipeline_deepvOnly_noBatchCorrect")
dir.create(plot_dir, recursive=TRUE)

# long datatable of counts

deepv_counts_long <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "tracerseq/deepv.combined_allele_read_count.tsv.gz"
    )
)


dt_counts_long <- deepv_counts_long

# FIXME: Use GRanges to find and filter out additional overlapping loci

cac <- CellAlleleCounts_from_dataframe(dt_counts_long)
stopifnot(rowSums(as(cac, 'CsparseMatrix') > 0) >= 2)

# read metadata

d14_clones <- read.csv(
    "data/top15clones_ls180_p_day14_rev.csv",
    stringsAsFactors = FALSE
)
# columns: hashgroup, cellbarcode
# barcodes already match the nextflow/imputed orientation (verified empirically)
colnames(d14_clones) <- c("clone", "barcode")
d14_clones$cell_id <- paste0("p14_", d14_clones$barcode)
d14_clones$treatment <- "p14"

baseline_clones <- read.csv(
    "data/top30clones_baseline_day0_imputed_orient.csv",
    stringsAsFactors = FALSE
)
# columns: gfp_bc, cell_bc
# barcodes have been reverse-complemented to match the nextflow/imputed
# orientation (see top30clones_baseline_day0.csv for the original)
colnames(baseline_clones) <- c("clone", "barcode")
baseline_clones$cell_id <- paste0("baseline_", baseline_clones$barcode)
baseline_clones$treatment <- "baseline"

cell_meta <- rbind(d14_clones, baseline_clones)
rownames(cell_meta) <- cell_meta$cell_id

summary(colnames(cac) %in% rownames(cell_meta))
summary(rownames(cell_meta) %in% colnames(cac))

# select largeset clones for plotting purposes

select_plt_clones <- function(n_keep_clone) {
    cell_meta %>%
        #dplyr::mutate(cell_sum=colSums(cac_filt)) %>%
        #dplyr::filter(cell_sum >= 1000) %>%
        dplyr::group_by(clone, treatment) %>%
        dplyr::summarize(n=dplyr::n(), .groups='drop') %>%
        tidyr::pivot_wider(names_from="treatment", values_from="n",
                           values_fill=0) %>%
        #dplyr::arrange(desc(pmin(baseline, p14))) %>%
        dplyr::filter(p14 > 0, baseline > 0) %>%
        dplyr::arrange(desc(baseline + p14)) ->
        df_n_per_clone

    df_n_per_clone$clone %>%
        head(n=n_keep_clone)
}

plt_clone <- sort(select_plt_clones(8))

clone_colors <- palette()[1:length(plt_clone)]
names(clone_colors) <- plt_clone

clone_colors2 <- clone_colors
names(clone_colors2) <- stringr::str_match(plt_clone, "GFPBC_libC_(\\d+)")[,2]

treatment_colors <- pals::okabe(2)
names(treatment_colors) <- c('baseline', 'p14')

# initialize with global model

fit_fmm_global <- fitFiniteMixtureModel(
    cac,
    n_clusters = 50,
    init = "hclust",
    combined_multinomial = TRUE,
    n_init_cells = NULL,
    tol=1e-12,
    verbose=2
)

# fit per-locus model

fit_fmm <- fitFiniteMixtureModel(
    cac,
    init = fit_fmm_global,
    tol=1e-12,
    verbose=2
)

# filter cells with missing clone label
keep_cells <- intersect(colnames(cac), rownames(cell_meta))

# TODO: Additional QC filters here?

cac_filt <- cac[, keep_cells]
fit_fmm_filt <- fit_fmm[,keep_cells]
cell_meta_filt <- cell_meta[keep_cells, ]

# estimate dimensionality

manual_dim_cutoff <- 11

# estimate number of loci

stopifnot(rownames(cell_meta_filt) == colnames(cac_filt))

is_p14 <- cell_meta_filt$treatment == 'p14'
cutoff_method <- "fdr"
cutoff_alpha <- .05

mi_cutoff_p14 <- estimateMiCutoff(fit_fmm_filt[,is_p14], cac_filt[,is_p14],
                                  method=cutoff_method,
                                  alpha = cutoff_alpha)

mi_cutoff_baseline <- estimateMiCutoff(fit_fmm_filt[,!is_p14], cac_filt[,!is_p14],
                                       method=cutoff_method,
                                       alpha = cutoff_alpha)

keep_loci <- union(mi_cutoff_p14$loci, mi_cutoff_baseline$loci)
length(keep_loci)

system.time(
    pipeline <- fitCellDistancePipeline(
        cac_filt,
        init=fit_fmm_filt,
        pseudocount = 1,
        n_pcs = manual_dim_cutoff,
        keep_loci = keep_loci,
        #batch = cell_meta_filt[,'treatment'],
        reestimate_loadings = 'auto',
        verbose = 2
    )
)

# Plot PCA

cbind(
    cell_meta_filt,
    `colnames<-`(pipeline$cell_pca, sprintf("PC%d", 1:ncol(pipeline$cell_pca)))
) %>%
    dplyr::filter(clone %in% plt_clone) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=PC1, y=PC2, color=clone)) +
    geom_point(shape=1) +
    scale_color_manual(values = clone_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "pca"), w=7, h=5)

cbind(
    cell_meta_filt,
    `colnames<-`(pipeline$cell_pca, sprintf("PC%d", 1:ncol(pipeline$cell_pca)))
) %>%
    dplyr::filter(clone %in% plt_clone) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=PC1, y=PC2, color=treatment)) +
    geom_point(shape=1) +
    scale_color_manual(values = treatment_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "pca_treatment"), w=6, h=5)

# Plot UMAP

set.seed(202607100704 %% (2^31-1))

fit_umap <- uwot::umap(pipeline$cell_pca)
colnames(fit_umap) <- sprintf("UMAP%d", 1:2)

cbind(
    cell_meta_filt,
    fit_umap
) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=UMAP1, y=UMAP2, color=clone)) +
    geom_point(shape=1) +
    scale_color_manual(values=clone_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "umap"), w=7, h=5)

cbind(
    cell_meta_filt,
    fit_umap
) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=UMAP1, y=UMAP2, color=treatment)) +
    geom_point(shape=1) +
    scale_color_manual(values=treatment_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "umap_treatment"), w=6, h=5)

# subset cells for plotting purposes

select_plt_cells <- function(cells_per_group, keep_clone) {
    if (is.integer(keep_clone) || is.numeric(keep_clone)) {
        keep_clone <- select_plt_clones(keep_clone)
    }
    
    cell_meta_filt %>%
        dplyr::filter(clone %in% keep_clone) %>%
        dplyr::group_by(clone, treatment) %>%
        dplyr::reframe(cell_id=sample(cell_id, min(cells_per_group, dplyr::n())), .groups='drop') %>%
        .$cell_id
}

set.seed(12345)
plt_cells <- select_plt_cells(100, plt_clone)

# neighbor joining tree

#tr_full <- ape::nj(pipeline$dist)
#tr <- ape::keep.tip(tr_full, plt_cells)

tr <- ape::nj(pipeline$dist[plt_cells,plt_cells])

ggtree(tr, layout='ape') %<+%
    tibble::rownames_to_column(cell_meta_filt, "cell_name") +
    geom_point(
        data = function(d) d %>% dplyr::filter(isTip) %>% dplyr::slice_sample(prop = 1),
        #shape=1,
        aes(color = clone)
    ) +
    scale_color_manual(values=palette()) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, "nj_clone.png"), w=8, h=8)

ggtree(tr, layout='ape') %<+%
    tibble::rownames_to_column(cell_meta_filt, "cell_name") +
    geom_tippoint(aes(colour=treatment)) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, "nj_treatment"), w=8, h=8)
