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

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/tracerseq_celldistpipeline_noBatchCorrect")
dir.create(plot_dir, recursive=TRUE)

# long datatable of counts

deepv_counts_long <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "tracerseq/deepv.combined_allele_read_count.tsv.gz"
    )
)

trgt_counts_long <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "tracerseq/trgt.combined_allele_read_count.tsv.gz"
    )
)

dup_loci <- intersect(unique(deepv_counts_long$locus), unique(trgt_counts_long$locus))

deepv_counts_long %<>%
    lazy_dt() %>%
    filter(!(locus %in% dup_loci)) %>%
    as.data.table()

dt_counts_long <- rbind(deepv_counts_long, trgt_counts_long)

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

cell_meta$clone_num <- as.integer(stringr::str_match(cell_meta$clone, "GFPBC_libC_(\\d+)")[,2])
cell_meta$clone_treat <- paste0(cell_meta$clone_num, "_", cell_meta$treatment)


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

# plot abundances at the 2 timepoints

cell_meta %>%
    dplyr::mutate(clone_num=stringr::str_match(clone, "GFPBC_libC_(\\d+)")[,2]) %>%
    dplyr::group_by(treatment, clone_num) %>%
    dplyr::summarize(n=dplyr::n(), .groups='drop') %>%
    tidyr::pivot_wider(names_from=treatment, values_from=n, values_fill=0) %>%
    dplyr::mutate(clone_num=as.character(clone_num)) %>%
    ggplot(aes(x=baseline, y=p14)) +
    geom_point(aes(color=clone_num)) +
    ggrepel::geom_text_repel(aes(label=clone_num)) +
    scale_color_manual(values=clone_colors2) +
    theme_bw(base_size=16) +
    theme(legend.position='none') ->
    p
p

save_plot(p, file.path(plot_dir, "xy_abunds"))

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

est_fmm_dim <- estimateFmmDimensionality(fit_fmm_filt, method="gavish_donoho")
est_fmm_dim

manual_dim_cutoff <- 7
#manual_dim_cutoff <- est_fmm_dim$cutoff_index

data.frame(
    eigenvalues = est_fmm_dim$eigenvalues
) %>%
    dplyr::mutate(rank = seq_len(dplyr::n())) %>%
    ggplot(aes(x = rank, y = eigenvalues)) +
    geom_line() +
    geom_point() +
    geom_vline(aes(xintercept=cutoff+.5, color=cutoff_method),
               lty='dashed',
               data=data.frame(
                   cutoff=c(est_fmm_dim$cutoff_index, manual_dim_cutoff),
                   cutoff_method = c(est_fmm_dim$method, "manual")
               )) +
    theme_bw(base_size=16) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, 'est_fmm_dim'))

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

data.frame(
    p14=mi_cutoff_p14$mutualinfo,
    baseline=mi_cutoff_baseline$mutualinfo
) %>%
    tibble::rownames_to_column('locus') %>%
    ggplot(aes(x=baseline, y=p14, color=locus %in% keep_loci)) +
    ggrastr::rasterize(geom_point(shape=1), dpi=300) +
    scale_x_continuous(trans='log1p', breaks=c(0, 10^(0:3))) +
    scale_y_continuous(trans='log1p', breaks=c(0, 10^(0:3))) +
    theme_bw(base_size=16) +
    scale_color_manual(values=palette()) +
    theme(legend.position='bottom')->
    p
p <- ggExtra::ggMarginal(p)
p

save_plot(p, file.path(plot_dir, "est_mi"))

system.time(
    pipeline <- fitCellDistancePipeline(
        cac_filt,
        init=fit_fmm_filt,
        pseudocount = 1,
        n_pcs = manual_dim_cutoff,
        keep_loci = keep_loci,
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

# Function to subset cells to the main clones, and optionally
# subsample the number of cells per clone+treatment
subset_cells <- function(keep_clone, cells_per_group=NULL) {
    if (is.integer(keep_clone) || is.numeric(keep_clone)) {
        keep_clone <- select_plt_clones(keep_clone)
    }

    if (is.null(cells_per_group)) {
        cells_per_group <- Inf
    }
    
    cell_meta_filt %>%
        dplyr::filter(clone %in% keep_clone) %>%
        dplyr::group_by(clone, treatment) %>%
        dplyr::reframe(cell_id=sample(cell_id, min(cells_per_group, dplyr::n())), .groups='drop') %>%
        .$cell_id
}

top8clone_cells <- subset_cells(plt_clone)

d <- pipeline$dist

# NOTE: Use this patched/forked version of phylobuild:
# https://github.com/slowkow/phylobuild/pull/1
system.time(
    #tr <- ape::nj(d)
    tr <- phylobuild::fast_nj(d, method='nj')
)

tr <- ape::keep.tip(tr, top8clone_cells)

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

save_plot(p, file.path(plot_dir, "nj_clone"), w=8, h=8)

ggtree(tr, layout='ape') %<+%
    tibble::rownames_to_column(cell_meta_filt, "cell_name") +
    geom_tippoint(aes(colour=treatment)) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, "nj_treatment"), w=8, h=8)
