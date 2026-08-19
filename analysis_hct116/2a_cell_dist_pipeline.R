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

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/hct116_celldistpipeline")
dir.create(plot_dir, recursive=TRUE)

# long datatable of counts

deepv_counts_long <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "hct116/deepv.combined_allele_read_count.tsv.gz"
    )
)

trgt_counts_long <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "hct116/trgt.combined_allele_read_count.tsv.gz"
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

# make metadata table

df_singlet <- rbind(
    read.csv("data/hct116.cell.hashgroup_singlet.csv") %>%
        dplyr::mutate(cell_id=paste0("cells_", cellbarcode)),
    read.csv("data/hct116.nuclei.hashgroup_singlet.csv") %>%
        dplyr::mutate(cell_id=paste0("nuclei_", cellbarcode))
)

df_hashgroup2clone <- read.csv('data/hct116.hashgroup2clone.csv')

cell_meta <- dplyr::inner_join(
    df_singlet, df_hashgroup2clone
)
rownames(cell_meta) <- cell_meta$cell_id

cell_meta$cellnuc <- dplyr::if_else(
    startsWith(cell_meta$cell_id, "cells"),
    "cell", "nuc"
)

clone_colors <- pals::brewer.paired(10)[c(10,2:6)]
names(clone_colors) <- c("B", "B1E3B6", "B1D4B2", "B1D4G2", "F1B9C2", "F1E10C6")

cellnuc_colors <- palette()[1:2]
names(cellnuc_colors) <- c('cell', 'nuc')

# initialize with global model

fit_fmm_global <- fitFiniteMixtureModel(
    cac,
    n_clusters = 20,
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

# filter cells
# TODO: Additional QC filters?

keep_cells <- intersect(colnames(cac), rownames(cell_meta))

cac_filt <- cac[, keep_cells]
fit_fmm_filt <- fit_fmm[,keep_cells]
cell_meta_filt <- cell_meta[keep_cells, ]

# estimate dimensionality

est_fmm_dim <- estimateFmmDimensionality(fit_fmm_filt, method="gavish_donoho")
est_fmm_dim

#manual_dim_cutoff <- 12
manual_dim_cutoff <- est_fmm_dim$cutoff_index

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

is_nuc <- cell_meta[colnames(cac_filt), 'cellnuc'] == 'nuc'

est_mi_cutoff_nuc <- estimateMiCutoff(fit_fmm_filt[,is_nuc], cac_filt[,is_nuc], alpha=.05)
est_mi_cutoff_nuc

est_mi_cutoff_cell <- estimateMiCutoff(fit_fmm_filt[,!is_nuc], cac_filt[,!is_nuc], alpha=.05)
est_mi_cutoff_cell

mutinfo_sorted_cell <- sort(est_mi_cutoff_cell$mutualinfo, decreasing = TRUE)
mutinfo_sorted_nuc <- sort(est_mi_cutoff_nuc$mutualinfo, decreasing = TRUE)

#keep_loci <- intersect(est_mi_cutoff_nuc$loci, est_mi_cutoff_cell$loci)

#keep_loci <- est_mi_cutoff_nuc$mutualinfo >= 20 | est_mi_cutoff_cell$mutualinfo >= 40
#keep_loci <- names(keep_loci)[keep_loci]

n_loc_per <- 50
keep_loci <- union(names(mutinfo_sorted_cell)[1:n_loc_per],
                   names(mutinfo_sorted_nuc)[1:n_loc_per])


data.frame(
    mutualinfo_nuc=est_mi_cutoff_nuc$mutualinfo,
    mutualinfo_cell=est_mi_cutoff_cell$mutualinfo
) %>%
    tibble::rownames_to_column('locus') %>%
    dplyr::mutate(keep_loc = locus %in% keep_loci) %>%
    ggplot(aes(x=mutualinfo_nuc, y=mutualinfo_cell, color=keep_loc)) +
    ggrastr::rasterize(geom_point(shape=1), dpi=300) +
    #geom_hline(yintercept=est_mi_cutoff$cutoff, lty='dotted') +
    scale_y_continuous(trans="log1p", breaks=c(0,10^(0:6))) +
    scale_x_continuous(trans="log1p", breaks=c(0,10^(0:6))) +
    scale_color_manual(values=c('grey', 'red')) +
    #scale_x_log10() +
    theme_bw(base_size=16) ->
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
        batch = cell_meta_filt[,'cellnuc'],
        verbose = 2
    )
)

# Plot PCA

stopifnot(rownames(cell_meta_filt) == rownames(pipeline$cell_pca))

cbind(
    cell_meta_filt,
    `colnames<-`(pipeline$cell_pca, sprintf("PC%d", 1:ncol(pipeline$cell_pca)))
) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=PC1, y=PC2, color=clone)) +
    geom_point(shape=1) +
    scale_color_manual(values=clone_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "pca"))

cbind(
    cell_meta_filt,
    `colnames<-`(pipeline$cell_pca, sprintf("PC%d", 1:ncol(pipeline$cell_pca)))
) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=PC1, y=PC2, color=cellnuc)) +
    geom_point(shape=1) +
    scale_color_manual(values=cellnuc_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "pca_cellnuc"))

# Plot UMAP

set.seed(202607091437 %% (2^31-1))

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

save_plot(p, file.path(plot_dir, "umap"))

cbind(
    cell_meta_filt,
    fit_umap
) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=UMAP1, y=UMAP2, color=cellnuc)) +
    geom_point(shape=1) +
    scale_color_manual(values=cellnuc_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "umap_cellnuc"))

# neighbor joining tree

system.time(
    tr <- ape::nj(pipeline$dist)
)

ggtree(tr, layout='ape') %<+%
    dplyr::relocate(cell_meta, cell_id) +
    ggrastr::rasterise(geom_point(
        data = function(d) {
            d %>% dplyr::filter(isTip) %>% dplyr::slice_sample(prop = 1)
        },
        #shape=1,
        aes(color = clone)
    ), dpi=300) +
    scale_color_manual(values=clone_colors) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, "nj"), w=6, h=5)

ggtree(tr, layout='ape') %<+%
    dplyr::relocate(cell_meta, cell_id) +
    ggrastr::rasterise(geom_point(
        data = function(d) {
            d %>% dplyr::filter(isTip) %>% dplyr::slice_sample(prop = 1)
        },
        #shape=1,
        aes(color = cellnuc)
    ), dpi=300) +
    scale_color_manual(values=cellnuc_colors) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, "nj_cellnuc"), w=6, h=5)

# Heatmaps

nloc_plt <- 20
plt_loc <- union(names(mutinfo_sorted_nuc)[1:nloc_plt],
                 names(mutinfo_sorted_cell)[1:nloc_plt])
#plt_loc <- keep_loci

library(biomaRt)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

loc2gene <- get_gene_names(plt_loc, ensembl)

d <- hclust(dist(t(do.call(rbind, pipeline$freq_list))), method='ward.D2')

p <- heatmapLocusMatrixList(
    pipeline$freq_list[plt_loc],
    cell_meta_filt[,c('clone', 'cellnuc'),drop=F],
    gene_names = loc2gene,
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors,
        cellnuc=cellnuc_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_top_freqs"), w=18, h=9)

cnt_list_plt <- lapply(cac_filt[plt_loc], as.matrix)

emp_freq_plt <- lapply(cnt_list_plt, function(x) sweep(x, 2, colSums(x), '/'))

p <- heatmapLocusMatrixList(
    emp_freq_plt,
    cell_meta_filt[,c('clone', 'cellnuc'),drop=F],
    gene_names = loc2gene,
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors,
        cellnuc=cellnuc_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_emp_freqs"), w=18, h=9)

log10p_cnt_list <- lapply(cnt_list_plt, function(x) log10(x+1))

p <- heatmapLocusMatrixList(
    log10p_cnt_list,
    cell_meta_filt[,c('clone', 'cellnuc'),drop=F],
    gene_names = loc2gene,
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors,
        cellnuc=cellnuc_colors
    ),
    colors = rev(pals::cubehelix(10))
)
p

save_plot(p, file.path(plot_dir, "heatmap_log10cnt"), w=18, h=9)

### compute ARI of ground truth with Ward clusters

d <- as.dist(sqrt(pipeline$dist))
d <- hclust(d, method='ward.D2')
cl <- cutree(d, 6)
ari <- mclust::adjustedRandIndex(cell_meta_filt$clone, cl)

writeLines(as.character(ari), file.path(plot_dir, "ward_ari.txt"))

cbind(
    cell_meta_filt,
    fit_umap
) %>%
    dplyr::mutate(cluster=as.factor(cl)) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=UMAP1, y=UMAP2, color=cluster)) +
    geom_point(shape=1) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "umap_wardClust"))
