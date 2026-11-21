source("tracerseq_analysis_setup.R")

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/tracerseq_celldistpipeline")
dir.create(plot_dir, recursive=TRUE)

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


## Fit initial model

fit_init <- fitCellDistancePipeline(
    cac_filt,
    batch = cell_meta_filt[,'treatment'],
    verbose=1
)


# scree plot

p <- plot(fit_init$scree)
p

save_plot(p, file.path(plot_dir, 'est_fmm_dim'))

# plot mutualinfo/selected loci

p <- fit_init %>%
    {cbind(
        as.data.frame(.$mutualinfo),
        keep = rownames(.$mutualinfo) %in% .$keep_loci
    )} %>%
    tidyr::pivot_longer(-keep, names_to="batch", values_to="mutualinfo") %>%
    dplyr::group_by(batch) %>%
    dplyr::arrange(desc(mutualinfo)) %>%
    dplyr::mutate(rank=1:dplyr::n()) %>%
    dplyr::ungroup() %>%
    dplyr::filter(rank <= 100) %>%
    ggplot(aes(x=rank, y=mutualinfo, color=keep)) +
    geom_point(shape=1) +
    scale_y_log10() +
    facet_grid(batch~., scales='free_y') +
    scale_color_manual(values=c('grey', 'red')) +
    theme_bw(base_size=16) +
    theme(legend.position='bottom')
p

save_plot(p, file.path(plot_dir, "est_mi"))


# stick with the initial fit
#pipeline <- fit_init

# refit with more loci, based on the mutualinfo plot
pipeline <- fitCellDistancePipeline(
    cac_filt,
    init = fit_init,
    batch = cell_meta_filt[,'treatment'],
    n_loci = 50,
    verbose=1
)

# scree plot

p <- plot(pipeline$scree)
p

save_plot(p, file.path(plot_dir, 'est_fmm_dim2'))

# plot mutualinfo/selected loci

p <- pipeline %>%
    {cbind(
        as.data.frame(.$mutualinfo),
        keep = rownames(.$mutualinfo) %in% .$keep_loci
    )} %>%
    tidyr::pivot_longer(-keep, names_to="batch", values_to="mutualinfo") %>%
    dplyr::group_by(batch) %>%
    dplyr::arrange(desc(mutualinfo)) %>%
    dplyr::mutate(rank=1:dplyr::n()) %>%
    dplyr::ungroup() %>%
    dplyr::filter(rank <= 100) %>%
    ggplot(aes(x=rank, y=mutualinfo, color=keep)) +
    geom_point(shape=1) +
    scale_y_log10() +
    facet_grid(batch~., scales='free_y') +
    scale_color_manual(values=c('grey', 'red')) +
    theme_bw(base_size=16) +
    theme(legend.position='bottom')
p

save_plot(p, file.path(plot_dir, "est_mi2"))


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
    dplyr::filter(clone %in% plt_clone) %>%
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
    dplyr::filter(clone %in% plt_clone) %>%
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
    geom_point(
        data = function(d) d %>% dplyr::filter(isTip) %>% dplyr::slice_sample(prop = 1),
        #shape=1,
        aes(color = treatment)
    ) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, "nj_treatment"), w=8, h=8)

# Heatmaps

# subset to 100 cells per group

set.seed(12345)
plt_cells <- subset_cells(plt_clone, 100)

mutinfo_srt_p14 <- names(sort(pipeline$mutualinfo[,"baseline"], decreasing = TRUE))
mutinfo_srt_baseline <- names(sort(pipeline$mutualinfo[,"p14"], decreasing = TRUE))

n_plt_loc <- 25

plt_loc <- union(mutinfo_srt_p14[1:n_plt_loc], mutinfo_srt_baseline[1:n_plt_loc])
plt_loc <- intersect(plt_loc, names(pipeline$freq_list))

library(biomaRt)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

loc2gene <- get_gene_names(plt_loc, ensembl)

#d <- tr
#d <- phytools::midpoint.root(d)
#d <- phylogram::as.dendrogram.phylo(d)

d <- hclust(dist(t(do.call(rbind, pipeline$freq_list))[plt_cells,]), method='ward.D2')

p <- heatmapLocusMatrixList(
    lapply(pipeline$freq_list[plt_loc], function(x) x[,plt_cells]),
    cell_meta_filt[,c('clone', 'treatment'),drop=F],
    gene_names = loc2gene[plt_loc],
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors,
        treatment = treatment_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_top_freqs"), w=18, h=9)

cnt_list_plt <- lapply(cac[plt_loc], as.matrix)
emp_freq_plt <- lapply(cnt_list_plt, function(x) sweep(x, 2, colSums(x), '/'))

p <- heatmapLocusMatrixList(
    lapply(emp_freq_plt, function(x) x[,plt_cells]),
    cell_meta_filt[,c('clone', 'treatment'),drop=F],
    gene_names = loc2gene[plt_loc],
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors,
        treatment = treatment_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_emp_freqs"), w=18, h=9)

log10p_cnt_list <- lapply(cnt_list_plt, function(x) log10(x+1))

p <- heatmapLocusMatrixList(
    lapply(log10p_cnt_list, function(x) x[,plt_cells]),
    cell_meta_filt[,c('clone', 'treatment'),drop=F],
    gene_names = loc2gene[plt_loc],
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors,
        treatment = treatment_colors
    ),
    colors = rev(pals::cubehelix(10))
)
p

save_plot(p, file.path(plot_dir, "heatmap_log10cnt"), w=18, h=9)

