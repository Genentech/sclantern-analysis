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

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/hct116_celldistpipeline_nucleiOnly")
dir.create(plot_dir, recursive=TRUE)

# long datatable of counts

dt_counts_long <- fread(file.path(
    RESULTS_OUTPUT_PATH,
    "nextflow_out",
    "hct116_nucleiOnly",
    "allele_read_count.tsv.gz"
))

cac <- CellAlleleCounts_from_dataframe(dt_counts_long)

# make metadata table

cell_meta <- read.csv(
    "data/hct116_demuxem_hashing_assignments.csv"
)
cell_meta %<>% dplyr::mutate(cell_id = paste0(sample, "_", barcode))
cell_meta %<>% dplyr::filter(sample == "nuclei")
cell_meta %<>% dplyr::rename(clone = assignment)

rownames(cell_meta) <- cell_meta$cell_id

clone_colors <- pals::brewer.paired(10)[c(10,2:6)]
names(clone_colors) <- c("B", "B1E3B6", "B1D4B2", "B1D4G2", "F1B9C2", "F1E10C6")

# filter cells
# TODO: Additional QC filters?

keep_cells <- intersect(colnames(cac), rownames(cell_meta))

cac_filt <- cac[, keep_cells]
cell_meta_filt <- cell_meta[keep_cells, ]

# fit initial model

fit <- fitCellDistancePipeline(
    cac_filt,
    n_loci = 50,
    verbose=1
)

# scree plot

p <- plot(fit$scree)
save_plot(p, file.path(plot_dir, 'est_fmm_dim'))

# plot mutualinfo/selected loci

fit %>%
    {data.frame(
        mutualinfo = .$mutualinfo,
        keep = names(.$mutualinfo) %in% .$keep_loci
    )} %>%
    dplyr::arrange(desc(mutualinfo)) %>%
    dplyr::mutate(rank=1:dplyr::n()) %>%
    dplyr::ungroup() %>%
    dplyr::filter(rank <= 50) %>%
    ggplot(aes(x=rank, y=mutualinfo, color=keep)) +
    geom_point() +
    scale_y_log10() +
    scale_color_manual(values=c('grey', 'red')) +
    theme_bw(base_size=16) ->
    p

save_plot(p, file.path(plot_dir, "est_mi"))

# Plot PCA

stopifnot(rownames(cell_meta_filt) == rownames(fit$cell_pca))

cbind(
    cell_meta_filt,
    `colnames<-`(fit$cell_pca, sprintf("PC%d", 1:ncol(fit$cell_pca)))
) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=PC1, y=PC2, color=clone)) +
    geom_point(shape=1) +
    scale_color_manual(values=clone_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "pca"))

# Plot UMAP

set.seed(202607080852 %% (2^31-1))

fit_umap <- uwot::umap(fit$cell_pca)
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

# neighbor joining tree

system.time(
    tr <- ape::nj(fit$dist)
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

# Heatmaps

#plt_loc <- fit$keep_loci
nloc_plt <- 30
plt_loc <- names(sort(fit$mutualinfo, decreasing=TRUE))[1:nloc_plt]

library(biomaRt)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

loc2gene <- get_gene_names(plt_loc, ensembl)

d <- hclust(dist(t(do.call(rbind, fit$freq_list))), method='ward.D2')

p <- heatmapLocusMatrixList(
    fit$freq_list[plt_loc],
    cell_meta_filt[,c('clone'),drop=F],
    gene_names = loc2gene,
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_top_freqs"), w=18, h=9)

cnt_list_plt <- lapply(cac_filt[plt_loc], as.matrix)

emp_freq_plt <- lapply(cnt_list_plt, function(x) sweep(x, 2, colSums(x), '/'))

p <- heatmapLocusMatrixList(
    emp_freq_plt,
    cell_meta_filt[,c('clone'),drop=F],
    gene_names = loc2gene,
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_emp_freqs"), w=18, h=9)

log10p_cnt_list <- lapply(cnt_list_plt, function(x) log10(x+1))

p <- heatmapLocusMatrixList(
    log10p_cnt_list,
    cell_meta_filt[,c('clone'),drop=F],
    gene_names = loc2gene,
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors
    ),
    colors = rev(pals::cubehelix(10))
)
p

save_plot(p, file.path(plot_dir, "heatmap_log10cnt"), w=18, h=9)

#saveRDS(fit, file.path(plot_dir, "fit.Rds"))

### compute ARI of ground truth with Ward clusters

d <- as.dist(sqrt(fit$dist))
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
