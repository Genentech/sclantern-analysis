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

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/hap1_celldistpipeline")
dir.create(plot_dir, recursive=TRUE)

# long datatable of counts

dt_counts_long <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "hap1/allele_read_count.tsv.gz"
    )
)

cac <- CellAlleleCounts_from_dataframe(dt_counts_long)

# make metadata table

cell_names <- colnames(cac)

cell_meta <- stringr::str_match(
    cell_names,
    "merged_(.*)_(.*)"
)

colnames(cell_meta) <- c("cell_id", "clone", "cell_barcode")
cell_meta %<>% as.data.frame()
rownames(cell_meta) <- cell_meta$cell_id

clone_colors <- pals::brewer.paired(12)[c(7,5,6,1,2)]
names(clone_colors) <- sort(unique(cell_meta$clone))

# fit model

fit <- fitCellDistancePipeline(
    cac,
    n_loci = 50,
    verbose=1
)

# scree plot

p <- plot(fit$scree)
save_plot(p, file.path(plot_dir, 'est_fmm_dim'))

# plot mutualinfo/selected loci

p <- data.frame(
    mutualinfo = fit$mutualinfo,
    locus = names(fit$mutualinfo)
) %>%
    dplyr::mutate(keep = locus %in% fit$keep_loci) %>%
    dplyr::arrange(desc(mutualinfo)) %>%
    dplyr::mutate(rank=1:dplyr::n()) %>%
    dplyr::filter(rank <= 100) %>%
    ggplot(aes(x=rank, y=mutualinfo, color=keep)) +
    geom_point() +
    scale_y_log10() +
    scale_color_manual(values=c('grey', 'red')) +
    theme_bw(base_size=16) +
    theme(legend.position='bottom')
p

save_plot(p, file.path(plot_dir, "est_mi"))

# Add cluster labels

cell_meta$init_clust <- sprintf("k%02d", apply(fit$init_fmm@L, 1, which.max))

init_clust_levels <- sort(unique(cell_meta$init_clust))
init_clust_colors <- setNames(pals::alphabet(length(init_clust_levels)),
                              init_clust_levels)

cell_meta$cluster <- sprintf("k%02d", apply(fit$cluster_loadings, 1, which.max))

# For plotting, an ordering of cells by cluster, with clusters ordered by hclust

clust_Fmat <- t(fit$final_fmm@Fmat)
rownames(clust_Fmat) <- sprintf("k%02d", 1:nrow(clust_Fmat))
cluster_clust <- hclust(dist(clust_Fmat), method='ward.D2')

set.seed(12345)
o <- order(factor(cell_meta$cluster,
                  levels=cluster_clust$labels[cluster_clust$order]),
           sample(1:nrow(cell_meta)))

# PCA

stopifnot(rownames(cell_meta) == rownames(fit$cell_pca))

cbind(
    cell_meta,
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

# UMAP

set.seed(202607091120 %% (2^31-1))

fit_umap <- uwot::umap(fit$cell_pca)
colnames(fit_umap) <- sprintf("UMAP%d", 1:2)

cbind(
    cell_meta,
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
    cell_meta +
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

#nloc_plt <- n_cutoff_manual
nloc_plt <- 30
plt_loc <- names(sort(fit$mutualinfo, decreasing=TRUE))[1:nloc_plt]

library(biomaRt)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

loc2gene <- get_gene_names(plt_loc, ensembl)

p <- heatmapLocusMatrixList(
    lapply(fit$freq_list[plt_loc], function(x) x[,o]),
    cell_meta[,c('cluster', 'clone'),drop=F],
    gene_names = loc2gene,
    #cluster_rows = d,
    cluster_rows = FALSE,
    cell_meta_colors=list(
        clone=clone_colors,
        cluster=init_clust_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_top_freqs"), w=18, h=9)

cnt_list_plt <- lapply(cac[plt_loc], as.matrix)

emp_freq_plt <- lapply(cnt_list_plt, function(x) sweep(x, 2, colSums(x), '/'))

p <- heatmapLocusMatrixList(
    lapply(emp_freq_plt, function(x) x[,o]),
    cell_meta[,c('cluster', 'clone'),drop=F],
    #cell_meta[,c('clone'),drop=F],
    gene_names = loc2gene,
    #cluster_rows = d,
    cluster_rows = FALSE,
    cell_meta_colors=list(
        clone=clone_colors,
        cluster=init_clust_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_emp_freqs"), w=18, h=9)

log10p_cnt_list <- lapply(cnt_list_plt, function(x) log10(x+1))

p <- heatmapLocusMatrixList(
    lapply(log10p_cnt_list, function(x) x[,o]),
    cell_meta[,c('cluster', 'clone'),drop=F],
    #cell_meta[,c('clone'),drop=F],
    #color_title = "log10(cnt+1)",
    gene_names = loc2gene,
    #cluster_rows = d,
    cluster_rows = FALSE,
    cell_meta_colors=list(
        clone=clone_colors,
        cluster=init_clust_colors
    ),
    #colors = pals::coolwarm(10),
    colors = rev(pals::cubehelix(10))
)
p

save_plot(p, file.path(plot_dir, "heatmap_log10cnt"), w=18, h=9)

#saveRDS(fit, file.path(plot_dir, "fit.Rds"))

### compute ARI of ground truth with Ward clusters

d <- as.dist(sqrt(fit$dist))
d <- hclust(d, method='ward.D2')
cl <- cutree(d, 5)
ari <- mclust::adjustedRandIndex(cell_meta$clone, cl)

writeLines(as.character(ari), file.path(plot_dir, "ward_ari.txt"))

cbind(
    cell_meta,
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
