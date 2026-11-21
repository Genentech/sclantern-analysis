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

# read long datatable of counts

sample_names <- c(
    "baseline",
    "p14"
)

dt_counts_long <- lapply(
    sample_names,
    function(s) fread(file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "tracerseq",
        sprintf("combined.%s.allele_read_count.tsv", s)
    ))
)

dt_counts_long %<>% rbindlist()

# create CAC

cac <- CellAlleleCounts_from_dataframe(dt_counts_long)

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

# filter cells with missing clone label
keep_cells <- intersect(colnames(cac), rownames(cell_meta))

# TODO: Additional QC filters here?

cac_filt <- cac[, keep_cells]
cell_meta_filt <- cell_meta[keep_cells, ]
