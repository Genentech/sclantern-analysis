# One-time package installation script.
# Run from the repo root after sourcing setup_env.sh:
#
#   source setup_env.sh
#   Rscript install_pkgs.R

lib <- Sys.getenv("R_LIBS_USER")
if (nchar(lib) == 0) stop("R_LIBS_USER is not set. Did you `source setup_env.sh` first?")

dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))

# ── CRAN packages ────────────────────────────────────────────────────────────
cran_pkgs <- c(
    # data wrangling (not in R-bundle)
    "ggplot2", "data.table", "dplyr", "dtplyr", "tidyr", "forcats",
    # required by data.table::fread() for reading .gz inputs
    "R.utils",
    # plotting
    "ggExtra", "pals",
    # phylogenetics
    "ape",
    # sclanternR hard dependencies
    "Matrix", "circlize"
)

install.packages(cran_pkgs, lib = lib)

# ── Bioconductor packages ────────────────────────────────────────────────────
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", lib = lib)

BiocManager::install(
    c(
        "BiocParallel",
        "SummarizedExperiment",
        "S4Vectors",
        "ComplexHeatmap",
        "ggtree",
        "fastTopics"
    ),
    lib = lib,
    ask = FALSE
)

# ── sclanternR (local source) ────────────────────────────────────────────────
sclantern_path <- file.path(dirname(getwd()), "sclanternR")
if (!dir.exists(sclantern_path)) {
    stop(sprintf(
        "sclanternR not found at '%s'. Check that SCLANTERN_R_PATH is correct.",
        sclantern_path
    ))
}

devtools::install(sclantern_path, lib = lib, upgrade = "never")

message("\nAll packages installed successfully.")
message("Library location: ", lib)
