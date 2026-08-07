conda create -n sclantern-analysis
conda activate sclantern-analysis

# dependencies for sclantern-nf
mamba install \
      python \
      r r-devtools \
      samtools minimap2 \
      vcftools bcftools tabix \
      biopython numpy pandas pysam \
      gatk4 trgt=2.0 \
      deepvariant

# additional R dependencies for installing sclanternR and running
# analysis scripts
mamba install \
      bioconductor-biocparallel \
      bioconductor-complexheatmap \
      bioconductor-summarizedexperiment \
      bioconductor-s4vectors

source bin/paths.sh
Rscript -e "devtools::install('$SCLANTERN_R_PATH', upgrade=FALSE)"

Rscript -e "devtools::install_github('jackkamm/phylobuid@fix_nondeterminism')"
