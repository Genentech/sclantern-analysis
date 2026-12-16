
This repo contains the analysis scripts to produce figures for our [preprint](https://www.biorxiv.org/content/10.64898/2026.08.25.747112v1).

Prerequisites:
* Nextflow
* Conda, configured to install from conda-forge and bioconda repos
* Slurm, needed to run the nextflow jobs
* [sclantern-nf](https://github.com/Genentech/sclantern-nf). Bioinformatics
  pipeline implemented in Nextflow for our method.
* [sclanternR](https://github.com/Genentech/sclanternR). R analysis
  pipeline for our method.

After satisfying the prerequisites, do the following:

0. Create `bin/paths.sh` by copying `bin/paths.sh.template` and editing it:
   ```
   cp -i bin/paths.sh.template bin/paths.sh
   nano bin/paths.sh # or some other text editor
   ```
1. Setup sclantern-nf, sclanternR, and other dependencies by running
   the install script `setup_env.sh`
2. In each analysis subfolder (`analysis_hap1`, `analysis_hct116`, `analysis_tracerseq`),
   run each of the numbered scripts in turn.
