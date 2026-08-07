

Prerequisites:
* Nextflow
* Conda, configured to install from conda-forge and bioconda repos
* Slurm, needed to run the nextflow jobs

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
