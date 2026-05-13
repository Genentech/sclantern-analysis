

Prerequisites:
* Nextflow
* Conda, configured to install from conda-forge and bioconda repos
* Slurm, needed to run the nextflow jobs

After satisfying the prerequisites, do the following:

0. Create `paths.sh` by copying `paths.sh.template` and editing it:
   ```
   cp -i paths.sh.template paths.sh
   nano paths.sh # or some other text editor
   ```
1. Setup/install sclantern-nf and sclanternR
2. Run each of the numbered scripts in turn.
