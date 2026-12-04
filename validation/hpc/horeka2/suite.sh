#!/bin/bash
# One validation-suite job on HoreKa 2 (OpenFOAM v2506 module), clone $PROJECT/cutCellIBM_sa.
# usage:  sbatch -J <name> --ntasks=<N> -t <HH:MM:SS> suite.sh <suite.py run arguments>
#   e.g.  sbatch -J V5 --ntasks=64 -t 10:00:00 suite.sh V5
#         sbatch -J V18 --ntasks=192 -t 24:00:00 suite.sh V18 --tier2
# --jobs = ntasks (the suite runs as many cases at a time as the cores allow). Every run fits on
# one node (192 cores): the suite starts each run with a plain "mpirun -np n".
#SBATCH -p cpu -N 1 --cpus-per-task=1 --mem-per-cpu=3gb --export=NONE -o %x-%j.out
module purge
module load OpenFOAM/v2506-foss-2025b
export IBM_SUITE_FOAM="source $FOAM_BASH > /dev/null 2>&1"
export IBM_SUITE_RUNS=/hfs2/work/workspace/scratch/ka_xt8786-ibm/suite_hk2
# several concurrent mpiruns: no core binding, or every mpirun binds to the same first cores
export OMPI_MCA_hwloc_base_binding_policy=none
export PRTE_MCA_hwloc_default_binding_policy=none
cd /hfs2/data/project/hk-project-p0024333/ka_xt8786/cutCellIBM_sa/validation/suite || exit 1
echo "args $* ntasks $SLURM_NTASKS host $(hostname) start $(date -Is) head $(git log --oneline -1 | cut -c1-80)"
python3 -u suite.py run "$@" --jobs $SLURM_NTASKS
echo "end $(date -Is)"
