#!/bin/bash
# Build the clone $PROJECT/cutCellIBM_sa against the OpenFOAM v2506 module (about 5 min).
# usage:  sbatch build.sh
#SBATCH -p dev-cpu -t 00:50:00 -N 1 --ntasks=1 --cpus-per-task=32 --mem=64gb --export=NONE -J ibmbuild -o build-%j.out
module purge
module load OpenFOAM/v2506-foss-2025b
source $FOAM_BASH > /dev/null 2>&1
cd /hfs2/data/project/hk-project-p0024333/ka_xt8786/cutCellIBM_sa || exit 1
unset CUTCELL_IBM_DIR FOAM_USER_APPBIN FOAM_USER_LIBBIN
source etc/bashrc
echo "WM_OPTIONS $WM_OPTIONS  compiler $($WM_CXX --version | head -n 1)  mpi $(which mpirun)  host $(hostname)  head $(git log --oneline -1 | cut -c1-80)"
./Allwmake -j 32 > log.Allwmake 2>&1; echo "Allwmake exit $?"
grep -iE " error|Error " log.Allwmake | head -20
ls -la platforms/*/bin platforms/*/lib
