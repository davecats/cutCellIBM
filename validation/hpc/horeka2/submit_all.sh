#!/bin/bash
# Submit the validation-suite jobs of the HoreKa 2 rerun (doc/hk2RerunPlan.md), after the build and
# the gates have passed. Run from the job directory that holds suite.sh ($PROJECT/ibmjobs_sa).
# Time limits allow for the transient pressure solves of finding 44 (3.9x per step in V18 wf).
cd "$(dirname "$0")" || exit 1
sub() { # name ntasks time args...
  # a task takes a whole core = 2 CPUs (SMT on, --threads-per-core=1): --mem-per-cpu counts twice per
  # task, so 3gb is 6 GB per task; above 80 tasks 1900M (192 tasks: 730 of the node's 747 GB)
  local n=$1 nt=$2 t=$3 mem=3gb; shift 3
  [ "$nt" -gt 80 ] && mem=1900M
  echo "$n $(sbatch --parsable -J "$n" --ntasks="$nt" --mem-per-cpu=$mem -t "$t" suite.sh "$@")"
}
sub t1   48  1-00:00:00 V1 V2 V3 V4
sub V5   64  2-00:00:00 V5
sub V12  64  3-00:00:00 V12
sub V13  32  2-00:00:00 V13
sub V7   16  12:00:00   V7 --tier2
sub V15  24  1-00:00:00 V15 --tier2
sub V16  72  2-00:00:00 V16
sub V6   128 3-00:00:00 V6
sub V6G  128 3-00:00:00 V6G
sub V10  192 3-00:00:00 V10
sub V11  64  12:00:00   V11
sub V14  192 3-00:00:00 V14
sub V17  80  2-00:00:00 V17
sub V18  192 2-00:00:00 V18 --tier2
