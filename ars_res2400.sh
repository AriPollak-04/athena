#!/bin/bash
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=192
#SBATCH --time=24:00:00
#SBATCH --job-name=ars_res2400
#SBATCH --output=/scratch/aripoll/athena_out/outputs/ars_res2400.out
#SBATCH --mail-user=arispollak@gmail.com
#SBATCH --mail-type=BEGIN,END,FAIL

cd /scratch/aripoll/athena

module purge
module load intel/2023.2.1
module load openmpi/4.1.5
module load hdf5-mpi/1.14.2


# No rebuild: make clean here would delete bin/athena under ars_res.sh if both run at once.
# Same configure as ars_res.sh, so its binary is the right one.
[ -x bin/athena ] || { echo "bin/athena missing: build it first (see ars_res.sh)"; exit 1; }

cd /scratch/aripoll/athena_out/outputs 

# Rerun of jb_exph (2400x1200, E/mc^2 = 5.006e-3) as the top point of the resolution study.
# Separate from ars_res.sh so the two jobs run in parallel and neither risks the 24 h limit.
cp /scratch/aripoll/athena/inputs/mhd/athinput.jet_blast_res2400 .
mpiexec -n 384 /scratch/aripoll/athena/bin/athena -i athinput.jet_blast_res2400
