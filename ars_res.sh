#!/bin/bash
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=192
#SBATCH --time=24:00:00
#SBATCH --job-name=ars_res
#SBATCH --output=/scratch/aripoll/athena_out/outputs/ars_res.out
#SBATCH --mail-user=arispollak@gmail.com
#SBATCH --mail-type=BEGIN,END,FAIL

cd /scratch/aripoll/athena

module purge
module load intel/2023.2.1
module load openmpi/4.1.5
module load hdf5-mpi/1.14.2


python configure.py  --prob=jet_blast --coord=cylindrical -hdf5 -mpi --hdf5_path="$SCRATCH" -s --flux=hlle --nscalars=1
make clean
make -j 192

cd /scratch/aripoll/athena_out/outputs 

# Resolution study of jb_exph (2400x1200, E/mc^2 = 5.006e-3), which is the top resolution.
# Ranks = meshblocks (100x75 each); Athena++ aborts if ranks > blocks. Largest first.
for res in 1800:216 1200:96 900:54 600:24; do
    n=${res%%:*}; np=${res##*:}
    echo "===== jb_exph_res$n on $np ranks, $(date) ====="
    cp /scratch/aripoll/athena/inputs/mhd/athinput.jet_blast_res$n .
    mpiexec -n $np /scratch/aripoll/athena/bin/athena -i athinput.jet_blast_res$n
done
