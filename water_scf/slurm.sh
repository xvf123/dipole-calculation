#!/bin/sh
#SBATCH --partition=gpu
#SBATCH --job-name=test
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
module load mkl mpi cuda pwmat

mpirun -np $SLURM_NPROCS PWmat | tee output
