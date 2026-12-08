#!/bin/bash
#SBATCH --job-name=3GB1MELD
#SBATCH --error=meld.err
#SBATCH --output=meld.log
#SBATCH --mail-type=ALL
#SBATCH --mail-user=user@example.org
#SBATCH --time=7-00:00:00 
#SBATCH --nodes=5
#SBATCH --ntasks=30
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2gb
#SBATCH --ntasks-per-node=6
#SBATCH --partition=hpg-turin
#SBATCH --gpus=15
#SBATCH --account=group
#SBATCH --qos=group
date;hostname;pwd

cd $SLURM_SUBMIT_DIR

echo "Nodes                : $SLURM_JOB_NUM_NODES"
echo "MPI ranks            : $SLURM_NTASKS"
echo "CUDA_VISIBLE_DEVICES : $CUDA_VISIBLE_DEVICES"

ml purge
ml cuda/12.8.1 gcc/11.4.0 "12.2.0/openmpi"

source /opt/amber/amber.sh

srun --mpi=pmix_v5 $AMBERHOME/bin/pmemd.cuda.MPI -ng 30 -groupfile meld.groupfile
#
