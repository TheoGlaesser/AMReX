#!/usr/bin/zsh 

### Job Parameters 
#SBATCH --nodes=1             # Ask for 8 MPI tasks
#SBATCH --ntasks-per-node=2
#SBATCH --time=00:30:00         # Run time of 15 minutes
#SBATCH --job-name=amrex_mpm  # Sets the job name
#SBATCH --output=stdout.txt     # redirects stdout and stderr to stdout.txt

### Program Code
srun ./main3d.gnu.MPI.ex ./input