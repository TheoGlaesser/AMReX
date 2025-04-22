#!/usr/local_rwth/bin/zsh

#### MPI ranks
#SBATCH --ntasks=24
### threads per task=MPI rank
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=1024M
#SBATCH --time=0-00:30:00
#SBATCH --job-name=PIC
#SBATCH --output=output.%J.txt

module purge
module load foss

$MPIEXEC $FLAGS_MPI_BATCH ./main2d.gnu.TPROF.MPI.ex inputs
