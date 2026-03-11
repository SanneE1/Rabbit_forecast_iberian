#!/bin/bash
#SBATCH --job-name=CalSum

#SBATCH -p generic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=60G
#SBATCH --time=5:30:00
#SBATCH --output=job_reports/Rabbit_combine_calibration_%j.log
#SBATCH --error=job_reports/Rabbit_combine_calibration_%j.log

# Load modules
module load rama0.4  
module load GCC/13.3.0
module load R/4.4.2


Rscript R/Compare_calibration_results.R
