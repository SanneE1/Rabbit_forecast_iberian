#!/bin/bash
#SBATCH --job-name=format_nc        # Job name
#SBATCH -p generic
#SBATCH --nodes=1                   # Request one node
#SBATCH --ntasks=1                  # Run a single task
#SBATCH --time=1-12:00
#SBATCH --mem=60G                   # Request ... GB of memory
#SBATCH --output=job_reports/format_output_%j.log        # Standard output and error log (%j expands to jobID)
#SBATCH --error=job_reports/format_error_%j.log

# Load modules
module load rama0.4  
module load GCC/12.2.0  
module load OpenMPI/4.1.4
module load R/4.2.2

# input variables
DOWN_DIR=$1
YEAR_MIN=$2
YEAR_MAX=$3
SPAT_OPTION=$4

# Run wget download line
Rscript R/Format_climate_data_for_rabbit_slurm_batch.R $DOWN_DIR $YEAR_MIN $YEAR_MAX $SPAT_OPTION
