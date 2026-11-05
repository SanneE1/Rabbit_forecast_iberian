#!/bin/bash
#SBATCH --job-name=RabbitBin        # Job name
#SBATCH -p generic                  # Drago partition
#SBATCH --nodes=1                   # Request one node
#SBATCH --ntasks=1                  # Run a single task
#SBATCH --mem=8G                    # Request 8 GB of memory
#SBATCH --time=06:00:00             # Set a time limit of 6 hours
#SBATCH --output=job_reports/RabbitBin_output_%j.log        # Standard output and error log (%j expands to jobID)
#SBATCH --error=job_reports/RabbitBin_error_%j.log

# Writes binary (.bin) versions of the climate input files for the rabbit model
# (see R/write_model_binary.R). The SSP245 future climate is first extracted
# from data.tar.gz if it is not there yet.

set -eo pipefail

if [ ! -d data/model_input/peninsula_CESM1-BGC_rcp45 ]; then
    echo "Extracting data/model_input/peninsula_CESM1-BGC_rcp45 from data.tar.gz"
    tar xzf data.tar.gz --wildcards 'data/model_input/peninsula_CESM1-BGC_rcp45/*'
fi

# Load modules
module load rama0.4
module load GCC/13.3.0
module load OpenMPI/5.0.3
module load UDUNITS/2.2.28
module load GDAL/3.10.0
module load PROJ/9.4.1
module load GEOS/3.12.2
module load R/4.4.2

Rscript analysis/convert_model_inputs_to_binary.R \
    data/model_input/climate_peninsula_historic \
    data/model_input/peninsula_CESM1-BGC_rcp45

echo "Done"
