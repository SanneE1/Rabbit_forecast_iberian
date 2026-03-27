#!/bin/bash
#SBATCH --job-name=KrigR_hist
#SBATCH -p memory
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=150G
#SBATCH --time=6-00:00
#SBATCH --output=job_reports/KrigR_%j.log
#SBATCH --error=job_reports/KrigR_%j.log

# Load modules
module load rama0.4  
module load GCC/13.3.0
module load OpenMPI/5.0.3
module load UDUNITS/2.2.28
module load GDAL/3.10.0
module load PROJ/9.4.1
module load GEOS/3.12.2
module load R/4.4.2


Rscript R/KrigR_historical_climate_data.R
