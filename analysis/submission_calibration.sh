#!/bin/bash
#SBATCH --job-name=RabCal
#SBATCH -p generic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=2:30:00
#SBATCH --output=job_reports/RabbitCalibration_output_%j.log
#SBATCH --error=job_reports/RabbitCalibration_error_%j.log

KCAPACITY=$1
DENSOPT=$2
LAMBDA=$3
SIGMA=$4

# Create output directory name
OUTPUT_DIR="output_K${KCAPACITY}_D${DENSOPT}_L${LAMBDA}_S${SIGMA}"

# Create the output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"

echo "Running combination: kCapacity=$KCAPACITY, Dens_opt=$DENSOPT, Lambda=$LAMBDA and Sigma=$SIGMA"
echo "Output directory: $OUTPUT_DIR "

# Run the model with the specific parameters
./Rabbit_solo_model input_data/Parameters_rabbit_peninsula_historic.txt "$OUTPUT_DIR" "$KCAPACITY" "$DENSOPT" "$LAMBDA" "$SIGMA"

# Load modules
module load rama0.4  
module load GCC/13.3.0
module load OpenMPI/5.0.3
module load UDUNITS/2.2.28
module load GDAL/3.10.0
module load PROJ/9.4.1
module load GEOS/3.12.2
module load R/4.4.2

Rscript R/calculate_calibration_distance.R "$OUTPUT_DIR" "$KCAPACITY" "$DENSOPT" "$LAMBDA" "$SIGMA"

rm -r "$OUTPUT_DIR"

