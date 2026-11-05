#!/bin/bash
#SBATCH --job-name=RabMod      # Job name
#SBATCH -p memory                  # Drago partition
#SBATCH --nodes=1                   # Request one node
#SBATCH --ntasks=1                  # Run a single task
#SBATCH --mem=60G                    # Request 8 GB of memory
#SBATCH --time=24:00:00
#SBATCH --array=1-100
#SBATCH --output=job_reports/Rabbit_output_%j.log        # Standard output and error log (%j expands to jobID)
#SBATCH --error=job_reports/Rabbit_error_%j.log


SETTINGS_FILE=$1
OUTPUT_DIR=$2

# Read the line corresponding to this array task
PARAMS=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SETTINGS_FILE")
PARAMS=$(echo "$PARAMS" | tr -d '\r')

# Debug: print the raw line (remove after testing)
echo "Raw PARAMS: '$PARAMS'"

# Parse the 8 columns from the line using awk (more robust than read)
DENSOPT=$(echo "$PARAMS" | awk '{print $1}')
LAMBDA=$(echo "$PARAMS" | awk '{print $2}')
SIGMA=$(echo "$PARAMS" | awk '{print $3}')

# Task-level seed, unique per job and array task
if [ -z "${SLURM_JOB_ID:-}" ]; then
    SLURM_JOB_ID=$RANDOM
fi
SEED=$(( (SLURM_JOB_ID * 1000003 + SLURM_ARRAY_TASK_ID) % 2147483647 ))

# Create output directory name
FULL_OUTPUT="${OUTPUT_DIR}/output_${SLURM_ARRAY_TASK_ID}"

echo "Running combination: Dens_opt=$DENSOPT, Lambda=$LAMBDA and Sigma=$SIGMA"
echo "Output directory: $OUTPUT_DIR"

# Load modules
module load rama0.4  
module load GCC/13.3.0
module load OpenMPI/5.0.3
module load UDUNITS/2.2.28
module load GDAL/3.10.0
module load PROJ/9.4.1
module load GEOS/3.12.2
module load R/4.4.2

for REP in {1..5}; do
    echo "Starting replicate $REP"
    OUTPUT_DIR_REP="${FULL_OUTPUT}_rep${REP}"
    mkdir -p "$OUTPUT_DIR_REP"
    # Unique random seed for this run (task-level SEED + replicate number)
    RUN_SEED=$(( (SEED * 1000 + REP) % 2147483646 + 1 ))
    echo "Random seed for replicate $REP: $RUN_SEED"

    # Run model
    ./Rabbit_solo_model "$OUTPUT_DIR_REP" "2005" "2024" \
    "data/model_input/Rabbit_demography_values.txt" \
    "data/model_input/maps/Rabbit_HabitatMap_NCsuitability_calibration.bin" \
    "0" "data/model_input/climate_calibration_historic/" \
    "0" "0" "0" "1" "0" \
   "$DENSOPT" "$LAMBDA" "$SIGMA" "$RUN_SEED"
    
    Rscript R/calculate_calibration_distance.R "$OUTPUT_DIR_REP" "$DENSOPT" "$LAMBDA" "$SIGMA" "$REP"
    
    #rm -r "$OUTPUT_DIR_REP"

done

#rm -r "$OUTPUT_DIR"

