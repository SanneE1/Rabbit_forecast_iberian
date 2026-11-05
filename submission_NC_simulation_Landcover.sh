#!/bin/bash
#SBATCH --job-name=RabMod      # Job name
#SBATCH -p memory                  # Drago partition
#SBATCH --nodes=1                   # Request one node
#SBATCH --ntasks=1                  # Run a single task
#SBATCH --mem=100G                    # Request 8 GB of memory
#SBATCH --time=2-12             # Set a time limit of 5 hours
#SBATCH --array=1-30
#SBATCH --output=job_reports/Rabbit_output_%j.log        # Standard output and error log (%j expands to jobID)
#SBATCH --error=job_reports/Rabbit_error_%j.log

SETTINGS_FILE=${1:-"results/calibration_param_values.txt"}
OUTPUT_DIR=${2:-"NC_simulation_landcover/"}

if [ -z "${SLURM_JOB_ID:-}" ]; then
    SLURM_JOB_ID=$RANDOM
fi
if [ -z "${SLURM_ARRAY_TASK_ID:-}" ]; then
    SLURM_ARRAY_TASK_ID=1
fi

SEED=$(( (SLURM_JOB_ID * 1000003 + SLURM_ARRAY_TASK_ID) % 2147483647 ))

RANDOM_LINE=$(awk -v seed="$SEED" '
BEGIN { srand(seed); n=0; }
{ n++; line[n]=$0; }
END {
    if (n == 0) { print 0; exit 1; }
    idx = int(rand() * n) + 1;
    print idx;
}' "$SETTINGS_FILE")

if [ "$RANDOM_LINE" -eq 0 ]; then
    echo "Failed to draw a random combination from $SETTINGS_FILE" >&2
    exit 1
fi

PARAMS=$(sed -n "${RANDOM_LINE}p" "$SETTINGS_FILE" | tr -d '\r')

DENSOPT=$(echo "$PARAMS" | awk '{print $1}')
LAMBDA=$(echo "$PARAMS" | awk '{print $2}')
SIGMA=$(echo "$PARAMS" | awk '{print $3}')

FULL_OUTPUT="${OUTPUT_DIR}/random_line${RANDOM_LINE}_seed${SEED}"

echo "Randomly selected line $RANDOM_LINE for task $SLURM_ARRAY_TASK_ID"
echo "Running combination: Dens_opt=$DENSOPT, Lambda=$LAMBDA and Sigma=$SIGMA"
echo "Output directory: $FULL_OUTPUT"

# Load modules
module load rama0.4
module load GCC/13.3.0
module load OpenMPI/5.0.3
module load UDUNITS/2.2.28
module load GDAL/3.10.0
module load PROJ/9.4.1
module load GEOS/3.12.2
module load R/4.4.2

mkdir -p "$FULL_OUTPUT"

for REP in {1..30}; do
    echo "Starting replicate $REP"
    OUTPUT_DIR_REP="${FULL_OUTPUT}_rep${REP}"
    mkdir -p "$OUTPUT_DIR_REP"

    # Unique random seed for this run (task-level SEED + replicate number)
    RUN_SEED=$(( (SEED * 1000 + REP) % 2147483646 + 1 ))
    echo "Random seed for replicate $REP: $RUN_SEED"

    # Run model
    ./Rabbit_solo_model "$OUTPUT_DIR_REP" "2020" "2100" \
    "data/model_input/Rabbit_demography_values.txt" \
    "data/model_input/maps/Rabbit_HabitatMap_NCsuitability.bin" \
    "data/model_input/maps/NC_suitability_SSP585/" \
    "data/model_input/peninsula_CESM1-BGC1_rcp45/" \
    "1" "0" "0" "0" "0" \
    "$DENSOPT" "$LAMBDA" "$SIGMA" "$RUN_SEED"

done
