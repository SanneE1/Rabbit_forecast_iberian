#!/bin/bash
#SBATCH --job-name=RabMod      # Job name
#SBATCH -p memory                  # Drago partition
#SBATCH --nodes=1                   # Request one node
#SBATCH --ntasks=1                  # Run a single task
#SBATCH --mem=100G                    # Request 8 GB of memory
#SBATCH --time=6-23
#SBATCH --output=job_reports/Rabbit_output_%j.log        # Standard output and error log (%j expands to jobID)
#SBATCH --error=job_reports/Rabbit_error_%j.log


SETTINGS_FILE=$1
PARAM_FILE=$2
OUTPUT_DIR=$3

# Read the line corresponding to this array task
PARAMS=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SETTINGS_FILE")
PARAMS=$(echo "$PARAMS" | tr -d '\r')

# Debug: print the raw line (remove after testing)
echo "Raw PARAMS: '$PARAMS'"

# Parse the 8 columns from the line using awk (more robust than read)
K1=$(echo "$PARAMS" | awk '{print $1}')
K2=$(echo "$PARAMS" | awk '{print $2}')
DENSOPT=$(echo "$PARAMS" | awk '{print $6}')
LAMBDA=$(echo "$PARAMS" | awk '{print $7}')
SIGMA=$(echo "$PARAMS" | awk '{print $8}')

echo "K1 = '$K1'"
echo "K2 = '$K2'"

# Read the mapfile path from line 5 of Parameters_historic_calibration.txt
MAPFILE=$(sed -n '7p' $PARAM_FILE | awk '{print $2}')

echo "Mapfile to be changed: $MAPFILE"
echo "Map directory to be changed: $MAPDIR"

# Create output directory name
FULL_OUTPUT="${OUTPUT_DIR}/output_${SLURM_ARRAY_TASK_ID}"

# Create the output directory if it doesn't exist
mkdir -p "$FULL_OUTPUT"

# Create the modified mapfile in the output directory
MODIFIED_MAPFILE="${FULL_OUTPUT}/carrying_capacity_map.txt"

# Read the first line (dimensions) from the original mapfile
head -n 1 "$MAPFILE" > "$MODIFIED_MAPFILE"

# Replace categories 1-16 with their respective carrying capacities
tail -n +2 "$MAPFILE" | awk -v k1="$K1" -v k2="$K2" '{
    for(i=1; i<=NF; i++) {
        if($i == 1) printf "%s", k1
        else if($i == 2) printf "%s", k2
        else printf "%s", $i
        if(i < NF) printf " "
    }
    printf "\n"
}' >> "$MODIFIED_MAPFILE"


echo "Running combination: K=$K1 & $K2, Dens_opt=$DENSOPT, Lambda=$LAMBDA and Sigma=$SIGMA"
echo "Output directory: $OUTPUT_DIR"
echo "Sub folder: $FULL_OUTPUT"
echo "Modified mapfile saved to: $MODIFIED_MAPFILE"
echo "Map directory for land change: $MAPDIR"

for REP in {1..30}; do
    echo "Starting replicate $REP"
    OUTPUT_DIR_REP="${FULL_OUTPUT}_rep${REP}"
    mkdir -p "$OUTPUT_DIR_REP"
    # Run model
    ./Rabbit_solo_model "$PARAM_FILE" "$OUTPUT_DIR_REP" "$DENSOPT" "$LAMBDA" "$SIGMA" "$MODIFIED_MAPFILE"
done
