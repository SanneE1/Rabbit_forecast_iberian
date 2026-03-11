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
COL1=$(echo "$PARAMS" | awk '{print $1}')
COL2=$(echo "$PARAMS" | awk '{print $2}')
COL3=$(echo "$PARAMS" | awk '{print $3}')
COL4=$(echo "$PARAMS" | awk '{print $4}')
COL5=$(echo "$PARAMS" | awk '{print $5}')
COL6=$(echo "$PARAMS" | awk '{print $6}')
COL7=$(echo "$PARAMS" | awk '{print $7}')
COL8=$(echo "$PARAMS" | awk '{print $8}')

# Assign to the original variable names
# Arguments: KTrees KShrubs Kgrass KCrops KIrrCrops DENSOPT LAMBDA SIGMA
K1=$COL1  # KTrees
K2=$COL2  # KShrubs
K3=$COL3  # Kgrass
K4=0
K5=0
K6=$COL4 # KCrops
K7=$COL5 # KIrrCrops
K8=0
K9=0
DENSOPT=$COL6
LAMBDA=$COL7
SIGMA=$COL8

# Read the mapfile path from line 5 of Parameters_historic_calibration.txt
MAPFILE=$(sed -n '8p' $PARAM_FILE | awk '{print $2}')
MAPDIR=$(sed -n '10p' $PARAM_FILE | awk '{print $2}')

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
tail -n +2 "$MAPFILE" | awk -v k1="$K1" -v k2="$K2" -v k3="$K3" -v k4="$K4" \
    -v k5="$K5" -v k6="$K6" -v k7="$K7" -v k8="$K8" \
    -v k9="$K9" '{
    for(i=1; i<=NF; i++) {
        if($i == 1) printf "%s", k1
        else if($i == 2) printf "%s", k2
        else if($i == 3) printf "%s", k3
        else if($i == 4) printf "%s", k4
        else if($i == 5) printf "%s", k5
        else if($i == 6) printf "%s", k6
        else if($i == 7) printf "%s", k7
        else if($i == 8) printf "%s", k8
        else if($i == 9) printf "%s", k9
        else printf "%s", $i
        if(i < NF) printf " "
    }
    printf "\n"
}' >> "$MODIFIED_MAPFILE"


# Do the same for the files in the landcover change directory if given
if [ "$MAPDIR" != "0" ]; then
    # Create the output MAPDIR directory
    echo "modify land use change folder to carrying capacity folder"
    mkdir -p "${FULL_OUTPUT}/HABITATDIR"

    # Process each file in HABITATDIR
    for file in "$MAPDIR"/*; do
        [ -f "$file" ] || continue  # Skip if not a file
        
        filename=$(basename "$file")
        output_file="${FULL_OUTPUT}/HABITATDIR/${filename}"
        
        # Read the first line (dimensions) from the original file
        head -n 1 "$file" > "$output_file"
        
        # Replace categories 1-16 with their respective carrying capacities
        tail -n +2 "$file" | awk -v k1="$K1" -v k2="$K2" -v k3="$K3" -v k4="$K4" \
            -v k5="$K5" -v k6="$K6" -v k7="$K7" -v k8="$K8" \
            -v k9="$K9" '{
            for(i=1; i<=NF; i++) {
                if($i == 1) printf "%s", k1
                else if($i == 2) printf "%s", k2
                else if($i == 3) printf "%s", k3
                else if($i == 4) printf "%s", k4
                else if($i == 5) printf "%s", k5
                else if($i == 6) printf "%s", k6
                else if($i == 7) printf "%s", k7
                else if($i == 8) printf "%s", k8
                else if($i == 9) printf "%s", k9
                else printf "%s", $i
                if(i < NF) printf " "
            }
            printf "\n"
        }' >> "$output_file"
    done
    
    MAPDIR="${FULL_OUTPUT}/HABITATDIR"
fi

echo "Running combination: K=${K1}_${K2}_${K3}_${K6}_${K7}, Dens_opt=$DENSOPT, Lambda=$LAMBDA and Sigma=$SIGMA"
echo "Output directory: $OUTPUT_DIR"
echo "Sub folder: $FULL_OUTPUT"
echo "Modified mapfile saved to: $MODIFIED_MAPFILE"
echo "Map directory for land change: $MAPDIR"

for REP in {1..30}; do
    echo "Starting replicate $REP"
    OUTPUT_DIR_REP="${FULL_OUTPUT}_rep${REP}"
    mkdir -p "$OUTPUT_DIR_REP"
    # Run model
    ./Rabbit_solo_model "$PARAM_FILE" "$OUTPUT_DIR_REP" "$DENSOPT" "$LAMBDA" "$SIGMA" "$MODIFIED_MAPFILE" "$MAPDIR"
done
