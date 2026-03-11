#!/bin/bash
#SBATCH --job-name=RabMod      # Job name
#SBATCH -p memory                  # Drago partition
#SBATCH --nodes=1                   # Request one node
#SBATCH --ntasks=1                  # Run a single task
#SBATCH --mem=100G                    # Request 8 GB of memory
#SBATCH --time=6-23
#SBATCH --array=1-18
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
DENSOPT=$(echo "$PARAMS" | awk '{print $1}')
LAMBDA=$(echo "$PARAMS" | awk '{print $2}')
SIGMA=$(echo "$PARAMS" | awk '{print $3}')

# Read the mapfile path from line 5 of Parameter file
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

# Replace categories 0-3 with their respective carrying capacities
K1=0
K2=5
K3=15

tail -n +2 "$MAPFILE" | awk -v k1="$K1" -v k2="$K2" -v k3="$K3" '{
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


echo "Running combination: Dens_opt=$DENSOPT, Lambda=$LAMBDA and Sigma=$SIGMA"
echo "Output directory: $OUTPUT_DIR"
echo "Sub folder: $FULL_OUTPUT"
echo "Modified mapfile saved to: $MODIFIED_MAPFILE"
echo "Map directory for land change: $MAPDIR"

# Load modules
module load rama0.4  
module load GCC/13.3.0
module load OpenMPI/5.0.3
module load UDUNITS/2.2.28
module load GDAL/3.10.0
module load PROJ/9.4.1
module load GEOS/3.12.2
module load R/4.4.2

for REP in {1..30}; do
    echo "Starting replicate $REP"
    OUTPUT_DIR_REP="${FULL_OUTPUT}_rep${REP}"
    mkdir -p "$OUTPUT_DIR_REP"
    # Run model
    ./Rabbit_solo_model "$PARAM_FILE" "$OUTPUT_DIR_REP" "$DENSOPT" "$LAMBDA" "$SIGMA" "$MODIFIED_MAPFILE" 
    
    Rscript R/calculate_calibration_distance.R "$OUTPUT_DIR_REP" "$K1" "$K2" "$K3" "0" "0" "$DENSOPT" "$LAMBDA" "$SIGMA" "$REP"
    
    #rm -r "$OUTPUT_DIR_REP"

done

#rm -r "$OUTPUT_DIR"

