#!/bin/bash
#SBATCH --job-name=RabCal
#SBATCH -p generic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=2-12
#SBATCH --array=1-648%75
#SBATCH --output=job_reports/RabbitCalibration_output_%A_%a.log
#SBATCH --error=job_reports/RabbitCalibration_error_%A_%a.log

# Single argument: path to the parameter file
PARAM_FILE=$1

# Read the line corresponding to this array task
PARAMS=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$PARAM_FILE")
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
MAPFILE=$(sed -n '7p' data/model_input/Parameters_historic_calibration.txt | awk '{print $2}')

# Create output directory name
OUTPUT_DIR="output_${K1}_${K2}_${K3}_${K6}_${K7}_${DENSOPT}_${LAMBDA}_${SIGMA}"

# Create the output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"

# Create the modified mapfile in the output directory
MODIFIED_MAPFILE="${OUTPUT_DIR}/carrying_capacity_map.txt"

# Read the first line (dimensions) from the original mapfile
head -n 1 "$MAPFILE" > "$MODIFIED_MAPFILE"

# Replace categories 1-9 with their respective carrying capacities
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

# Load modules
module load rama0.4  
module load GCC/13.3.0
module load OpenMPI/5.0.3
module load UDUNITS/2.2.28
module load GDAL/3.10.0
module load PROJ/9.4.1
module load GEOS/3.12.2
module load R/4.4.2

echo "Running combination: K=${K1}_${K2}_${K3}_${K6}_${K7}, Dens_opt=$DENSOPT, Lambda=$LAMBDA and Sigma=$SIGMA"
echo "Output directory: $OUTPUT_DIR"
echo "Modified mapfile saved to: $MODIFIED_MAPFILE"

for REP in {1..50}; do
    echo "Starting replicate $REP"
    OUTPUT_DIR_REP="${OUTPUT_DIR}_${REP}"
    mkdir -p "$OUTPUT_DIR_REP"
    # Run the model with the specific parameters, passing the modified mapfile as trailing argument
    ./Rabbit_solo_model data/model_input/Parameters_historic_calibration.txt "$OUTPUT_DIR_REP" "$DENSOPT" "$LAMBDA" "$SIGMA" "$MODIFIED_MAPFILE"

    Rscript R/calculate_calibration_distance.R "$OUTPUT_DIR_REP" "$K1" "$K2" "$K3" "$K6" "$K7" "$DENSOPT" "$LAMBDA" "$SIGMA" "$REP"
    rm -r "$OUTPUT_DIR_REP"
done

rm -r "$OUTPUT_DIR"
