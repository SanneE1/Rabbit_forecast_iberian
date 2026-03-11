#!/bin/bash
# Submit on command line like:
#  ./master_submission_simulation_script.sh results/calibration_param_values.txt INPUT_PARAM_FILE FOLDER_NAME
SETTINGS_FILE=$1
PARAM_FILE=$2
OUTPUT_DIR=$3

# Count how many lines = how many times to run the program
N_JOBS=$(wc -l < "$SETTINGS_FILE")
echo "Will run program $N_JOBS times (one per line in settings file)"

# Submit first job: run the program N_JOBS times
echo ""
echo "Submitting main job..."
JOB_ID=$(sbatch --array=1-${N_JOBS} --parsable submission_future_simulations.sh "$SETTINGS_FILE" "$PARAM_FILE" "$OUTPUT_DIR")
echo "Main job ID: $JOB_ID"

# Submit second job: calculate statistics (waits for first job to finish)
echo ""
echo "Submitting statistics job (will wait for main job to finish)..."
POST_JOB_ID=$(sbatch --dependency=afterok:${JOB_ID} --parsable submission_simulation_summary.sh "$OUTPUT_DIR")
echo "Statistics job ID: $POST_JOB_ID"
