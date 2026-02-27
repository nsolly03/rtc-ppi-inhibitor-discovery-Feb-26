#!/bin/bash
set -e
cd "$(dirname "$0")"
STRUCTURE_DIR="results/structures/alphafold3"
RESULTS_DIR="results/interface_analysis"

echo "Analyzing all 5 targets..."

for FOLDER in NSP8_NSP7 NSP10_NSP14 NSP12_NSP7 NSP12_NSP9 NSP12_NSP13; do
    echo "Processing: $FOLDER"
    
    STRUCTURE_FILE="$STRUCTURE_DIR/$FOLDER/${FOLDER}_best_model.cif"
    CONFIDENCE_FILE="$STRUCTURE_DIR/$FOLDER/${FOLDER}_confidence.json"
    
    if [ ! -f "$STRUCTURE_FILE" ]; then
        echo "ERROR: Not found: $STRUCTURE_FILE"
        continue
    fi
    
    mkdir -p "$RESULTS_DIR/$FOLDER"
    
    python3 scripts/01_interface_analysis_pipeline.py \
        --structure "$STRUCTURE_FILE" \
        --target "$FOLDER" \
        --af3-json "$CONFIDENCE_FILE" \
        --output "$RESULTS_DIR/$FOLDER" \
        --top-n 20 && echo "SUCCESS: $FOLDER" || echo "FAILED: $FOLDER"
done

echo "Complete! Results in: $RESULTS_DIR/"
