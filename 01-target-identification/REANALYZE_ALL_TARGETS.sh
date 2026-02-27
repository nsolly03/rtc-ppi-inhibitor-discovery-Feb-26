#!/bin/bash
set -e
cd "$(dirname "$0")"
STRUCTURE_DIR="results/structures/alphafold3"
RESULTS_DIR="results/interface_analysis"

echo "Re-analyzing all 5 targets with 8Å and 10Å thresholds..."

for DISTANCE in 8.0 10.0; do
    echo ""
    echo "=== Distance: ${DISTANCE}Å ==="
    
    for FOLDER in NSP8_NSP7 NSP10_NSP14 NSP12_NSP7 NSP12_NSP9 NSP12_NSP13; do
        echo "Processing: $FOLDER"
        
        STRUCTURE_FILE="$STRUCTURE_DIR/$FOLDER/${FOLDER}_best_model.cif"
        CONFIDENCE_FILE="$STRUCTURE_DIR/$FOLDER/${FOLDER}_confidence.json"
        
        if [ ! -f "$STRUCTURE_FILE" ]; then
            echo "  Not found"
            continue
        fi
        
        mkdir -p "$RESULTS_DIR/${FOLDER}_${DISTANCE}A"
        
        python3 scripts/01_interface_analysis_pipeline.py \
            --structure "$STRUCTURE_FILE" \
            --target "$FOLDER" \
            --af3-json "$CONFIDENCE_FILE" \
            --distance "$DISTANCE" \
            --output "$RESULTS_DIR/${FOLDER}_${DISTANCE}A" \
            --top-n 20 && echo "  Done" || echo "  Failed"
    done
done

echo ""
echo "Complete! Check results in $RESULTS_DIR/"
