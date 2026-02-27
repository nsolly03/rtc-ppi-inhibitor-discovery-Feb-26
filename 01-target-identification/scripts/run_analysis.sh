#!/bin/bash
# RTC Interface Analysis Pipeline Runner
# Location: 01-target-identification/scripts/run_analysis.sh

set -e

echo "=========================================="
echo "RTC Interface Analysis Pipeline"
echo "=========================================="
echo ""

# Get script directory
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
PROJECT_ROOT="$( cd "$SCRIPT_DIR/../.." && pwd )"

cd "$PROJECT_ROOT"

echo "Project root: $PROJECT_ROOT"
echo ""

# Check if conda environment is activated
if [[ -z "${CONDA_DEFAULT_ENV}" ]]; then
    echo "⚠️  No conda environment active!"
    echo "   Activate with: conda activate rtc-discovery"
    echo "   Or proceed with system Python"
    read -p "Continue anyway? (y/n): " choice
    if [[ $choice != "y" && $choice != "Y" ]]; then
        exit 1
    fi
fi

# Check dependencies
echo "Checking dependencies..."
python -c "import Bio" 2>/dev/null || echo "⚠️  BioPython not installed"
python -c "import numpy" 2>/dev/null || echo "⚠️  NumPy not installed"
python -c "import pandas" 2>/dev/null || echo "⚠️  Pandas not installed"
python -c "import matplotlib" 2>/dev/null || echo "⚠️  Matplotlib not installed"

echo ""

# Check for structure files
echo "Checking structure files..."
STRUCTURE_DIR="$PROJECT_ROOT/results/structures/alphafold3"
MISSING=0

for target in NSP12_NSP8 NSP12_NSP7 NSP14_NSP10 NSP16_NSP10 NSP10_NSP16; do
    if [ ! -f "$STRUCTURE_DIR/${target}_best_model.cif" ]; then
        echo "  ⚠️  Missing: ${target}_best_model.cif"
        MISSING=$((MISSING + 1))
    else
        echo "  ✓ Found: ${target}_best_model.cif"
    fi
done

if [ $MISSING -gt 0 ]; then
    echo ""
    echo "⚠️  $MISSING structure files missing!"
    echo "   Place AlphaFold3 .cif files in: $STRUCTURE_DIR"
    echo "   The pipeline will use simulated data for missing structures."
    echo ""
fi

# Run analysis
echo ""
echo "=========================================="
echo "Running Interface Analysis"
echo "=========================================="
echo ""

python "$SCRIPT_DIR/analyze_interfaces.py"

# Check if successful
if [ $? -eq 0 ]; then
    echo ""
    echo "=========================================="
    echo "✅ Analysis Complete!"
    echo "=========================================="
    echo ""
    echo "Results saved to:"
    echo "  01-target-identification/results/interface_analysis/"
    echo ""
    echo "Key files:"
    echo "  • comparison.csv - Target ranking"
    echo "  • NSP12_NSP8/NSP12_NSP8_mutations.csv - Mutation analysis"
    echo "  • NSP12_NSP8/NSP12_NSP8_visualization.pml - PyMOL script"
    echo ""
    echo "Next steps:"
    echo "  1. Review results: cat 01-target-identification/results/interface_analysis/comparison.csv"
    echo "  2. Open Jupyter notebook: jupyter notebook 01-target-identification/scripts/visualize_interfaces.ipynb"
    echo "  3. Visualize in PyMOL: pymol 01-target-identification/results/interface_analysis/NSP12_NSP8/NSP12_NSP8_visualization.pml"
else
    echo ""
    echo "❌ Analysis failed!"
    exit 1
fi
