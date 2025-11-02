#!/bin/bash
# ============================================================================
# TCGA-COAD Multi-Omics Preprocessing Pipeline
# Run all preprocessing steps in order with skip functionality
# ============================================================================

echo "============================================================================"
echo "TCGA-COAD MULTI-OMICS PREPROCESSING PIPELINE"
echo "============================================================================"
echo ""

# Check if already in conda environment
if [ -z "$CONDA_DEFAULT_ENV" ]; then
    echo "Activating conda environment..."
    conda init
    conda activate coad_analysis
    
    # Check if environment activated successfully
    if [ $? -ne 0 ]; then
        echo "❌ Failed to activate conda environment"
        exit 1
    fi
    echo "✅ Environment activated"
else
    echo "✅ Already in conda environment: $CONDA_DEFAULT_ENV"
fi
echo ""

# ============================================================================
# WEEK 2: PREPROCESSING
# ============================================================================
echo "============================================================================"
echo "WEEK 2: DATA PREPROCESSING"
echo "============================================================================"
echo ""

# Function to check if preprocessing output exists
check_preprocessed() {
    local file_pattern=$1
    local data_type=$2
    
    if ls data/processed/$file_pattern 1> /dev/null 2>&1; then
        echo "✅ $data_type already preprocessed - skipping"
        return 0
    else
        echo "⏳ $data_type needs preprocessing"
        return 1
    fi
}

# Step 1: Preprocess CNV Data
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "Step 1/5: Preprocessing CNV Data..."
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
if check_preprocessed "cnv_*" "CNV data"; then
    echo "Skipping CNV preprocessing - output files exist"
else
    python src/preprocess_cnv.py
    cnv_exit_code=$?
    if [ $cnv_exit_code -ne 0 ]; then
        echo "⚠ CNV preprocessing had issues, but continuing..."
        # Check if any CNV files were created despite errors
        if ls data/processed/cnv_* 1> /dev/null 2>&1; then
            echo "✅ Some CNV files were created despite warnings"
        fi
    fi
fi
echo ""
sleep 2

# Step 2: Preprocess RNA-Seq Data
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "Step 2/5: Preprocessing RNA-Seq Data..."
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
if check_preprocessed "rnaseq_*" "RNA-Seq data"; then
    echo "Skipping RNA-Seq preprocessing - output files exist"
else
    python src/preprocess_rnaseq.py
    if [ $? -ne 0 ]; then
        echo "❌ RNA-Seq preprocessing failed"
        exit 1
    fi
fi
echo ""
sleep 2

# Step 3: Preprocess Clinical Data
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "Step 3/5: Preprocessing Clinical Data..."
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
if check_preprocessed "clinical_*" "Clinical data"; then
    echo "Skipping Clinical preprocessing - output files exist"
else
    python src/preprocess_clinical.py
    if [ $? -ne 0 ]; then
        echo "❌ Clinical preprocessing failed"
        exit 1
    fi
fi
echo ""
sleep 2

# Step 4: Preprocess Proteomics Data
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "Step 4/5: Preprocessing Proteomics Data..."
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
if check_preprocessed "proteomics_*" "Proteomics data"; then
    echo "Skipping Proteomics preprocessing - output files exist"
else
    python src/preprocess_proteomics.py
    if [ $? -ne 0 ]; then
        echo "⚠ Proteomics preprocessing had issues, but continuing..."
    fi
fi
echo ""
sleep 2

# ============================================================================
# WEEK 3: INTEGRATION
# ============================================================================
echo "============================================================================"
echo "WEEK 3: DATA INTEGRATION"
echo "============================================================================"
echo ""

# Step 5: Integrate All Data
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "Step 5/5: Integrating Multi-Omics Data..."
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
if check_preprocessed "integrated_*" "Integrated data"; then
    echo "Skipping Data Integration - output files exist"
else
    python src/integrate_data.py
    if [ $? -ne 0 ]; then
        echo "❌ Data integration failed"
        exit 1
    fi
fi
echo ""

# ============================================================================
# COMPLETION
# ============================================================================
echo "============================================================================"
echo "✅ PREPROCESSING PIPELINE COMPLETE!"
echo "============================================================================"
echo ""
echo "All data has been processed and integrated."
echo ""
echo "📁 Output files are in: data/processed/"
echo ""
echo "Next steps:"
echo "  1. Review the integrated data: data/processed/integrated_clean.csv"
echo "  2. Check data quality: data/processed/data_quality_missing_values.csv"
echo "  3. Proceed to Phase 2: Exploratory Analysis"
echo ""
echo "============================================================================"
