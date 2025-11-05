#!/bin/bash
# Installation script for CNV-Based Metastasis Prediction Pipeline

set -e  # Exit on error

echo "=============================================="
echo "CNV-Based Metastasis Prediction - Installer"
echo "=============================================="
echo ""

# Colors
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Check if conda is installed
if ! command -v conda &> /dev/null; then
    echo -e "${RED}❌ Conda not found${NC}"
    echo "Please install Miniconda or Anaconda first:"
    echo "https://docs.conda.io/en/latest/miniconda.html"
    exit 1
fi

echo -e "${GREEN}✓ Conda found${NC}"

# Create conda environment
echo ""
echo "Creating conda environment 'coad_analysis'..."
if conda env list | grep -q "coad_analysis"; then
    echo -e "${YELLOW}⚠ Environment already exists. Updating...${NC}"
    conda env update -f envs/tcga.yaml
else
    conda env create -f envs/tcga.yaml
fi

echo -e "${GREEN}✓ Environment created${NC}"

# Activate environment
echo ""
echo "Activating environment..."
source $(conda info --base)/etc/profile.d/conda.sh
conda activate coad_analysis

# Install additional Python packages
echo ""
echo "Installing additional packages..."
pip install --upgrade pip
pip install -r requirements.txt

echo -e "${GREEN}✓ Packages installed${NC}"

# Create directory structure
echo ""
echo "Creating directory structure..."
mkdir -p data/raw/{cnv,clinical,rnaseq,protein}
mkdir -p data/processed
mkdir -p results/{phase1_integration,phase2_cnv_analysis,phase2_cnv_gene_correlation,phase2_feature_selection,phase3_ml_models}
mkdir -p logs
mkdir -p app/templates

echo -e "${GREEN}✓ Directories created${NC}"

# Download sample data (optional)
read -p "Download sample data? (y/n) " -n 1 -r
echo
if [[ $REPLY =~ ^[Yy]$ ]]; then
    echo "Downloading sample data..."
    python src/download_sample_data.py
    echo -e "${GREEN}✓ Sample data downloaded${NC}"
fi

echo ""
echo "=============================================="
echo -e "${GREEN}✅ Installation Complete!${NC}"
echo "=============================================="
echo ""
echo "Next steps:"
echo "  1. Activate environment: conda activate coad_analysis"
echo "  2. Run full pipeline:    snakemake --cores 8"
echo "  3. Start web app:        python app/flask_app.py"
echo "  4. Run CLI tool:         python src/predict_cli.py --help"
echo ""
echo "For Docker deployment:"
echo "  docker-compose up -d"
echo ""
