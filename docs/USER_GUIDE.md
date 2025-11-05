# 📖 User Guide

## Table of Contents
1. [Getting Started](#getting-started)
2. [Data Preparation](#data-preparation)
3. [Running Predictions](#running-predictions)
4. [Web Interface](#web-interface)
5. [Interpreting Results](#interpreting-results)
6. [Troubleshooting](#troubleshooting)

---

## Getting Started

### System Requirements

- **OS**: Linux, macOS, or Windows (with WSL2)
- **RAM**: Minimum 16GB, recommended 32GB
- **Disk**: 50GB free space
- **Python**: 3.10 or higher
- **Docker**: Optional, for containerized deployment

### Installation

Choose one of the following methods:

#### Method 1: Docker (Easiest)
```bash
# Clone repository
git clone https://github.com/yourusername/coad_metastasis_project.git
cd coad_metastasis_project

# Start containers
docker-compose up -d

# Check status
docker-compose ps
```

#### Method 2: Conda Environment
```bash
# Run installer
./install.sh

# Activate environment
conda activate coad_analysis
```

---

## Data Preparation

### Input Data Format

Your CSV file should contain the following columns:

**Required:**
- `patient_id`: Unique patient identifier
- CNV features: `amplifications`, `deletions`, `cnv_burden`, etc.
- Gene expression: `gene_ENSG00000...` columns
- Proteins: `protein_NAME` columns

**Optional:**
- Clinical: `age_at_diagnosis`, `gender`, `race`, etc.

### Example Data Structure
```csv
patient_id,amplifications,deletions,gene_ENSG00000141510.18,protein_TP53_TP53
TCGA-AA-3664,45,78,5.234,0.456
TCGA-AA-3697,52,65,4.891,0.389
```

### Preparing Your Data

If you have raw TCGA data:
```bash
python src/phase1_integrate_data.py \
    --cnv data/raw/cnv/cnv_data.csv \
    --clinical data/raw/clinical/clinical_data.csv \
    --rnaseq data/raw/rnaseq/gene_expression.csv \
    --protein data/raw/protein/protein_data.csv \
    --output data/processed/integrated_clean.csv
```

---

## Running Predictions

### Command-Line Interface

Basic usage:
```bash
python src/predict_cli.py \
    --input your_patient_data.csv \
    --output predictions.csv
```

Advanced options:
```bash
python src/predict_cli.py \
    --input your_patient_data.csv \
    --output predictions.csv \
    --model-dir custom/model/path \
    --threshold 0.5
```

### Batch Processing

Process multiple files:
```bash
for file in data/input/*.csv; do
    python src/predict_cli.py \
        --input "$file" \
        --output "results/$(basename $file .csv)_predictions.csv"
done
```

---

## Web Interface

### Starting the Web Server
```bash
python app/flask_app.py
```

Access at: `http://localhost:5000`

### Using the Web Interface

1. **Upload Data**: Click "Choose File" and select your CSV
2. **View Results**: Interactive dashboard shows:
   - Overall statistics
   - Probability distribution
   - Risk category breakdown
   - Patient-level predictions
3. **Download**: Export results as CSV

### Web Interface Features

- **Real-time predictions**: Results appear immediately
- **Interactive plots**: Hover for details, zoom, pan
- **Risk stratification**: Automatic Low/Medium/High categorization
- **Exportable results**: Download predictions for further analysis

---

## Interpreting Results

### Output Columns

| Column | Description | Range |
|--------|-------------|-------|
| `patient_id` | Patient identifier | - |
| `metastasis_probability` | Predicted probability | 0.0 - 1.0 |
| `metastasis_prediction` | Binary prediction | 0 or 1 |
| `risk_category` | Risk stratification | Low/Medium/High |

### Risk Categories

- **Low Risk** (< 30%): Unlikely to develop metastasis
- **Medium Risk** (30-70%): Moderate risk, close monitoring
- **High Risk** (> 70%): High likelihood of metastasis

### Clinical Recommendations

**High Risk Patients:**
- More frequent imaging surveillance
- Consider adjuvant therapy intensification
- Genetic counseling if applicable

**Medium Risk Patients:**
- Standard surveillance protocols
- Re-evaluate based on clinical factors

**Low Risk Patients:**
- Standard follow-up care
- Focus on quality of life

### Model Confidence

The prediction probability indicates model confidence:
- **>0.9 or <0.1**: High confidence
- **0.7-0.9 or 0.1-0.3**: Moderate confidence
- **0.3-0.7**: Low confidence (borderline cases)

---

## Troubleshooting

### Common Issues

#### 1. Missing Features Error

**Problem**: "Feature X not found in input data"

**Solution**:
```bash
# Check required features
python src/validate_input.py --input your_data.csv

# The model will automatically handle missing features by filling with defaults
```

#### 2. Memory Error

**Problem**: "MemoryError: Unable to allocate array"

**Solution**:
- Reduce data size or process in batches
- Increase system RAM
- Use Docker with memory limits increased

#### 3. Model Loading Error

**Problem**: "FileNotFoundError: best_model.pkl not found"

**Solution**:
```bash
# Ensure models are trained
snakemake results/phase3_ml_models/models/best_model.pkl

# Or specify correct model directory
python src/predict_cli.py --model-dir /correct/path/to/models
```

#### 4. Docker Issues

**Problem**: Container fails to start

**Solution**:
```bash
# Check logs
docker-compose logs web

# Restart containers
docker-compose restart

# Rebuild if needed
docker-compose up --build
```

### Getting Help

- **Documentation**: Check [docs/](docs/) folder
- **Issues**: [GitHub Issues](https://github.com/yourusername/coad_metastasis_project/issues)
- **Email**: your.email@example.com

---

## Advanced Usage

### Custom Model Training

Train with your own data:
```bash
python src/phase3_ml_models.py \
    --data your_training_data.csv \
    --features your_feature_list.csv \
    --output-dir custom_models/
```

### Parameter Tuning

Edit `config/pipeline_config.yaml` to adjust:
- Model hyperparameters
- Feature selection thresholds
- Cross-validation settings

### API Integration

Use the prediction API programmatically:
```python
from src.predict_cli import MetastasisPredictor

predictor = MetastasisPredictor()
predictions = predictor.predict("patient_data.csv")
```

---

## Best Practices

1. **Data Quality**: Ensure input data is clean and complete
2. **Feature Matching**: Use same feature set as training data
3. **Batch Size**: Process <1000 patients at a time for optimal performance
4. **Validation**: Always validate predictions with clinical context
5. **Updates**: Retrain models annually with new data

---

## Appendix

### Feature Importance

Top 10 most important features (from SHAP analysis):

1. `gene_ENSG00000180287.17`
2. `vital_status_encoded`
3. `gene_ENSG00000100985.7`
4. `protein_SHC1_Shc_pY317`
5. `gene_ENSG00000174015.10`
6. ... (see full list in results)

### Performance Benchmarks

- **Processing Speed**: ~100 patients/second
- **Memory Usage**: ~8GB for typical dataset
- **Disk Space**: ~5GB for models and intermediate files
