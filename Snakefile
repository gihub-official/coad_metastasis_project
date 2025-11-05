"""
Snakemake Pipeline for CNV-Based Metastasis Prediction
Reproducible end-to-end analysis workflow
"""

# Configuration
configfile: "config/pipeline_config.yaml"

# Define all output targets
rule all:
    input:
        # Phase 1 outputs
        "data/processed/integrated_clean.csv",
        
        # Phase 2 outputs
        "results/phase2_cnv_analysis/tables/cnv_burden_comparison.csv",
        "results/phase2_cnv_gene_correlation/tables/cnv_gene_correlations.csv",
        "results/phase2_feature_selection/tables/final_features_list.csv",
        
        # Phase 3 outputs
        "results/phase3_ml_models/tables/model_comparison.csv",
        "results/phase3_ml_models/models/best_model.pkl",
        "results/phase3_ml_models/figures/roc_curves_comparison.png",
        
        # Summary report
        "results/pipeline_summary.html"

# ============================================================================
# PHASE 1: DATA INTEGRATION
# ============================================================================

rule download_tcga_data:
    """Download TCGA-COAD data from GDC"""
    output:
        cnv="data/raw/cnv/cnv_data.csv",
        clinical="data/raw/clinical/clinical_data.csv",
        rnaseq="data/raw/rnaseq/gene_expression.csv",
        protein="data/raw/protein/protein_data.csv"
    params:
        project_id=config["tcga_project"],
        data_type=config["data_types"]
    conda:
        "envs/tcga.yaml"
    shell:
        """
        python src/download_tcga_data.py \
            --project {params.project_id} \
            --output-dir data/raw/
        """

rule integrate_data:
    """Integrate multi-omics data"""
    input:
        cnv="data/raw/cnv/cnv_data.csv",
        clinical="data/raw/clinical/clinical_data.csv",
        rnaseq="data/raw/rnaseq/gene_expression.csv",
        protein="data/raw/protein/protein_data.csv"
    output:
        integrated="data/processed/integrated_clean.csv",
        report="results/phase1_integration/integration_report.html"
    log:
        "logs/phase1_integration.log"
    threads: 4
    resources:
        mem_mb=8000
    shell:
        """
        python src/phase1_integrate_data.py \
            --output data/processed/integrated_clean.csv \
            2>&1 | tee {log}
        """

# ============================================================================
# PHASE 2: CNV ANALYSIS & FEATURE SELECTION
# ============================================================================

rule cnv_differential_analysis:
    """CNV burden and differential analysis"""
    input:
        data="data/processed/integrated_clean.csv"
    output:
        burden="results/phase2_cnv_analysis/tables/cnv_burden_comparison.csv",
        figures="results/phase2_cnv_analysis/figures/cnv_burden_comparison.png"
    log:
        "logs/phase2_cnv_analysis.log"
    threads: 2
    shell:
        """
        python src/phase2_cnv_analysis.py \
            --input {input.data} \
            --output-dir results/phase2_cnv_analysis/ \
            2>&1 | tee {log}
        """

rule cnv_gene_correlation:
    """CNV-gene expression correlation analysis"""
    input:
        data="data/processed/integrated_clean.csv",
        cnv_segments="data/raw/cnv/segments.csv"
    output:
        correlations="results/phase2_cnv_gene_correlation/tables/cnv_gene_correlations.csv",
        figures="results/phase2_cnv_gene_correlation/figures/cnv_gene_correlation_barplot.png"
    log:
        "logs/phase2_cnv_correlation.log"
    threads: 4
    resources:
        mem_mb=16000
    shell:
        """
        python src/phase2_gene_correlation.py \
            --input {input.data} \
            --segments {input.cnv_segments} \
            --output-dir results/phase2_cnv_gene_correlation/ \
            2>&1 | tee {log}
        """

rule feature_selection:
    """Multi-method feature selection"""
    input:
        data="data/processed/integrated_clean.csv"
    output:
        features="results/phase2_feature_selection/tables/final_features_list.csv",
        comprehensive="results/phase2_feature_selection/tables/final_selected_features_comprehensive.csv",
        figures="results/phase2_feature_selection/figures/comprehensive_feature_selection.png"
    log:
        "logs/phase2_feature_selection.log"
    threads: 8
    resources:
        mem_mb=32000
    shell:
        """
        python src/phase2_feature_selection_liberal.py \
            --input {input.data} \
            --output-dir results/phase2_feature_selection/ \
            2>&1 | tee {log}
        """

# ============================================================================
# PHASE 3: MACHINE LEARNING
# ============================================================================

rule train_ml_models:
    """Train and evaluate ML models"""
    input:
        data="data/processed/integrated_clean.csv",
        features="results/phase2_feature_selection/tables/final_features_list.csv"
    output:
        model="results/phase3_ml_models/models/best_model.pkl",
        scaler="results/phase3_ml_models/models/scaler.pkl",
        comparison="results/phase3_ml_models/tables/model_comparison.csv",
        roc="results/phase3_ml_models/figures/roc_curves_comparison.png",
        confusion="results/phase3_ml_models/figures/confusion_matrices.png"
    log:
        "logs/phase3_ml_models.log"
    threads: 8
    resources:
        mem_mb=32000
    shell:
        """
        python src/phase3_ml_models.py \
            --data {input.data} \
            --features {input.features} \
            --output-dir results/phase3_ml_models/ \
            2>&1 | tee {log}
        """

# ============================================================================
# REPORTING
# ============================================================================

rule generate_summary_report:
    """Generate HTML summary report"""
    input:
        integration="results/phase1_integration/integration_report.html",
        cnv_analysis="results/phase2_cnv_analysis/tables/cnv_burden_comparison.csv",
        features="results/phase2_feature_selection/tables/final_features_list.csv",
        models="results/phase3_ml_models/tables/model_comparison.csv"
    output:
        report="results/pipeline_summary.html"
    script:
        "scripts/generate_report.py"

# ============================================================================
# UTILITY RULES
# ============================================================================

rule clean:
    """Remove all generated files"""
    shell:
        """
        rm -rf results/
        rm -rf logs/
        rm -rf data/processed/
        rm -rf .snakemake/
        """

rule clean_models:
    """Remove only model files"""
    shell:
        """
        rm -rf results/phase3_ml_models/models/
        """

# ============================================================================
# TESTING & VALIDATION
# ============================================================================

rule validate_data:
    """Validate input data quality"""
    input:
        "data/processed/integrated_clean.csv"
    output:
        "results/validation/data_quality_report.csv"
    shell:
        """
        python src/validate_data.py \
            --input {input} \
            --output {output}
        """

rule test_pipeline:
    """Run pipeline on test subset"""
    shell:
        """
        snakemake --cores 2 --config test_mode=True
        """
