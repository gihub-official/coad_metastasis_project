#!/usr/bin/env python3
"""
TCGA-COAD Proteomics (RPPA) Data Preprocessing - FIXED VERSION
Processes protein expression data and prepares for integration
"""

import pandas as pd
import numpy as np
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

class ProteomicsPreprocessor:
    """Process TCGA RPPA proteomics data"""
    
    def __init__(self, input_dir="data/raw/proteomics", output_dir="data/processed/proteomics"):
        self.input_dir = Path(input_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
    
    def load_rppa_data(self):
        """Load RPPA protein expression data"""
        print("="*80)
        print("STEP 1: Loading RPPA Proteomics Data")
        print("="*80)
        
        rppa_file = self.input_dir / "tcga_coad_rppa.csv"
        
        if not rppa_file.exists():
            print(f"⚠ File not found: {rppa_file}")
            return None
        
        print(f"\nLoading: {rppa_file}")
        rppa_df = pd.read_csv(rppa_file)
        
        print(f"\n✅ Loaded RPPA data:")
        print(f"   - Shape: {rppa_df.shape}")
        print(f"   - Proteins: {rppa_df.shape[0]}")
        print(f"   - Samples: {rppa_df.shape[1] - 1}")
        
        print(f"\nFirst few proteins:")
        for i, protein in enumerate(rppa_df.iloc[:5, 0], 1):
            print(f"  {i}. {protein}")
        
        return rppa_df
    
    def standardize_protein_names(self, rppa_df):
        """Standardize protein names"""
        print("\n" + "="*80)
        print("STEP 2: Standardizing Protein Names")
        print("="*80)
        
        # Get protein name column (first column)
        protein_col = rppa_df.columns[0]
        
        # Clean protein names and create protein_id
        rppa_df['protein_id'] = rppa_df[protein_col].str.strip().str.replace('|', '_').str.replace(' ', '_')
        
        print(f"✅ Protein names standardized")
        print(f"   Total proteins: {len(rppa_df)}")
        
        return rppa_df
    
    def normalize_rppa(self, rppa_df):
        """Normalize RPPA values"""
        print("\n" + "="*80)
        print("STEP 3: Normalizing RPPA Values")
        print("="*80)
        
        # Get sample columns (all except first column which is protein names)
        sample_columns = [col for col in rppa_df.columns if col not in [rppa_df.columns[0], 'protein_id']]
        
        # Check current value range
        print(f"\nOriginal value range:")
        print(f"   Min: {rppa_df[sample_columns].min().min():.4f}")
        print(f"   Max: {rppa_df[sample_columns].max().max():.4f}")
        print(f"   Mean: {rppa_df[sample_columns].mean().mean():.4f}")
        
        # RPPA data is typically already normalized, but we'll standardize it
        # Z-score normalization across samples for each protein
        normalized_df = rppa_df.copy()
        
        for col in sample_columns:
            mean = normalized_df[col].mean()
            std = normalized_df[col].std()
            if std > 0:
                normalized_df[col] = (normalized_df[col] - mean) / std
        
        print(f"\n✅ RPPA normalization complete")
        print(f"\nNormalized value range:")
        print(f"   Min: {normalized_df[sample_columns].min().min():.4f}")
        print(f"   Max: {normalized_df[sample_columns].max().max():.4f}")
        print(f"   Mean: {normalized_df[sample_columns].mean().mean():.4f}")
        
        return normalized_df
    
    def transpose_for_ml(self, rppa_df):
        """Transpose to samples x proteins format"""
        print("\n" + "="*80)
        print("STEP 4: Transposing for Machine Learning")
        print("="*80)
        
        # Use protein_id as index
        rppa_df = rppa_df.set_index('protein_id')
        
        # Drop the original protein name column
        original_protein_col = rppa_df.columns[0]  # First column after setting index
        rppa_df = rppa_df.drop(columns=[original_protein_col])
        
        # Transpose
        transposed = rppa_df.T
        
        # Reset index to make sample IDs a column
        transposed = transposed.reset_index()
        transposed = transposed.rename(columns={'index': 'sample_id'})
        
        # Extract patient ID from sample ID
        transposed['patient_id'] = transposed['sample_id'].str[:12]
        
        # Reorder columns
        cols = ['patient_id', 'sample_id'] + [col for col in transposed.columns 
                                                if col not in ['patient_id', 'sample_id']]
        transposed = transposed[cols]
        
        print(f"\n✅ Transposed proteomics data:")
        print(f"   Shape: {transposed.shape} (samples x proteins)")
        print(f"   Samples: {len(transposed)}")
        print(f"   Proteins: {transposed.shape[1] - 2}")
        
        return transposed
    
    def run_preprocessing(self):
        """Run complete proteomics preprocessing pipeline"""
        print("\n" + "="*80)
        print("PROTEOMICS DATA PREPROCESSING PIPELINE")
        print("="*80)
        
        # Step 1: Load data
        rppa_df = self.load_rppa_data()
        if rppa_df is None:
            return None
        
        # Step 2: Standardize protein names
        rppa_df = self.standardize_protein_names(rppa_df)
        
        # Step 3: Normalize
        normalized_rppa = self.normalize_rppa(rppa_df)
        
        # Save normalized data
        normalized_file = self.output_dir / "proteomics_normalized.csv"
        normalized_rppa.to_csv(normalized_file, index=False)
        print(f"\n💾 Saved normalized proteomics: {normalized_file}")
        
        # Step 4: Transpose for ML
        ml_ready = self.transpose_for_ml(normalized_rppa)
        
        # Save ML-ready data
        ml_file = self.output_dir / "proteomics_ml_ready.csv"
        ml_ready.to_csv(ml_file, index=False)
        print(f"💾 Saved ML-ready proteomics: {ml_file}")
        
        print("\n" + "="*80)
        print("✅ PROTEOMICS PREPROCESSING COMPLETE!")
        print("="*80)
        
        return ml_ready


def main():
    """Main execution"""
    print("\n🧪 Starting Proteomics Preprocessing...\n")
    
    preprocessor = ProteomicsPreprocessor(
        input_dir="data/raw/proteomics",
        output_dir="data/processed/proteomics"
    )
    
    proteomics_ml = preprocessor.run_preprocessing()
    
    if proteomics_ml is not None:
        print("\n✅ SUCCESS! Proteomics data is ready for integration.")
        print("\nOutput files created:")
        print("  1. data/processed/proteomics/proteomics_normalized.csv")
        print("  2. data/processed/proteomics/proteomics_ml_ready.csv")
    else:
        print("\n⚠ Proteomics preprocessing encountered errors.")


if __name__ == "__main__":
    main()
