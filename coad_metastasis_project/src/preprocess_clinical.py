#!/usr/bin/env python3
"""
TCGA-COAD Clinical Data Preprocessing
Extracts metastasis information and prepares clinical features
"""

import pandas as pd
import numpy as np
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

class ClinicalPreprocessor:
    """Process TCGA clinical data"""
    
    def __init__(self, input_dir="data/raw/clinical", output_dir="data/processed/clinical"):
        self.input_dir = Path(input_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
    
    def load_clinical_data(self):
        """Load clinical data"""
        print("="*80)
        print("STEP 1: Loading Clinical Data")
        print("="*80)
        
        clinical_file = self.input_dir / "tcga_coad_clinical.csv"
        
        if not clinical_file.exists():
            print(f"⚠ File not found: {clinical_file}")
            return None
        
        print(f"\nLoading: {clinical_file}")
        clinical_df = pd.read_csv(clinical_file)
        
        print(f"\n✅ Loaded clinical data:")
        print(f"   - Patients: {len(clinical_df):,}")
        print(f"   - Features: {len(clinical_df.columns)}")
        
        print(f"\nAvailable columns:")
        for i, col in enumerate(clinical_df.columns[:20], 1):
            print(f"  {i}. {col}")
        if len(clinical_df.columns) > 20:
            print(f"  ... and {len(clinical_df.columns) - 20} more columns")
        
        return clinical_df
    
    def extract_metastasis_status(self, clinical_df):
        """Extract metastasis information from clinical data"""
        print("\n" + "="*80)
        print("STEP 2: Extracting Metastasis Status")
        print("="*80)
        
        # Initialize metastasis column
        clinical_df['metastasis_status'] = 'Unknown'
        clinical_df['has_metastasis'] = 0
        
        # Check for metastasis-related columns
        metastasis_columns = []
        for col in clinical_df.columns:
            col_lower = col.lower()
            if any(keyword in col_lower for keyword in ['metasta', 'stage', 'm_category', 'distant']):
                metastasis_columns.append(col)
        
        print(f"\nMetastasis-related columns found:")
        for col in metastasis_columns:
            print(f"  - {col}")
        
        # Extract metastasis status from TNM staging
        if 'ajcc_pathologic_m' in clinical_df.columns:
            print("\nUsing AJCC pathologic M category...")
            clinical_df['metastasis_status'] = clinical_df['ajcc_pathologic_m']
            clinical_df['has_metastasis'] = clinical_df['ajcc_pathologic_m'].apply(
                lambda x: 1 if str(x).startswith('M1') else 0
            )
        elif 'ajcc_pathologic_stage' in clinical_df.columns:
            print("\nUsing AJCC pathologic stage...")
            clinical_df['has_metastasis'] = clinical_df['ajcc_pathologic_stage'].apply(
                lambda x: 1 if 'IV' in str(x) else 0
            )
        
        # Check for liver metastasis specifically
        liver_met_cols = [col for col in clinical_df.columns if 'liver' in col.lower()]
        if liver_met_cols:
            print(f"\nLiver metastasis columns: {liver_met_cols}")
            clinical_df['liver_metastasis'] = 0
            for col in liver_met_cols:
                clinical_df.loc[clinical_df[col].notna(), 'liver_metastasis'] = 1
        
        print(f"\n✅ Metastasis status extracted:")
        print(f"\nMetastasis distribution:")
        print(clinical_df['has_metastasis'].value_counts())
        
        if 'metastasis_status' in clinical_df.columns:
            print(f"\nDetailed metastasis categories:")
            print(clinical_df['metastasis_status'].value_counts())
        
        return clinical_df
    
    def extract_key_clinical_features(self, clinical_df):
        """Extract and standardize key clinical features"""
        print("\n" + "="*80)
        print("STEP 3: Extracting Key Clinical Features")
        print("="*80)
        
        # Define features to extract
        feature_mapping = {
            'age_at_diagnosis': ['age_at_diagnosis', 'age_at_index', 'age'],
            'gender': ['gender', 'sex'],
            'race': ['race'],
            'ethnicity': ['ethnicity'],
            'vital_status': ['vital_status'],
            'tumor_stage': ['ajcc_pathologic_stage', 'tumor_stage', 'stage'],
            'tumor_grade': ['grade', 'tumor_grade'],
            'tumor_site': ['primary_diagnosis', 'site_of_resection_or_biopsy'],
            'days_to_death': ['days_to_death'],
            'days_to_last_follow_up': ['days_to_last_follow_up'],
            'treatment_type': ['treatment_type', 'primary_therapy_outcome_success']
        }
        
        clinical_features = pd.DataFrame()
        clinical_features['patient_id'] = clinical_df['submitter_id'].str[:12]
        
        print("\nExtracting features...")
        for feature, possible_columns in feature_mapping.items():
            found = False
            for col in possible_columns:
                if col in clinical_df.columns:
                    clinical_features[feature] = clinical_df[col]
                    print(f"  ✓ {feature}: using '{col}'")
                    found = True
                    break
            
            if not found:
                clinical_features[feature] = np.nan
                print(f"  ⚠ {feature}: not found")
        
        # Add metastasis status
        clinical_features['has_metastasis'] = clinical_df['has_metastasis']
        clinical_features['metastasis_status'] = clinical_df['metastasis_status']
        
        # Convert age to numeric
        if 'age_at_diagnosis' in clinical_features.columns:
            clinical_features['age_at_diagnosis'] = pd.to_numeric(
                clinical_features['age_at_diagnosis'], errors='coerce'
            )
        
        print(f"\n✅ Extracted {len(clinical_features.columns)} clinical features")
        
        return clinical_features
    
    def encode_categorical_features(self, clinical_features):
        """Encode categorical variables"""
        print("\n" + "="*80)
        print("STEP 4: Encoding Categorical Features")
        print("="*80)
        
        encoded_features = clinical_features.copy()
        
        # Gender encoding
        if 'gender' in encoded_features.columns:
            encoded_features['gender_encoded'] = encoded_features['gender'].map({
                'male': 0, 'female': 1, 'Male': 0, 'Female': 1
            })
            print(f"  ✓ Gender encoded (0=Male, 1=Female)")
        
        # Vital status encoding
        if 'vital_status' in encoded_features.columns:
            encoded_features['vital_status_encoded'] = encoded_features['vital_status'].map({
                'Alive': 0, 'Dead': 1, 'alive': 0, 'dead': 1
            })
            print(f"  ✓ Vital status encoded (0=Alive, 1=Dead)")
        
        # Stage encoding (simplified)
        if 'tumor_stage' in encoded_features.columns:
            def encode_stage(stage):
                if pd.isna(stage):
                    return np.nan
                stage_str = str(stage).upper()
                if 'I' in stage_str and 'V' not in stage_str:
                    if 'III' in stage_str:
                        return 3
                    elif 'II' in stage_str:
                        return 2
                    else:
                        return 1
                elif 'IV' in stage_str:
                    return 4
                return np.nan
            
            encoded_features['tumor_stage_numeric'] = encoded_features['tumor_stage'].apply(encode_stage)
            print(f"  ✓ Tumor stage encoded (1=I, 2=II, 3=III, 4=IV)")
        
        print(f"\n✅ Categorical encoding complete")
        
        return encoded_features
    
    def calculate_survival_time(self, clinical_features):
        """Calculate overall survival time"""
        print("\n" + "="*80)
        print("STEP 5: Calculating Survival Time")
        print("="*80)
        
        clinical_features = clinical_features.copy()
        
        # Calculate survival time in days
        clinical_features['survival_days'] = np.nan
        
        # For deceased patients
        deceased_mask = clinical_features['vital_status_encoded'] == 1
        if 'days_to_death' in clinical_features.columns:
            clinical_features.loc[deceased_mask, 'survival_days'] = pd.to_numeric(
                clinical_features.loc[deceased_mask, 'days_to_death'], errors='coerce'
            )
        
        # For alive patients (censored)
        alive_mask = clinical_features['vital_status_encoded'] == 0
        if 'days_to_last_follow_up' in clinical_features.columns:
            clinical_features.loc[alive_mask, 'survival_days'] = pd.to_numeric(
                clinical_features.loc[alive_mask, 'days_to_last_follow_up'], errors='coerce'
            )
        
        # Convert to months and years
        clinical_features['survival_months'] = clinical_features['survival_days'] / 30.44
        clinical_features['survival_years'] = clinical_features['survival_days'] / 365.25
        
        print(f"✅ Survival time calculated")
        print(f"\nSurvival statistics (years):")
        print(clinical_features['survival_years'].describe())
        
        return clinical_features
    
    def run_preprocessing(self):
        """Run complete clinical preprocessing pipeline"""
        print("\n" + "="*80)
        print("CLINICAL DATA PREPROCESSING PIPELINE")
        print("="*80)
        
        # Step 1: Load data
        clinical_df = self.load_clinical_data()
        if clinical_df is None:
            return None
        
        # Step 2: Extract metastasis status
        clinical_df = self.extract_metastasis_status(clinical_df)
        
        # Step 3: Extract key features
        clinical_features = self.extract_key_clinical_features(clinical_df)
        
        # Step 4: Encode categorical features
        clinical_features = self.encode_categorical_features(clinical_features)
        
        # Step 5: Calculate survival
        clinical_features = self.calculate_survival_time(clinical_features)
        
        # Save processed clinical data
        output_file = self.output_dir / "clinical_processed.csv"
        clinical_features.to_csv(output_file, index=False)
        print(f"\n💾 Saved processed clinical data: {output_file}")
        
        # Save summary statistics
        summary = clinical_features.describe(include='all').T
        summary_file = self.output_dir / "clinical_summary.csv"
        summary.to_csv(summary_file)
        print(f"💾 Saved summary statistics: {summary_file}")
        
        print("\n" + "="*80)
        print("✅ CLINICAL PREPROCESSING COMPLETE!")
        print("="*80)
        
        return clinical_features


def main():
    """Main execution"""
    print("\n🏥 Starting Clinical Data Preprocessing...\n")
    
    preprocessor = ClinicalPreprocessor(
        input_dir="data/raw/clinical",
        output_dir="data/processed/clinical"
    )
    
    clinical_features = preprocessor.run_preprocessing()
    
    if clinical_features is not None:
        print("\n✅ SUCCESS! Clinical data is ready for integration.")
        print("\nOutput files created:")
        print("  1. data/processed/clinical/clinical_processed.csv")
        print("  2. data/processed/clinical/clinical_summary.csv")
    else:
        print("\n⚠ Clinical preprocessing encountered errors.")


if __name__ == "__main__":
    main()
