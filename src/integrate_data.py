#!/usr/bin/env python3
"""
Multi-Omics Data Integration - COMPATIBLE VERSION
Integrates CNV, RNA-Seq, Proteomics, and Clinical data by patient ID
Consistent with preprocessing pipeline outputs
"""

import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
import seaborn as sns
import warnings
warnings.filterwarnings('ignore')

class DataIntegrator:
    """Integrate multi-omics data - Compatible with preprocessing outputs"""
    
    def __init__(self, processed_dir="data/processed", output_dir="data/processed"):
        self.processed_dir = Path(processed_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
    
    def load_all_processed_data(self):
        """Load all preprocessed data from subdirectories - COMPATIBLE VERSION"""
        print("="*80)
        print("STEP 1: Loading All Preprocessed Data")
        print("="*80)
        
        data_dict = {}
        
        # Load Clinical data - CORRECT PATH
        print("\n1. Loading Clinical Data...")
        clinical_file = self.processed_dir / "clinical" / "clinical_processed.csv"
        if clinical_file.exists():
            data_dict['clinical'] = pd.read_csv(clinical_file)
            print(f"   ✅ Clinical: {data_dict['clinical'].shape} ({len(data_dict['clinical'])} patients)")
        else:
            print(f"   ⚠ Clinical data not found at {clinical_file}")
        
        # Load CNV data - CORRECT FILE NAME (from CNV preprocessing)
        print("\n2. Loading CNV Data...")
        cnv_file = self.processed_dir / "cnv" / "cnv_features_patient.csv"  # FIXED: cnv_features_patient.csv
        if cnv_file.exists():
            data_dict['cnv'] = pd.read_csv(cnv_file)
            print(f"   ✅ CNV: {data_dict['cnv'].shape} ({len(data_dict['cnv'])} patients)")
        else:
            print(f"   ⚠ CNV data not found at {cnv_file}")
            # Try alternative location
            alt_cnv_file = self.processed_dir / "cnv_features_patient.csv"
            if alt_cnv_file.exists():
                data_dict['cnv'] = pd.read_csv(alt_cnv_file)
                print(f"   ✅ CNV (alt location): {data_dict['cnv'].shape}")
        
        # Load RNA-Seq data - CORRECT FILE
        print("\n3. Loading RNA-Seq Data...")
        rnaseq_file = self.processed_dir / "rnaseq" / "rnaseq_ml_ready.csv"
        if rnaseq_file.exists():
            data_dict['rnaseq'] = pd.read_csv(rnaseq_file)
            print(f"   ✅ RNA-Seq: {data_dict['rnaseq'].shape} ({len(data_dict['rnaseq'])} samples)")
        else:
            print(f"   ⚠ RNA-Seq data not found at {rnaseq_file}")
        
        # Load Proteomics data - CORRECT FILE
        print("\n4. Loading Proteomics Data...")
        proteomics_file = self.processed_dir / "proteomics" / "proteomics_ml_ready.csv"
        if proteomics_file.exists():
            data_dict['proteomics'] = pd.read_csv(proteomics_file)
            print(f"   ✅ Proteomics: {data_dict['proteomics'].shape} ({len(data_dict['proteomics'])} samples)")
        else:
            print(f"   ⚠ Proteomics data not found at {proteomics_file}")
        
        return data_dict
    
    def analyze_data_compatibility(self, data_dict):
        """Analyze compatibility between datasets"""
        print("\n" + "="*80)
        print("STEP 2: Data Compatibility Analysis")
        print("="*80)
        
        # Check patient_id columns
        print("\n🔍 Checking patient_id columns:")
        for data_type, df in data_dict.items():
            if df is not None:
                if 'patient_id' in df.columns:
                    sample_ids = df['patient_id'].head(3).tolist()
                    print(f"   ✅ {data_type}: patient_id present (e.g., {sample_ids})")
                else:
                    print(f"   ⚠ {data_type}: NO patient_id column!")
                    print(f"      Available columns: {list(df.columns)[:5]}...")
        
        # Check for common patients
        print("\n🔍 Checking for common patients...")
        patient_sets = {}
        for data_type, df in data_dict.items():
            if df is not None and 'patient_id' in df.columns:
                patient_sets[data_type] = set(df['patient_id'].astype(str))
        
        if len(patient_sets) >= 2:
            # Find intersection
            common_patients = set.intersection(*patient_sets.values())
            print(f"   Common patients across all datasets: {len(common_patients)}")
            
            # Show sample of common patients
            if len(common_patients) > 0:
                print(f"   Sample common patients: {list(common_patients)[:3]}")
        else:
            print("   ⚠ Not enough datasets with patient_id for comparison")
    
    def find_common_patients(self, data_dict):
        """Find patients present in all data types - ENHANCED VERSION"""
        print("\n" + "="*80)
        print("STEP 3: Finding Common Patients Across Data Types")
        print("="*80)
        
        patient_sets = {}
        datasets_with_patients = []
        
        for data_type, df in data_dict.items():
            if df is not None and 'patient_id' in df.columns:
                # Ensure patient_id is string for consistent comparison
                patients = set(df['patient_id'].astype(str).unique())
                patient_sets[data_type] = patients
                datasets_with_patients.append(data_type)
                print(f"\n{data_type.upper()}:")
                print(f"   - Total patients: {len(patients)}")
                print(f"   - Sample IDs: {list(patients)[:3]}")
            else:
                print(f"\n{data_type.upper()}:")
                if df is None:
                    print(f"   - Data not loaded")
                else:
                    print(f"   - No patient_id column found")
                    print(f"     Available columns: {list(df.columns)[:5]}...")
        
        # Find intersection of data types that have patient_id
        if len(datasets_with_patients) > 0:
            valid_sets = [patient_sets[dt] for dt in datasets_with_patients]
            
            if len(valid_sets) > 1:
                common_patients = set.intersection(*valid_sets)
            else:
                common_patients = valid_sets[0]
            
            print(f"\n{'='*80}")
            print(f"COMMON PATIENTS ACROSS {len(datasets_with_patients)} DATA TYPES: {len(common_patients)}")
            print(f"{'='*80}")
            
            if len(common_patients) > 0:
                print(f"Sample common patients: {list(common_patients)[:5]}")
            
            # Show pairwise overlaps
            print("\nPairwise overlaps:")
            for i, dtype1 in enumerate(datasets_with_patients):
                for dtype2 in datasets_with_patients[i+1:]:
                    overlap = len(patient_sets[dtype1] & patient_sets[dtype2])
                    print(f"   {dtype1} ∩ {dtype2}: {overlap} patients")
            
            return common_patients
        else:
            print("\n⚠ No patient ID column found in any loaded data")
            return set()
    
    def integrate_by_patient(self, data_dict, common_patients):
        """Integrate all data types by patient ID - COMPATIBLE VERSION"""
        print("\n" + "="*80)
        print("STEP 4: Integrating Data by Patient ID")
        print("="*80)
        
        if len(common_patients) == 0:
            print("⚠ No common patients found!")
            return None
        
        # Convert common_patients to list for pandas operations
        common_patients_list = list(common_patients)
        
        # Start with clinical data (base) - handle different patient_id formats
        if 'clinical' in data_dict and data_dict['clinical'] is not None:
            # Ensure patient_id is string for comparison
            clinical_df = data_dict['clinical'].copy()
            clinical_df['patient_id'] = clinical_df['patient_id'].astype(str)
            
            integrated = clinical_df[
                clinical_df['patient_id'].isin(common_patients_list)
            ].copy()
            print(f"\nStarting with clinical data: {integrated.shape}")
        else:
            print("⚠ Clinical data not available. Creating base from patient IDs...")
            integrated = pd.DataFrame({'patient_id': common_patients_list})
        
        # Merge CNV features - CNV data is already at patient level
        if 'cnv' in data_dict and data_dict['cnv'] is not None:
            cnv_df = data_dict['cnv'].copy()
            cnv_df['patient_id'] = cnv_df['patient_id'].astype(str)
            
            cnv_filtered = cnv_df[
                cnv_df['patient_id'].isin(common_patients_list)
            ]
            
            if len(cnv_filtered) > 0:
                # Remove duplicate columns before merge (except patient_id)
                cnv_cols = ['patient_id'] + [col for col in cnv_filtered.columns 
                                           if col not in integrated.columns and col != 'patient_id']
                cnv_filtered = cnv_filtered[cnv_cols]
                
                integrated = integrated.merge(cnv_filtered, on='patient_id', how='left')
                print(f"After CNV merge: {integrated.shape}")
            else:
                print("⚠ No CNV data for common patients")
        
        # For RNA-Seq and Proteomics, handle sample-level data
        # Average multiple samples per patient
        
        # Merge RNA-Seq
        if 'rnaseq' in data_dict and data_dict['rnaseq'] is not None:
            rnaseq_df = data_dict['rnaseq'].copy()
            rnaseq_df['patient_id'] = rnaseq_df['patient_id'].astype(str)
            
            rnaseq_filtered = rnaseq_df[
                rnaseq_df['patient_id'].isin(common_patients_list)
            ]
            
            if len(rnaseq_filtered) > 0:
                # Get gene columns (exclude ID columns)
                gene_cols = [col for col in rnaseq_filtered.columns 
                            if col not in ['patient_id', 'sample_id']]
                
                # Average across samples for each patient
                rnaseq_patient = rnaseq_filtered.groupby('patient_id')[gene_cols].mean().reset_index()
                
                # Add prefix to avoid column name conflicts
                rename_dict = {col: f'gene_{col}' for col in gene_cols}
                rnaseq_patient = rnaseq_patient.rename(columns=rename_dict)
                
                integrated = integrated.merge(rnaseq_patient, on='patient_id', how='left')
                print(f"After RNA-Seq merge: {integrated.shape}")
            else:
                print("⚠ No RNA-Seq data for common patients")
        
        # Merge Proteomics
        if 'proteomics' in data_dict and data_dict['proteomics'] is not None:
            proteomics_df = data_dict['proteomics'].copy()
            proteomics_df['patient_id'] = proteomics_df['patient_id'].astype(str)
            
            proteomics_filtered = proteomics_df[
                proteomics_df['patient_id'].isin(common_patients_list)
            ]
            
            if len(proteomics_filtered) > 0:
                # Get protein columns
                protein_cols = [col for col in proteomics_filtered.columns 
                               if col not in ['patient_id', 'sample_id']]
                
                # Average across samples for each patient
                proteomics_patient = proteomics_filtered.groupby('patient_id')[protein_cols].mean().reset_index()
                
                # Add prefix
                rename_dict = {col: f'protein_{col}' for col in protein_cols}
                proteomics_patient = proteomics_patient.rename(columns=rename_dict)
                
                integrated = integrated.merge(proteomics_patient, on='patient_id', how='left')
                print(f"After Proteomics merge: {integrated.shape}")
            else:
                print("⚠ No Proteomics data for common patients")
        
        print(f"\n✅ Final integrated dataset: {integrated.shape}")
        print(f"   - Patients: {len(integrated)}")
        print(f"   - Total features: {integrated.shape[1] - 1}")
        
        return integrated
    
    def assess_data_quality(self, integrated_df):
        """Assess data quality and missing values"""
        print("\n" + "="*80)
        print("STEP 5: Data Quality Assessment")
        print("="*80)
        
        # Calculate missing values
        missing_pct = (integrated_df.isnull().sum() / len(integrated_df)) * 100
        missing_df = pd.DataFrame({
            'column': missing_pct.index,
            'missing_percent': missing_pct.values
        }).sort_values('missing_percent', ascending=False)
        
        print(f"\nColumns with >50% missing data:")
        high_missing = missing_df[missing_df['missing_percent'] > 50]
        if len(high_missing) > 0:
            print(high_missing.head(10))
            print(f"   Total features with >50% missing: {len(high_missing)}")
        else:
            print("   None! All columns have <50% missing data.")
        
        # Overall data quality
        print(f"\nOverall Data Quality:")
        print(f"   - Total features: {len(integrated_df.columns)}")
        print(f"   - Features with <20% missing: {(missing_df['missing_percent'] < 20).sum()}")
        print(f"   - Features with <10% missing: {(missing_df['missing_percent'] < 10).sum()}")
        print(f"   - Complete features (0% missing): {(missing_df['missing_percent'] == 0).sum()}")
        
        # Save missing value report
        missing_file = self.output_dir / "data_quality_missing_values.csv"
        missing_df.to_csv(missing_file, index=False)
        print(f"\n💾 Saved missing value report: {missing_file}")
        
        return missing_df
    
    def create_clean_dataset(self, integrated_df, max_missing_pct=20):
        """Create clean dataset by removing high-missing features"""
        print("\n" + "="*80)
        print("STEP 6: Creating Clean Dataset")
        print("="*80)
        
        print(f"\nRemoving features with >{max_missing_pct}% missing data...")
        
        # Calculate missing percentages
        missing_pct = (integrated_df.isnull().sum() / len(integrated_df)) * 100
        
        # Keep columns with acceptable missing data
        cols_to_keep = missing_pct[missing_pct <= max_missing_pct].index.tolist()
        
        # Always keep patient_id and target variables
        essential_cols = ['patient_id', 'has_metastasis', 'metastasis_status']
        for col in essential_cols:
            if col in integrated_df.columns and col not in cols_to_keep:
                cols_to_keep.append(col)
        
        clean_df = integrated_df[cols_to_keep].copy()
        
        print(f"\n✅ Clean dataset created:")
        print(f"   - Original features: {integrated_df.shape[1]}")
        print(f"   - Retained features: {clean_df.shape[1]}")
        print(f"   - Removed features: {integrated_df.shape[1] - clean_df.shape[1]}")
        
        # Remove patients with missing target variable
        if 'has_metastasis' in clean_df.columns:
            before = len(clean_df)
            clean_df = clean_df[clean_df['has_metastasis'].notna()].copy()
            after = len(clean_df)
            removed = before - after
            if removed > 0:
                print(f"\n   - Removed {removed} patients with missing metastasis status")
            print(f"   - Final patient count: {after}")
        
        return clean_df
    
    def create_feature_summary(self, integrated_df):
        """Create summary of feature types"""
        print("\n" + "="*80)
        print("STEP 7: Feature Summary")
        print("="*80)
        
        feature_types = {
            'clinical': [],
            'cnv': [],
            'gene_expression': [],
            'protein_expression': []
        }
        
        for col in integrated_df.columns:
            if col == 'patient_id':
                continue
            elif col.startswith('gene_'):
                feature_types['gene_expression'].append(col)
            elif col.startswith('protein_'):
                feature_types['protein_expression'].append(col)
            elif col.startswith('cnv_') or any(cnv_term in col.lower() for cnv_term in ['cnv', 'amp', 'del', 'segment', 'chr']):
                feature_types['cnv'].append(col)
            else:
                feature_types['clinical'].append(col)
        
        print("\nFeature breakdown:")
        total_features = 0
        for ftype, features in feature_types.items():
            print(f"   {ftype.upper()}: {len(features)} features")
            total_features += len(features)
        
        print(f"   TOTAL: {total_features} features")
        
        # Save feature summary
        feature_summary = []
        for ftype, features in feature_types.items():
            for feature in features:
                feature_summary.append({
                    'feature_name': feature,
                    'feature_type': ftype,
                    'missing_pct': (integrated_df[feature].isnull().sum() / len(integrated_df)) * 100
                })
        
        summary_df = pd.DataFrame(feature_summary)
        summary_file = self.output_dir / "feature_summary.csv"
        summary_df.to_csv(summary_file, index=False)
        print(f"\n💾 Saved feature summary: {summary_file}")
        
        return feature_types
    
    def run_integration(self):
        """Run complete data integration pipeline"""
        print("\n" + "="*80)
        print("MULTI-OMICS DATA INTEGRATION PIPELINE")
        print("="*80)
        
        # Step 1: Load all data
        data_dict = self.load_all_processed_data()
        
        # Step 2: Analyze compatibility
        self.analyze_data_compatibility(data_dict)
        
        # Step 3: Find common patients
        common_patients = self.find_common_patients(data_dict)
        
        if len(common_patients) == 0:
            print("\n⚠ No common patients found. Cannot integrate data.")
            return None
        
        # Step 4: Integrate by patient
        integrated_df = self.integrate_by_patient(data_dict, common_patients)
        
        if integrated_df is None:
            return None
        
        # Save raw integrated data
        raw_file = self.output_dir / "integrated_raw.csv"
        integrated_df.to_csv(raw_file, index=False)
        print(f"\n💾 Saved raw integrated data: {raw_file}")
        
        # Step 5: Assess quality
        missing_report = self.assess_data_quality(integrated_df)
        
        # Step 6: Create clean dataset
        clean_df = self.create_clean_dataset(integrated_df, max_missing_pct=20)
        
        # Save clean data
        clean_file = self.output_dir / "integrated_clean.csv"
        clean_df.to_csv(clean_file, index=False)
        print(f"💾 Saved clean integrated data: {clean_file}")
        
        # Step 7: Feature summary
        feature_types = self.create_feature_summary(clean_df)
        
        print("\n" + "="*80)
        print("✅ DATA INTEGRATION COMPLETE!")
        print("="*80)
        
        # Print final summary
        print("\n" + "="*80)
        print("FINAL INTEGRATION SUMMARY")
        print("="*80)
        print(f"\n📊 Dataset Statistics:")
        print(f"   - Total patients: {len(clean_df)}")
        print(f"   - Total features: {clean_df.shape[1] - 1}")
        
        if 'has_metastasis' in clean_df.columns:
            print(f"\n🎯 Target Variable (Metastasis):")
            metastasis_counts = clean_df['has_metastasis'].value_counts()
            print(f"   No metastasis: {metastasis_counts.get(0, 0)}")
            print(f"   With metastasis: {metastasis_counts.get(1, 0)}")
            if len(clean_df) > 0:
                print(f"   Metastasis rate: {clean_df['has_metastasis'].mean()*100:.1f}%")
        
        return clean_df


def main():
    """Main execution"""
    print("\n🔗 Starting Multi-Omics Data Integration...\n")
    
    integrator = DataIntegrator(
        processed_dir="data/processed",
        output_dir="data/processed"
    )
    
    integrated_data = integrator.run_integration()
    
    if integrated_data is not None:
        print("\n✅ SUCCESS! Integrated dataset ready for analysis.")
        print("\nOutput files created:")
        print("  1. data/processed/integrated_raw.csv")
        print("  2. data/processed/integrated_clean.csv")
        print("  3. data/processed/data_quality_missing_values.csv")
        print("  4. data/processed/feature_summary.csv")
        print("\n🚀 Ready for Phase 2: Exploratory Analysis & Feature Engineering!")
    else:
        print("\n⚠ Data integration encountered errors.")


if __name__ == "__main__":
    main()
