#!/usr/bin/env python3
"""
CNV Preprocessing Using Pre-Generated Mapping File
Uses the mapping file created during R download
"""

import pandas as pd
import numpy as np
from pathlib import Path
from tqdm import tqdm
import warnings
warnings.filterwarnings('ignore')

def load_cnv_mapping():
    """Load the CNV file-to-patient mapping created during download"""
    mapping_file = Path("data/processed/cnv/cnv_file_to_patient_mapping.csv")
    
    if not mapping_file.exists():
        print("⚠ CNV mapping file not found!")
        print("Please run the R download script first: Rscript src/download_tcga_with_mapping.R")
        return None
    
    mapping = pd.read_csv(mapping_file)
    print(f"✅ Loaded CNV mapping: {len(mapping)} files")
    print(f"   Unique patients: {mapping['patient_id'].nunique()}")
    
    return mapping

def process_cnv_with_mapping():
    """Process CNV files using the pre-generated mapping"""
    print("="*80)
    print("CNV PREPROCESSING WITH MAPPING")
    print("="*80)
    
    # Load mapping
    mapping = load_cnv_mapping()
    if mapping is None:
        return None
    
    # Find CNV directory
    cnv_base = Path("data/raw/cnv")
    
    # Process each file using the mapping
    all_segments = []
    processed_count = 0
    
    print("\nProcessing CNV files using mapping...")
    
    for idx, row in tqdm(mapping.iterrows(), total=len(mapping), desc="Processing"):
        file_id = row['file_id']
        patient_id = row['patient_id']
        sample_id = row['sample_id']
        
        # Find the file (it's in a subdirectory named by file_id)
        file_path = list(cnv_base.rglob(f"{file_id}/*.txt"))
        
        if len(file_path) == 0:
            continue
        
        file_path = file_path[0]
        
        try:
            # Read CNV segment file
            df = pd.read_csv(file_path, sep='\t', comment='#')
            
            # Add patient ID from mapping
            df['patient_id'] = patient_id
            df['sample_id'] = sample_id
            df['file_id'] = file_id
            
            # Standardize column names
            df.columns = df.columns.str.lower().str.replace(' ', '_')
            
            all_segments.append(df)
            processed_count += 1
            
        except Exception as e:
            continue
    
    print(f"\n✅ Processed {processed_count} CNV files")
    
    if len(all_segments) == 0:
        print("⚠ No CNV data processed!")
        return None
    
    # Combine all segments
    combined_cnv = pd.concat(all_segments, ignore_index=True)
    
    print(f"\n✅ Combined CNV data:")
    print(f"   - Total segments: {len(combined_cnv):,}")
    print(f"   - Unique patients: {combined_cnv['patient_id'].nunique()}")
    
    # Show sample patient IDs
    print(f"\nSample patient IDs:")
    for i, pid in enumerate(combined_cnv['patient_id'].unique()[:10], 1):
        print(f"   {i}. {pid}")
    
    # Classify CNV events
    print("\n" + "="*80)
    print("Classifying CNV Events")
    print("="*80)
    
    combined_cnv['cnv_type'] = 'neutral'
    combined_cnv.loc[combined_cnv['segment_mean'] > 0.3, 'cnv_type'] = 'amplification'
    combined_cnv.loc[combined_cnv['segment_mean'] < -0.3, 'cnv_type'] = 'deletion'
    
    print("\nCNV Classification:")
    print(combined_cnv['cnv_type'].value_counts())
    
    # Create patient-level features
    print("\n" + "="*80)
    print("Creating Patient-Level Features")
    print("="*80)
    
    patient_features = []
    
    for patient_id in tqdm(combined_cnv['patient_id'].unique(), desc="Aggregating"):
        patient_data = combined_cnv[combined_cnv['patient_id'] == patient_id]
        
        features = {
            'patient_id': patient_id,
            'total_segments': len(patient_data),
            'amplifications': (patient_data['cnv_type'] == 'amplification').sum(),
            'deletions': (patient_data['cnv_type'] == 'deletion').sum(),
            'neutral_segments': (patient_data['cnv_type'] == 'neutral').sum(),
            'amp_rate': 0,
            'del_rate': 0,
            'cnv_burden': 0,
            'mean_segment_mean': patient_data['segment_mean'].mean(),
            'median_segment_mean': patient_data['segment_mean'].median()
        }
        
        if features['total_segments'] > 0:
            features['amp_rate'] = features['amplifications'] / features['total_segments']
            features['del_rate'] = features['deletions'] / features['total_segments']
        
        features['cnv_burden'] = features['amplifications'] + features['deletions']
        
        patient_features.append(features)
    
    patient_features_df = pd.DataFrame(patient_features)
    
    # Save results
    output_dir = Path("data/processed/cnv")
    output_dir.mkdir(parents=True, exist_ok=True)
    
    combined_cnv.to_csv(output_dir / "cnv_segments_combined.csv", index=False)
    patient_features_df.to_csv(output_dir / "cnv_features_patient.csv", index=False)
    
    print(f"\n✅ Saved CNV features for {len(patient_features_df)} patients")
    
    return patient_features_df

def verify_overlap():
    """Verify patient overlap with mapping file"""
    print("\n" + "="*80)
    print("VERIFYING PATIENT OVERLAP")
    print("="*80)
    
    # Load patient availability summary
    avail_file = Path("data/processed/cnv/patient_data_availability.csv")
    
    if avail_file.exists():
        availability = pd.read_csv(avail_file)
        
        print("\nData availability summary:")
        print(f"   Total patients: {len(availability)}")
        print(f"   With clinical: {availability['has_clinical'].sum()}")
        print(f"   With CNV: {availability['has_cnv'].sum()}")
        print(f"   With RNA-Seq: {availability['has_rnaseq'].sum()}")
        print(f"   With ALL data: {availability['has_all_three'].sum()}")
        
        return availability['has_all_three'].sum()
    
    return 0

def main():
    """Main execution"""
    print("\n🔧 CNV Preprocessing with Mapping File\n")
    
    result = process_cnv_with_mapping()
    
    if result is not None:
        common_count = verify_overlap()
        
        if common_count > 0:
            print("\n" + "="*80)
            print(f"🎉 SUCCESS! {common_count} patients with complete data")
            print("="*80)
            print("\nNext: Run other preprocessing scripts, then integration")
        else:
            print("\n⚠ Check mapping files")

if __name__ == "__main__":
    main()
