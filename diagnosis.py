#!/usr/bin/env python3
"""
Diagnose Patient ID Formats Across All Data Types
Identify why IDs are not matching - UPDATED WITH SUBDIRECTORIES
"""

import pandas as pd
import numpy as np
from pathlib import Path
from glob import glob
import os

def check_clinical_ids():
    """Check clinical patient IDs"""
    print("="*80)
    print("CLINICAL DATA - Patient IDs")
    print("="*80)
    
    # Check both raw and processed locations
    clinical_files = [
        Path("data/raw/clinical/tcga_coad_clinical.csv"),
        Path("data/processed/clinical/clinical_processed.csv")
    ]
    
    for clinical_file in clinical_files:
        print(f"\nChecking: {clinical_file}")
        if clinical_file.exists():
            clinical = pd.read_csv(clinical_file)
            
            # Find ID columns
            id_cols = [col for col in clinical.columns if 'id' in col.lower() or 'submitter' in col.lower() or 'patient' in col.lower()]
            
            print(f"  ID-related columns found:")
            for col in id_cols:
                print(f"     - {col}")
                if len(clinical) > 0:
                    print(f"       Sample: {clinical[col].iloc[0]}")
            
            # Most common is submitter_id or patient_id
            for id_col in ['patient_id', 'submitter_id', 'bcr_patient_barcode']:
                if id_col in clinical.columns:
                    sample_ids = clinical[id_col].head(10)
                    print(f"\n  First 10 {id_col}:")
                    for i, pid in enumerate(sample_ids, 1):
                        print(f"     {i}. {pid} (length: {len(str(pid))})")
                    
                    return clinical[id_col].tolist()
    
    print("  ⚠ No clinical data found!")
    return []

def check_rnaseq_ids():
    """Check RNA-Seq sample IDs"""
    print("\n" + "="*80)
    print("RNA-SEQ DATA - Sample IDs")
    print("="*80)
    
    # Check both raw and processed locations
    rnaseq_files = [
        Path("data/raw/rnaseq/gene_expression_counts.csv"),
        Path("data/processed/rnaseq/rnaseq_ml_ready.csv")
    ]
    
    for rnaseq_file in rnaseq_files:
        print(f"\nChecking: {rnaseq_file}")
        if rnaseq_file.exists():
            rnaseq = pd.read_csv(rnaseq_file, nrows=5)
            
            # Get sample columns
            if 'patient_id' in rnaseq.columns:
                # Processed format
                sample_cols = rnaseq['patient_id'].tolist()
                print(f"  Found patient_id column")
            else:
                # Raw format - get column names (all except gene_id)
                sample_cols = [col for col in rnaseq.columns if col != 'gene_id']
            
            print(f"  Total samples: {len(sample_cols)}")
            print(f"\n  First 10 sample IDs:")
            for i, sid in enumerate(sample_cols[:10], 1):
                sid_str = str(sid)
                print(f"     {i}. {sid_str} (length: {len(sid_str)})")
                # Show patient ID extraction
                if len(sid_str) >= 12:
                    patient_id = sid_str[:12]
                    print(f"        → Patient ID: {patient_id}")
            
            return sample_cols
    
    print("  ⚠ No RNA-Seq data found!")
    return []

def check_proteomics_ids():
    """Check proteomics sample IDs"""
    print("\n" + "="*80)
    print("PROTEOMICS DATA - Sample IDs")
    print("="*80)
    
    # Check both raw and processed locations
    prot_files = [
        Path("data/raw/proteomics/tcga_coad_rppa.csv"),
        Path("data/processed/proteomics/proteomics_ml_ready.csv")
    ]
    
    for prot_file in prot_files:
        print(f"\nChecking: {prot_file}")
        if prot_file.exists():
            prot = pd.read_csv(prot_file, nrows=5)
            
            # Get sample columns
            if 'patient_id' in prot.columns:
                # Processed format
                sample_cols = prot['patient_id'].tolist()
                print(f"  Found patient_id column")
            else:
                # Raw format - get column names (all except first column)
                sample_cols = [col for col in prot.columns if col != prot.columns[0]]
            
            print(f"  Total samples: {len(sample_cols)}")
            print(f"\n  First 10 sample IDs:")
            for i, sid in enumerate(sample_cols[:10], 1):
                sid_str = str(sid)
                print(f"     {i}. {sid_str} (length: {len(sid_str)})")
                # Show patient ID extraction
                if len(sid_str) >= 12:
                    patient_id = sid_str[:12]
                    print(f"        → Patient ID: {patient_id}")
            
            return sample_cols
    
    print("  ⚠ No proteomics data found!")
    return []

def check_cnv_ids():
    """Check CNV file naming and content"""
    print("\n" + "="*80)
    print("CNV DATA - File Structure and IDs")
    print("="*80)
    
    # Check raw CNV files
    cnv_dir = Path("data/raw/cnv/TCGA-COAD/Copy_Number_Variation/Masked_Copy_Number_Segment")
    print(f"\nChecking raw CNV files in: {cnv_dir}")
    
    # Find CNV files
    cnv_files = list(cnv_dir.rglob("*.txt")) + list(cnv_dir.rglob("*.seg"))
    cnv_files = [f for f in cnv_files if 'nocnv' in str(f) or 'grch38.seg' in str(f)]
    
    print(f"  Total CNV files found: {len(cnv_files)}")
    
    if len(cnv_files) > 0:
        print(f"\n  First 5 file paths:")
        for i, f in enumerate(cnv_files[:5], 1):
            print(f"\n  {i}. {f.name}")
            print(f"     Full path: {f}")
            
            # Try to read the file
            try:
                df = pd.read_csv(f, sep='\t', comment='#', nrows=3)
                print(f"     Columns: {df.columns.tolist()}")
                
                if 'Sample' in df.columns:
                    sample_id = df['Sample'].iloc[0]
                    print(f"     Sample ID from file: {sample_id}")
                    print(f"     Patient ID (first 12 chars): {str(sample_id)[:12]}")
                
                # Try to extract from filename
                filename = str(f.name)
                parts = filename.split('.')
                for part in parts:
                    if 'TCGA' in part:
                        print(f"     TCGA ID from filename: {part}")
                        break
                
            except Exception as e:
                print(f"     Error reading file: {e}")
    
    return cnv_files

def check_processed_cnv():
    """Check processed CNV patient IDs"""
    print("\n" + "="*80)
    print("PROCESSED CNV DATA - Patient IDs")
    print("="*80)
    
    # Check processed CNV files
    cnv_files = [
        Path("data/processed/cnv/cnv_features_patient.csv"),
        Path("data/processed/cnv/cnv_segments_combined.csv")
    ]
    
    for cnv_file in cnv_files:
        print(f"\nChecking: {cnv_file}")
        if cnv_file.exists():
            cnv = pd.read_csv(cnv_file)
            
            # Find patient ID column
            id_cols = [col for col in cnv.columns if 'patient' in col.lower() or 'sample' in col.lower()]
            
            print(f"  ID columns found: {id_cols}")
            
            for id_col in id_cols:
                if id_col in cnv.columns:
                    print(f"\n  Total patients in {cnv_file.name}: {len(cnv)}")
                    print(f"  First 10 {id_col}:")
                    for i, pid in enumerate(cnv[id_col].head(10), 1):
                        pid_str = str(pid)
                        print(f"     {i}. {pid_str} (length: {len(pid_str)})")
                    
                    return cnv[id_col].tolist()
    
    print("  ⚠ No processed CNV files found!")
    return []

def check_all_processed_data():
    """Check all processed data for patient IDs"""
    print("\n" + "="*80)
    print("ALL PROCESSED DATA - Patient ID Summary")
    print("="*80)
    
    data_types = {
        'clinical': 'clinical/clinical_processed.csv',
        'cnv': 'cnv/cnv_features_patient.csv', 
        'rnaseq': 'rnaseq/rnaseq_ml_ready.csv',
        'proteomics': 'proteomics/proteomics_ml_ready.csv'
    }
    
    all_patient_ids = {}
    
    for data_type, file_path in data_types.items():
        full_path = Path("data/processed") / file_path
        print(f"\n{data_type.upper()}: {full_path}")
        
        if full_path.exists():
            df = pd.read_csv(full_path)
            
            # Find patient ID column
            id_cols = [col for col in df.columns if 'patient' in col.lower()]
            
            if id_cols:
                patient_col = id_cols[0]
                patient_ids = df[patient_col].dropna().unique()
                all_patient_ids[data_type] = set([str(pid)[:12] for pid in patient_ids])
                
                print(f"  ✅ Found {len(patient_ids)} patient IDs")
                print(f"  Sample IDs: {list(patient_ids)[:3]}")
            else:
                print(f"  ⚠ No patient_id column found!")
                print(f"  Available columns: {df.columns.tolist()}")
        else:
            print(f"  ⚠ File not found!")
    
    return all_patient_ids

def compare_ids(all_patient_ids):
    """Compare ID formats across all data types"""
    print("\n" + "="*80)
    print("ID FORMAT COMPARISON")
    print("="*80)
    
    print("\nPatient Counts by Data Type:")
    for data_type, patient_ids in all_patient_ids.items():
        print(f"   {data_type.upper()}: {len(patient_ids)} patients")
    
    print("\nOverlaps:")
    data_types = list(all_patient_ids.keys())
    
    for i, dtype1 in enumerate(data_types):
        for dtype2 in data_types[i+1:]:
            if dtype1 in all_patient_ids and dtype2 in all_patient_ids:
                overlap = len(all_patient_ids[dtype1] & all_patient_ids[dtype2])
                print(f"   {dtype1} ∩ {dtype2}: {overlap} patients")
    
    # Find common patients across all data types
    if len(all_patient_ids) > 0:
        common_patients = set.intersection(*all_patient_ids.values())
        print(f"\nCommon patients across ALL data types: {len(common_patients)}")
        
        if len(common_patients) > 0:
            print(f"Sample common patients: {list(common_patients)[:5]}")
        else:
            print("\n⚠ NO COMMON PATIENTS FOUND!")
            print("\nSample IDs by data type:")
            for data_type, patient_ids in all_patient_ids.items():
                if len(patient_ids) > 0:
                    print(f"   {data_type}: {list(patient_ids)[:3]}")

def main():
    """Run diagnostics"""
    print("\n" + "="*80)
    print("PATIENT ID DIAGNOSTIC TOOL")
    print("="*80 + "\n")
    
    # Check each data type in detail
    clinical_ids = check_clinical_ids()
    rnaseq_ids = check_rnaseq_ids()
    prot_ids = check_proteomics_ids()
    cnv_files = check_cnv_ids()
    cnv_ids = check_processed_cnv()
    
    # Check all processed data together
    all_patient_ids = check_all_processed_data()
    
    # Compare
    compare_ids(all_patient_ids)
    
    print("\n" + "="*80)
    print("DIAGNOSIS COMPLETE")
    print("="*80)
    
    # Summary and recommendations
    if all_patient_ids:
        total_common = len(set.intersection(*all_patient_ids.values())) if len(all_patient_ids) > 1 else 0
        print(f"\nSUMMARY:")
        print(f"  Data types with patient IDs: {len(all_patient_ids)}")
        print(f"  Common patients: {total_common}")
        
        if total_common == 0:
            print(f"\n⚠ PROBLEM: No common patients found!")
            print(f"  This is why integration is failing.")
            print(f"\nRECOMMENDATIONS:")
            print(f"  1. Check if CNV patient IDs match TCGA format")
            print(f"  2. Verify all preprocessing scripts extract patient_id correctly")
            print(f"  3. Run the ID mapping script to create cross-references")

if __name__ == "__main__":
    main()
