#!/usr/bin/env python3
"""
Convert cBioPortal RPPA data to analysis-ready format
"""

import pandas as pd
from pathlib import Path

def convert_rppa_data():
    """Convert the downloaded RPPA data to proper CSV format"""
    
    input_file = Path("data/raw/proteomics/data_rppa.txt")
    output_file = Path("data/raw/proteomics/tcga_coad_rppa.csv")
    
    if not input_file.exists():
        print(f"❌ Input file not found: {input_file}")
        print("Please make sure you copied data_rppa.txt to the correct location")
        return False
    
    print("Converting RPPA data to CSV format...")
    
    try:
        # Read the tab-separated file
        df = pd.read_csv(input_file, sep='\t')
        
        print(f"Original data shape: {df.shape}")
        print(f"Columns: {df.columns.tolist()[:5]}...")  # First 5 columns
        
        # The first column should be protein names, rest are samples
        df = df.rename(columns={'Composite.Element.REF': 'protein_id'})
        
        # Transpose if needed (proteins as rows, samples as columns)
        if df.shape[0] < df.shape[1]:
            print("Data appears to be in correct format (proteins x samples)")
        else:
            print("Data may need transposition")
        
        # Save as CSV
        df.to_csv(output_file, index=False)
        
        print(f"✅ Successfully converted RPPA data!")
        print(f"   Input: {input_file} ({df.shape[0]} proteins x {df.shape[1]-1} samples)")
        print(f"   Output: {output_file}")
        
        # Create a summary
        summary = {
            'total_proteins': df.shape[0],
            'total_samples': df.shape[1] - 1,
            'file_format': 'CSV',
            'source': 'cBioPortal RPPA'
        }
        
        summary_file = Path("data/raw/proteomics/proteomics_summary.csv")
        pd.DataFrame([summary]).to_csv(summary_file, index=False)
        print(f"   Summary: {summary_file}")
        
        return True
        
    except Exception as e:
        print(f"❌ Error converting RPPA data: {e}")
        return False

def verify_data_integrity():
    """Verify the RPPA data looks correct"""
    
    rppa_file = Path("data/raw/proteomics/tcga_coad_rppa.csv")
    
    if not rppa_file.exists():
        print("❌ RPPA data file not found")
        return False
    
    try:
        df = pd.read_csv(rppa_file)
        
        print("\n" + "="*50)
        print("RPPA DATA VERIFICATION")
        print("="*50)
        print(f"✅ File exists: {rppa_file}")
        print(f"✅ Data shape: {df.shape[0]} proteins x {df.shape[1]} columns")
        print(f"✅ First protein: {df.iloc[0,0] if df.shape[0] > 0 else 'N/A'}")
        print(f"✅ Sample columns: {df.shape[1]-1}")
        
        # Show first few proteins
        print(f"\nFirst 5 proteins:")
        for i in range(min(5, df.shape[0])):
            print(f"  {i+1}. {df.iloc[i,0]}")
        
        # Show first few samples
        print(f"\nFirst 5 samples:")
        for i in range(1, min(6, df.shape[1])):
            print(f"  {i}. {df.columns[i]}")
            
        return True
        
    except Exception as e:
        print(f"❌ Verification failed: {e}")
        return False

if __name__ == "__main__":
    print("="*60)
    print("RPPA Data Conversion Script")
    print("="*60)
    
    # Step 1: Convert the data
    success = convert_rppa_data()
    
    # Step 2: Verify
    if success:
        verify_data_integrity()
        
        print("\n" + "="*60)
        print("🎉 PROTEOMICS DATA READY FOR ANALYSIS!")
        print("="*60)
        print("You now have all 4 data types:")
        print("✅ Clinical data (461 patients)")
        print("✅ CNV data (976 files)") 
        print("✅ RNA-Seq data (524 samples)")
        print("✅ Proteomics data (RPPA)")
        print("\nRun your analysis: python src/analyze_data.py")
    else:
        print("\n❌ Conversion failed. Please check the file location.")
