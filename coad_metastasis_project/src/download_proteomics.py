#!/usr/bin/env python3
"""
Download TCGA-COAD Proteomics (RPPA) Data from cBioPortal - FIXED VERSION
"""

import pandas as pd
import requests
import os
import json
from pathlib import Path

def download_proteomics_data():
    """
    Download RPPA proteomics data for TCGA-COAD from cBioPortal API
    """
    print("="*80)
    print("Downloading TCGA-COAD Proteomics Data from cBioPortal")
    print("="*80 + "\n")
    
    # Create output directory
    output_dir = Path("data/raw/proteomics")
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # cBioPortal API endpoints
    base_url = "https://www.cbioportal.org/api"
    study_id = "coadread_tcga_pan_can_atlas_2018"
    
    try:
        print("Method 1: Downloading from cBioPortal API...")
        
        # Get protein data
        protein_url = f"{base_url}/studies/{study_id}/protein-data"
        print(f"API URL: {protein_url}")
        
        response = requests.get(protein_url, timeout=60)
        
        if response.status_code == 200:
            protein_data = response.json()
            
            if protein_data:
                # Convert to DataFrame
                df_list = []
                for item in protein_data:
                    row = {
                        'sample_id': item.get('sampleId'),
                        'protein_id': item.get('proteinId'),
                        'value': item.get('value'),
                        'z_score': item.get('zScore')
                    }
                    df_list.append(row)
                
                rppa_data = pd.DataFrame(df_list)
                
                # Pivot to wide format (samples x proteins)
                wide_data = rppa_data.pivot_table(
                    index='sample_id', 
                    columns='protein_id', 
                    values='value'
                ).reset_index()
                
                # Save data
                output_file = output_dir / "tcga_coad_rppa.csv"
                wide_data.to_csv(output_file, index=False)
                
                print(f"✓ Proteomics data downloaded: {wide_data.shape[0]} samples x {wide_data.shape[1]-1} proteins")
                print(f"  Saved to: {output_file}")
                
                # Save summary
                summary = {
                    'total_samples': wide_data.shape[0],
                    'total_proteins': wide_data.shape[1] - 1,
                    'source': 'cBioPortal API'
                }
                pd.DataFrame([summary]).to_csv(output_dir / "proteomics_summary.csv", index=False)
                
                return wide_data
            else:
                print("✗ No protein data returned from API")
                
        else:
            print(f"✗ API request failed (Status: {response.status_code})")
            
    except Exception as e:
        print(f"✗ Error with API method: {e}")
    
    # Method 2: Try alternative approach with clinical data
    try:
        print("\nMethod 2: Alternative approach...")
        
        # Get clinical data to verify study accessibility
        clinical_url = f"{base_url}/studies/{study_id}/clinical-data"
        response = requests.get(clinical_url, timeout=30)
        
        if response.status_code == 200:
            print("✓ Study is accessible via cBioPortal API")
            print("  However, protein data endpoint may require different parameters")
        else:
            print(f"✗ Cannot access study (Status: {response.status_code})")
            
    except Exception as e:
        print(f"✗ Alternative method error: {e}")
    
    # Method 3: Manual download instructions with direct links
    print("\n" + "="*80)
    print("AUTOMATIC DOWNLOAD OPTIONS")
    print("="*80)
    
    print("\nOPTION 1: Download from cBioPortal (Recommended):")
    print("1. Visit: https://www.cbioportal.org/study/summary?id=coadread_tcga_pan_can_atlas_2018")
    print("2. Click 'Download Data' button")
    print("3. Select:")
    print("   - Data Type: 'Protein/phosphoprotein level (RPPA)'")
    print("   - Molecular Profile: 'Protein levels (RPPA)'")
    print("4. Save as: data/raw/proteomics/tcga_coad_rppa.csv")
    
    print("\nOPTION 2: Direct download links (try these):")
    print("• RPPA Data: https://cbioportal-datahub.s3.amazonaws.com/coadread_tcga_pan_can_atlas_2018.tar.gz")
    print("• Extract the tar.gz and look for RPPA data files")
    
    print("\nOPTION 3: Use TCGA data portal:")
    print("• Visit: https://portal.gdc.cancer.gov/projects/TCGA-COAD")
    print("• Filter by 'Proteome Profiling' data category")
    print("• Download RPPA data files")
    print("="*80)
    
    # Create a sample template file
    try:
        sample_data = pd.DataFrame({
            'sample_id': ['TCGA-AA-0001', 'TCGA-AA-0002', 'TCGA-AA-0003'],
            'protein_1': [0.5, -0.2, 1.2],
            'protein_2': [-1.1, 0.8, 0.1],
            'protein_3': [0.3, -0.5, 0.9]
        })
        sample_file = output_dir / "proteomics_template.csv"
        sample_data.to_csv(sample_file, index=False)
        print(f"\n✓ Created template file: {sample_file}")
        print("  Use this as reference for manual data formatting")
    except Exception as e:
        print(f"✗ Could not create template: {e}")
    
    return None

def check_existing_proteomics():
    """Check if proteomics data already exists"""
    proteomics_file = Path("data/raw/proteomics/tcga_coad_rppa.csv")
    if proteomics_file.exists():
        data = pd.read_csv(proteomics_file)
        print(f"✓ Proteomics data already exists: {data.shape[0]} samples x {data.shape[1]-1} proteins")
        return data
    return None

if __name__ == "__main__":
    # Check if data already exists
    existing_data = check_existing_proteomics()
    
    if existing_data is None:
        print("No existing proteomics data found. Attempting download...\n")
        download_proteomics_data()
    else:
        print("\nProteomics data already available!")
    
    print("\nProteomics download process complete!")
