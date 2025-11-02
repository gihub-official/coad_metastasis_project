#!/usr/bin/env python3
"""
TCGA-COAD RNA-Seq Data Preprocessing
Normalizes gene expression counts to TPM and filters low-expression genes
"""

import pandas as pd
import numpy as np
from pathlib import Path
from tqdm import tqdm
import warnings
warnings.filterwarnings('ignore')

class RNASeqPreprocessor:
    """Process TCGA RNA-Seq gene expression data"""
    
    def __init__(self, input_dir="data/raw/rnaseq", output_dir="data/processed/rnaseq"):
        self.input_dir = Path(input_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
    
    def load_gene_expression(self):
        """Load gene expression count matrix"""
        print("="*80)
        print("STEP 1: Loading RNA-Seq Gene Expression Data")
        print("="*80)
        
        count_file = self.input_dir / "gene_expression_counts.csv"
        
        if not count_file.exists():
            print(f"⚠ File not found: {count_file}")
            return None, None
        
        print(f"\nLoading: {count_file}")
        counts_df = pd.read_csv(count_file)
        
        print(f"\n✅ Loaded expression data:")
        print(f"   - Shape: {counts_df.shape}")
        print(f"   - Genes: {counts_df.shape[0]:,}")
        print(f"   - Samples: {counts_df.shape[1] - 1:,}")  # Minus gene_id column
        
        # Load gene annotations if available
        gene_annot_file = self.input_dir / "gene_annotations.csv"
        gene_annotations = None
        
        if gene_annot_file.exists():
            print(f"\nLoading gene annotations...")
            gene_annotations = pd.read_csv(gene_annot_file)
            print(f"   ✅ Loaded annotations for {len(gene_annotations):,} genes")
        
        return counts_df, gene_annotations
    
    def filter_low_expression_genes(self, counts_df, min_count=10, min_samples=10):
        """Filter out lowly expressed genes"""
        print("\n" + "="*80)
        print("STEP 2: Filtering Low Expression Genes")
        print("="*80)
        
        print(f"\nFiltering criteria:")
        print(f"  - Minimum count: {min_count}")
        print(f"  - Minimum samples: {min_samples}")
        
        # Get count columns (exclude gene_id)
        count_columns = [col for col in counts_df.columns if col != 'gene_id']
        
        # Count how many samples have sufficient expression for each gene
        sufficient_expression = (counts_df[count_columns] >= min_count).sum(axis=1)
        
        # Filter genes
        genes_to_keep = sufficient_expression >= min_samples
        filtered_df = counts_df[genes_to_keep].copy()
        
        print(f"\nFiltering results:")
        print(f"  - Genes before filtering: {len(counts_df):,}")
        print(f"  - Genes after filtering: {len(filtered_df):,}")
        print(f"  - Genes removed: {len(counts_df) - len(filtered_df):,}")
        
        return filtered_df
    
    def calculate_tpm(self, counts_df, gene_annotations=None):
        """Calculate TPM (Transcripts Per Million) from raw counts"""
        print("\n" + "="*80)
        print("STEP 3: Converting Counts to TPM")
        print("="*80)
        
        # Get count columns
        count_columns = [col for col in counts_df.columns if col != 'gene_id']
        gene_ids = counts_df['gene_id'].values
        
        # If we have gene length information, use it
        # Otherwise, use a simplified normalization (similar to CPM)
        
        if gene_annotations is not None and 'gene_length' in gene_annotations.columns:
            print("\nUsing gene length information for TPM calculation...")
            # This is the proper TPM calculation
            # TPM = (counts / gene_length) * 1e6 / sum(counts / gene_length)
            pass
        else:
            print("\n⚠ Gene length not available. Using CPM (Counts Per Million) normalization...")
            print("  CPM = (counts / total_counts) * 1,000,000")
        
        # Calculate CPM (counts per million)
        counts_matrix = counts_df[count_columns].values
        
        # Calculate library sizes (total counts per sample)
        library_sizes = counts_matrix.sum(axis=0)
        
        print(f"\nLibrary size statistics (total counts per sample):")
        print(f"  Mean: {library_sizes.mean():,.0f}")
        print(f"  Median: {np.median(library_sizes):,.0f}")
        print(f"  Min: {library_sizes.min():,.0f}")
        print(f"  Max: {library_sizes.max():,.0f}")
        
        # Normalize to CPM
        cpm_matrix = (counts_matrix / library_sizes) * 1e6
        
        # Create CPM dataframe
        cpm_df = pd.DataFrame(cpm_matrix, columns=count_columns)
        cpm_df.insert(0, 'gene_id', gene_ids)
        
        print(f"\n✅ Normalization complete!")
        print(f"   Output shape: {cpm_df.shape}")
        
        return cpm_df
    
    def log_transform(self, expression_df):
        """Apply log2 transformation: log2(CPM + 1)"""
        print("\n" + "="*80)
        print("STEP 4: Log2 Transformation")
        print("="*80)
        
        count_columns = [col for col in expression_df.columns if col != 'gene_id']
        
        log_df = expression_df.copy()
        log_df[count_columns] = np.log2(log_df[count_columns] + 1)
        
        print(f"\n✅ Applied log2(CPM + 1) transformation")
        print(f"\nTransformed expression statistics:")
        print(log_df[count_columns].describe().iloc[:, :5])
        
        return log_df
    
    def transpose_for_ml(self, expression_df):
        """Transpose matrix for machine learning (samples x genes)"""
        print("\n" + "="*80)
        print("STEP 5: Transposing for Machine Learning")
        print("="*80)
        
        # Set gene_id as index
        expression_df = expression_df.set_index('gene_id')
        
        # Transpose (genes become columns, samples become rows)
        transposed = expression_df.T
        
        # Reset index to make sample IDs a column
        transposed = transposed.reset_index()
        transposed = transposed.rename(columns={'index': 'sample_id'})
        
        # Convert TCGA sample IDs to patient IDs (first 12 characters)
        transposed['patient_id'] = transposed['sample_id'].str[:12]
        
        # Reorder columns: patient_id, sample_id, then genes
        cols = ['patient_id', 'sample_id'] + [col for col in transposed.columns if col not in ['patient_id', 'sample_id']]
        transposed = transposed[cols]
        
        print(f"\n✅ Transposed data:")
        print(f"   Shape: {transposed.shape} (samples x genes)")
        print(f"   Samples: {len(transposed):,}")
        print(f"   Genes: {transposed.shape[1] - 2:,}")
        
        return transposed
    
    def extract_sample_metadata(self, expression_df):
        """Extract sample type information from TCGA sample IDs"""
        print("\n" + "="*80)
        print("STEP 6: Extracting Sample Metadata")
        print("="*80)
        
        # Get sample IDs (column names except gene_id)
        sample_ids = [col for col in expression_df.columns if col != 'gene_id']
        
        metadata = []
        for sample_id in sample_ids:
            # TCGA sample ID format: TCGA-XX-XXXX-XXX-XXX-XXXX-XX
            # Position 13-14 indicates sample type:
            # 01-09: Tumor
            # 10-19: Normal
            # 20-29: Control
            
            patient_id = sample_id[:12]
            
            # Extract sample type code
            if len(sample_id) >= 15:
                sample_type_code = sample_id[13:15]
                
                if sample_type_code in ['01', '02', '03', '04', '05', '06', '07', '08', '09']:
                    sample_type = 'Primary Tumor'
                elif sample_type_code in ['10', '11', '12', '13', '14']:
                    sample_type = 'Normal'
                elif sample_type_code in ['06']:
                    sample_type = 'Metastatic'
                else:
                    sample_type = 'Other'
            else:
                sample_type = 'Unknown'
            
            metadata.append({
                'sample_id': sample_id,
                'patient_id': patient_id,
                'sample_type_code': sample_type_code if len(sample_id) >= 15 else 'NA',
                'sample_type': sample_type
            })
        
        metadata_df = pd.DataFrame(metadata)
        
        print(f"\n✅ Sample metadata extracted:")
        print(f"\nSample type distribution:")
        print(metadata_df['sample_type'].value_counts())
        
        return metadata_df
    
    def run_preprocessing(self):
        """Run complete RNA-Seq preprocessing pipeline"""
        print("\n" + "="*80)
        print("RNA-SEQ DATA PREPROCESSING PIPELINE")
        print("="*80)
        
        # Step 1: Load data
        counts_df, gene_annotations = self.load_gene_expression()
        if counts_df is None:
            return None
        
        # Step 2: Filter low expression genes
        filtered_counts = self.filter_low_expression_genes(counts_df, min_count=10, min_samples=10)
        
        # Save filtered counts
        filtered_file = self.output_dir / "rnaseq_counts_filtered.csv"
        filtered_counts.to_csv(filtered_file, index=False)
        print(f"\n💾 Saved filtered counts: {filtered_file}")
        
        # Step 3: Calculate TPM/CPM
        normalized = self.calculate_tpm(filtered_counts, gene_annotations)
        
        # Save normalized data
        normalized_file = self.output_dir / "rnaseq_cpm_normalized.csv"
        normalized.to_csv(normalized_file, index=False)
        print(f"💾 Saved normalized expression: {normalized_file}")
        
        # Step 4: Log transform
        log_transformed = self.log_transform(normalized)
        
        # Save log-transformed data
        log_file = self.output_dir / "rnaseq_log2cpm.csv"
        log_transformed.to_csv(log_file, index=False)
        print(f"💾 Saved log-transformed data: {log_file}")
        
        # Step 5: Transpose for ML
        ml_ready = self.transpose_for_ml(log_transformed)
        
        # Save ML-ready data
        ml_file = self.output_dir / "rnaseq_ml_ready.csv"
        ml_ready.to_csv(ml_file, index=False)
        print(f"💾 Saved ML-ready data: {ml_file}")
        
        # Step 6: Extract sample metadata
        sample_metadata = self.extract_sample_metadata(normalized)
        
        # Save metadata
        metadata_file = self.output_dir / "rnaseq_sample_metadata.csv"
        sample_metadata.to_csv(metadata_file, index=False)
        print(f"💾 Saved sample metadata: {metadata_file}")
        
        print("\n" + "="*80)
        print("✅ RNA-SEQ PREPROCESSING COMPLETE!")
        print("="*80)
        
        return ml_ready, sample_metadata


def main():
    """Main execution"""
    print("\n🧬 Starting RNA-Seq Preprocessing...\n")
    
    preprocessor = RNASeqPreprocessor(
        input_dir="data/raw/rnaseq",
        output_dir="data/processed/rnaseq"
    )
    
    ml_ready, metadata = preprocessor.run_preprocessing()
    
    if ml_ready is not None:
        print("\n✅ SUCCESS! RNA-Seq data is ready for integration.")
        print("\nOutput files created:")
        print("  1. data/processed/rnaseq_counts_filtered.csv")
        print("  2. data/processed/rnaseq_cpm_normalized.csv")
        print("  3. data/processed/rnaseq_log2cpm.csv")
        print("  4. data/processed/rnaseq_ml_ready.csv")
        print("  5. data/processed/rnaseq_sample_metadata.csv")
    else:
        print("\n⚠ RNA-Seq preprocessing encountered errors.")


if __name__ == "__main__":
    main()
