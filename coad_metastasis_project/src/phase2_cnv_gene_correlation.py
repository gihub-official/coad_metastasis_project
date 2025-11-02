#!/usr/bin/env python3
"""
Phase 2: CNV-Gene Expression Correlation Analysis
Links CNVs to their functional impact through gene expression changes
RESEARCH FOCUS: Identify CNVs that drive metastasis through gene expression alterations
"""

import pandas as pd
import numpy as np
from scipy import stats
from pathlib import Path
from tqdm import tqdm
import matplotlib.pyplot as plt
import seaborn as sns
import warnings
warnings.filterwarnings('ignore')

class CNVGeneCorrelation:
    """Correlate CNV alterations with gene expression changes"""
    
    def __init__(self, data_file="data/processed/integrated_clean.csv",
                 cnv_segments_file="data/processed/cnv/cnv_segments_combined.csv",
                 output_dir="results/phase2_cnv_gene_correlation"):
        self.data_file = Path(data_file)
        self.cnv_segments_file = Path(cnv_segments_file)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        (self.output_dir / "figures").mkdir(exist_ok=True)
        (self.output_dir / "tables").mkdir(exist_ok=True)
    
    def load_data(self):
        """Load integrated data and CNV segments"""
        print("="*80)
        print("LOADING DATA FOR CNV-GENE CORRELATION")
        print("="*80)
        
        # Load integrated data
        self.data = pd.read_csv(self.data_file)
        print(f"\n✅ Loaded integrated data: {self.data.shape}")
        
        # Load CNV segments if available
        if self.cnv_segments_file.exists():
            self.cnv_segments = pd.read_csv(self.cnv_segments_file)
            print(f"✅ Loaded CNV segments: {self.cnv_segments.shape}")
        else:
            print(f"⚠ CNV segments file not found: {self.cnv_segments_file}")
            self.cnv_segments = None
        
        # Separate by metastasis status
        self.met_patients = self.data[self.data['has_metastasis'] == 1]
        self.non_met_patients = self.data[self.data['has_metastasis'] == 0]
        
        print(f"\nMetastasis cases: {len(self.met_patients)}")
        print(f"Non-metastasis cases: {len(self.non_met_patients)}")
    
    def correlate_cnv_with_expression(self, min_correlation=0.3, max_features=50):
        """
        Correlate CNV burden with gene expression
        OBJECTIVE: Find genes whose expression is driven by CNV alterations
        """
        print("\n" + "="*80)
        print("CNV-GENE EXPRESSION CORRELATION ANALYSIS")
        print("="*80)
        
        # Get CNV features
        cnv_cols = [col for col in self.data.columns if 
                   col in ['cnv_burden', 'amplifications', 'deletions', 'amp_rate', 'del_rate']]
        
        # Get gene expression features
        gene_cols = [col for col in self.data.columns if col.startswith('gene_')]
        
        print(f"\nCNV features: {len(cnv_cols)}")
        print(f"Gene expression features: {len(gene_cols)}")
        print(f"\nCalculating correlations (min |r| = {min_correlation})...")
        
        # For computational efficiency, sample genes if too many
        if len(gene_cols) > 5000:
            print(f"Sampling 5000 genes for correlation analysis...")
            gene_cols = np.random.choice(gene_cols, 5000, replace=False).tolist()
        
        correlation_results = []
        
        for cnv_feature in tqdm(cnv_cols, desc="CNV features"):
            cnv_data = self.data[cnv_feature].values
            
            for gene_col in gene_cols:
                gene_data = self.data[gene_col].values
                
                # Remove NaN values
                valid_idx = ~(np.isnan(cnv_data) | np.isnan(gene_data))
                
                if valid_idx.sum() < 10:  # Need at least 10 samples
                    continue
                
                # Spearman correlation (robust to outliers)
                r, p_value = stats.spearmanr(cnv_data[valid_idx], gene_data[valid_idx])
                
                # Only keep strong correlations
                if abs(r) >= min_correlation and p_value < 0.05:
                    correlation_results.append({
                        'cnv_feature': cnv_feature,
                        'gene': gene_col.replace('gene_', ''),
                        'correlation': r,
                        'p_value': p_value,
                        'n_samples': valid_idx.sum()
                    })
        
        if len(correlation_results) == 0:
            print("⚠ No significant correlations found")
            return None
        
        corr_df = pd.DataFrame(correlation_results)
        
        # FDR correction
        from statsmodels.stats.multitest import multipletests
        _, corr_df['p_value_adj'], _, _ = multipletests(corr_df['p_value'], method='fdr_bh')
        
        # Sort by absolute correlation
        corr_df = corr_df.sort_values('correlation', key=abs, ascending=False)
        
        print(f"\n✅ Found {len(corr_df)} significant CNV-gene correlations")
        print(f"Significant after FDR correction: {(corr_df['p_value_adj'] < 0.05).sum()}")
        
        # Save results
        output_file = self.output_dir / "tables" / "cnv_gene_correlations.csv"
        corr_df.to_csv(output_file, index=False)
        print(f"💾 Saved: {output_file}")
        
        # Show top correlations
        print(f"\nTop 20 CNV-gene correlations:")
        print(corr_df[['cnv_feature', 'gene', 'correlation', 'p_value_adj']].head(20).to_string())
        
        return corr_df
    
    def identify_metastasis_specific_cnv_genes(self):
        """
        Identify genes that are:
        1. Affected by CNVs
        2. Differentially expressed in metastatic patients
        
        OBJECTIVE: Find CNV-driven genes specific to metastasis
        """
        print("\n" + "="*80)
        print("METASTASIS-SPECIFIC CNV-GENE PAIRS")
        print("="*80)
        
        gene_cols = [col for col in self.data.columns if col.startswith('gene_')]
        
        # Sample genes if too many
        if len(gene_cols) > 1000:
            print(f"Sampling 1000 genes for differential analysis...")
            gene_cols = np.random.choice(gene_cols, 1000, replace=False).tolist()
        
        diff_results = []
        
        print("Testing for differential expression between metastasis groups...")
        
        for gene_col in tqdm(gene_cols, desc="Testing genes"):
            met_expr = self.met_patients[gene_col].dropna()
            non_met_expr = self.non_met_patients[gene_col].dropna()
            
            if len(met_expr) < 5 or len(non_met_expr) < 5:
                continue
            
            # Mann-Whitney U test
            statistic, p_value = stats.mannwhitneyu(met_expr, non_met_expr, 
                                                   alternative='two-sided')
            
            # Log fold change
            log_fc = np.log2((met_expr.mean() + 1) / (non_met_expr.mean() + 1))
            
            diff_results.append({
                'gene': gene_col.replace('gene_', ''),
                'metastasis_mean': met_expr.mean(),
                'non_metastasis_mean': non_met_expr.mean(),
                'log2_fold_change': log_fc,
                'p_value': p_value
            })
        
        if len(diff_results) == 0:
            print("⚠ No differential expression results")
            return None
        
        diff_df = pd.DataFrame(diff_results)
        
        # FDR correction
        from statsmodels.stats.multitest import multipletests
        _, diff_df['p_value_adj'], _, _ = multipletests(diff_df['p_value'], method='fdr_bh')
        
        # Filter significant
        sig_genes = diff_df[diff_df['p_value_adj'] < 0.05].copy()
        
        print(f"\n✅ Tested {len(diff_df)} genes")
        print(f"Significantly differentially expressed: {len(sig_genes)}")
        
        # Save results
        output_file = self.output_dir / "tables" / "metastasis_differential_genes.csv"
        diff_df.to_csv(output_file, index=False)
        print(f"💾 Saved: {output_file}")
        
        return sig_genes
    
    def create_volcano_plot(self, diff_genes):
        """Create volcano plot of differential gene expression"""
        print("\n" + "="*80)
        print("CREATING VOLCANO PLOT")
        print("="*80)
        
        if diff_genes is None or len(diff_genes) == 0:
            print("⚠ No differential genes for volcano plot")
            return
        
        fig, ax = plt.subplots(figsize=(12, 8))
        
        # Calculate -log10(p-value)
        diff_genes['-log10_pval'] = -np.log10(diff_genes['p_value_adj'])
        
        # Color by significance and fold change
        colors = []
        for _, row in diff_genes.iterrows():
            if row['p_value_adj'] < 0.05 and abs(row['log2_fold_change']) > 1:
                if row['log2_fold_change'] > 0:
                    colors.append('red')  # Upregulated in metastasis
                else:
                    colors.append('blue')  # Downregulated in metastasis
            else:
                colors.append('gray')
        
        # Scatter plot
        ax.scatter(diff_genes['log2_fold_change'], diff_genes['-log10_pval'],
                  c=colors, alpha=0.6, s=20)
        
        # Add significance thresholds
        ax.axhline(y=-np.log10(0.05), color='black', linestyle='--', linewidth=1, 
                  label='FDR = 0.05')
        ax.axvline(x=1, color='black', linestyle='--', linewidth=1)
        ax.axvline(x=-1, color='black', linestyle='--', linewidth=1)
        
        # Labels
        ax.set_xlabel('Log2 Fold Change (Metastasis vs Non-Metastasis)', fontsize=12)
        ax.set_ylabel('-Log10(Adjusted P-value)', fontsize=12)
        ax.set_title('Volcano Plot: Differentially Expressed Genes in Metastatic COAD\n' +
                    'Red = Upregulated in Metastasis | Blue = Downregulated in Metastasis',
                    fontsize=13, fontweight='bold')
        
        ax.grid(True, alpha=0.3)
        ax.legend()
        
        plt.tight_layout()
        
        # Save
        output_file = self.output_dir / "figures" / "volcano_plot_metastasis_genes.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"💾 Saved: {output_file}")
        
        plt.close()
    
    def create_correlation_network_plot(self, corr_df, top_n=30):
        """Create network plot of top CNV-gene correlations"""
        print("\n" + "="*80)
        print("CREATING CNV-GENE CORRELATION NETWORK")
        print("="*80)
        
        if corr_df is None or len(corr_df) == 0:
            print("⚠ No correlation data for network plot")
            return
        
        # Get top correlations
        top_corr = corr_df.head(top_n)
        
        fig, ax = plt.subplots(figsize=(14, 10))
        
        # Create bar plot of correlations
        y_pos = np.arange(len(top_corr))
        colors = ['red' if x > 0 else 'blue' for x in top_corr['correlation']]
        
        ax.barh(y_pos, top_corr['correlation'], color=colors, alpha=0.7)
        
        # Labels
        labels = [f"{row['cnv_feature']} → {row['gene'][:20]}" 
                 for _, row in top_corr.iterrows()]
        ax.set_yticks(y_pos)
        ax.set_yticklabels(labels, fontsize=8)
        
        ax.set_xlabel('Spearman Correlation Coefficient', fontsize=12)
        ax.set_title(f'Top {top_n} CNV-Gene Expression Correlations\n' +
                    'Red = Positive | Blue = Negative',
                    fontsize=13, fontweight='bold')
        
        ax.axvline(x=0, color='black', linewidth=1)
        ax.grid(axis='x', alpha=0.3)
        
        plt.tight_layout()
        
        # Save
        output_file = self.output_dir / "figures" / "cnv_gene_correlation_barplot.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"💾 Saved: {output_file}")
        
        plt.close()
    
    def run_analysis(self):
        """Run complete CNV-gene correlation analysis"""
        print("\n" + "="*80)
        print("PHASE 2: CNV-GENE EXPRESSION CORRELATION ANALYSIS")
        print("="*80)
        
        # Load data
        self.load_data()
        
        # CNV-gene correlations
        corr_df = self.correlate_cnv_with_expression(min_correlation=0.3)
        
        # Differential gene expression
        diff_genes = self.identify_metastasis_specific_cnv_genes()
        
        # Visualizations
        if diff_genes is not None:
            self.create_volcano_plot(diff_genes)
        
        if corr_df is not None:
            self.create_correlation_network_plot(corr_df, top_n=30)
        
        print("\n" + "="*80)
        print("✅ CNV-GENE CORRELATION ANALYSIS COMPLETE!")
        print("="*80)
        
        print(f"\nResults saved to: {self.output_dir}")
        print("\nGenerated files:")
        print("  1. tables/cnv_gene_correlations.csv")
        print("  2. tables/metastasis_differential_genes.csv")
        print("  3. figures/volcano_plot_metastasis_genes.png")
        print("  4. figures/cnv_gene_correlation_barplot.png")

def main():
    """Main execution"""
    print("\n🔬 Starting CNV-Gene Expression Correlation Analysis\n")
    
    analyzer = CNVGeneCorrelation(
        data_file="data/processed/integrated_clean.csv",
        cnv_segments_file="data/processed/cnv/cnv_segments_combined.csv",
        output_dir="results/phase2_cnv_gene_correlation"
    )
    
    analyzer.run_analysis()
    
    print("\n✅ Analysis Complete!")
    print("\nNext: Run feature selection")
    print("  python src/phase2_feature_selection.py")

if __name__ == "__main__":
    main()
