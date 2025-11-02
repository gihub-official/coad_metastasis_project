#!/usr/bin/env python3
"""
Phase 2: CNV Discovery and Differential Analysis
Identifies metastasis-associated CNVs through statistical testing
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from pathlib import Path
from tqdm import tqdm
import warnings
warnings.filterwarnings('ignore')

class CNVAnalyzer:
    """Analyze CNVs for metastasis association"""
    
    def __init__(self, data_file="data/processed/integrated_clean.csv", 
                 output_dir="results/phase2_cnv_analysis"):
        self.data_file = Path(data_file)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        # Create subdirectories
        (self.output_dir / "figures").mkdir(exist_ok=True)
        (self.output_dir / "tables").mkdir(exist_ok=True)
        
    def load_data(self):
        """Load integrated data"""
        print("="*80)
        print("LOADING INTEGRATED DATA")
        print("="*80)
        
        data = pd.read_csv(self.data_file)
        
        print(f"\nLoaded data: {data.shape}")
        print(f"Patients: {len(data)}")
        print(f"Features: {data.shape[1] - 1}")
        
        # Verify metastasis column
        if 'has_metastasis' not in data.columns:
            raise ValueError("has_metastasis column not found!")
        
        print(f"\nMetastasis distribution:")
        print(data['has_metastasis'].value_counts())
        
        self.data = data
        return data
    
    def extract_cnv_features(self):
        """Extract CNV-specific features"""
        print("\n" + "="*80)
        print("EXTRACTING CNV FEATURES")
        print("="*80)
        
        # Get CNV columns
        cnv_cols = [col for col in self.data.columns if 
                   any(term in col.lower() for term in ['cnv', 'amp', 'del', 'segment', 'chr'])]
        
        # Exclude rate and burden columns for now (we want segment-level)
        cnv_feature_cols = [col for col in cnv_cols if col != 'patient_id']
        
        print(f"\nFound {len(cnv_feature_cols)} CNV features:")
        for i, col in enumerate(cnv_feature_cols[:10], 1):
            print(f"  {i}. {col}")
        if len(cnv_feature_cols) > 10:
            print(f"  ... and {len(cnv_feature_cols) - 10} more")
        
        return cnv_feature_cols
    
    def compare_cnv_burden(self):
        """Compare CNV burden between metastasis groups"""
        print("\n" + "="*80)
        print("CNV BURDEN ANALYSIS")
        print("="*80)
        
        # Get metastasis groups
        met_patients = self.data[self.data['has_metastasis'] == 1]
        non_met_patients = self.data[self.data['has_metastasis'] == 0]
        
        # Compare CNV burden
        cnv_burden_metrics = ['cnv_burden', 'amplifications', 'deletions', 
                              'amp_rate', 'del_rate', 'total_segments']
        
        results = []
        
        for metric in cnv_burden_metrics:
            if metric not in self.data.columns:
                continue
            
            met_values = met_patients[metric].dropna()
            non_met_values = non_met_patients[metric].dropna()
            
            # Statistical test (Mann-Whitney U test)
            statistic, pvalue = stats.mannwhitneyu(met_values, non_met_values, 
                                                   alternative='two-sided')
            
            # Effect size (Cohen's d)
            cohens_d = (met_values.mean() - non_met_values.mean()) / \
                      np.sqrt((met_values.std()**2 + non_met_values.std()**2) / 2)
            
            results.append({
                'metric': metric,
                'metastasis_mean': met_values.mean(),
                'metastasis_std': met_values.std(),
                'non_metastasis_mean': non_met_values.mean(),
                'non_metastasis_std': non_met_values.std(),
                'p_value': pvalue,
                'cohens_d': cohens_d,
                'significant': pvalue < 0.05
            })
            
            print(f"\n{metric}:")
            print(f"  Metastasis: {met_values.mean():.2f} ± {met_values.std():.2f}")
            print(f"  No metastasis: {non_met_values.mean():.2f} ± {non_met_values.std():.2f}")
            print(f"  p-value: {pvalue:.4e}")
            print(f"  Cohen's d: {cohens_d:.3f}")
            if pvalue < 0.05:
                print(f"  ✓ Significant difference!")
        
        results_df = pd.DataFrame(results)
        
        # Save results
        output_file = self.output_dir / "tables" / "cnv_burden_comparison.csv"
        results_df.to_csv(output_file, index=False)
        print(f"\n💾 Saved: {output_file}")
        
        return results_df
    
    def visualize_cnv_burden(self, results_df):
        """Create visualization of CNV burden differences"""
        print("\n" + "="*80)
        print("CREATING CNV BURDEN VISUALIZATIONS")
        print("="*80)
        
        # Get significant metrics
        sig_metrics = results_df[results_df['significant']]['metric'].tolist()
        
        if len(sig_metrics) == 0:
            print("No significant differences found")
            return
        
        # Create figure with subplots
        n_metrics = min(len(sig_metrics), 4)  # Max 4 plots
        fig, axes = plt.subplots(2, 2, figsize=(12, 10))
        axes = axes.flatten()
        
        met_patients = self.data[self.data['has_metastasis'] == 1]
        non_met_patients = self.data[self.data['has_metastasis'] == 0]
        
        for idx, metric in enumerate(sig_metrics[:4]):
            ax = axes[idx]
            
            # Prepare data for plotting
            plot_data = pd.DataFrame({
                'Value': list(met_patients[metric].dropna()) + list(non_met_patients[metric].dropna()),
                'Group': ['Metastasis']*len(met_patients[metric].dropna()) + 
                        ['No Metastasis']*len(non_met_patients[metric].dropna())
            })
            
            # Create violin plot
            sns.violinplot(data=plot_data, x='Group', y='Value', ax=ax, palette=['#e74c3c', '#3498db'])
            
            # Add strip plot
            sns.stripplot(data=plot_data, x='Group', y='Value', ax=ax, 
                         color='black', alpha=0.3, size=3)
            
            # Get p-value for title
            p_val = results_df[results_df['metric'] == metric]['p_value'].values[0]
            
            ax.set_title(f'{metric}\n(p = {p_val:.2e})', fontsize=12, fontweight='bold')
            ax.set_xlabel('')
            ax.set_ylabel('Value', fontsize=11)
            ax.grid(axis='y', alpha=0.3)
        
        # Remove empty subplots
        for idx in range(n_metrics, 4):
            fig.delaxes(axes[idx])
        
        plt.suptitle('CNV Burden Comparison: Metastasis vs Non-Metastasis', 
                    fontsize=14, fontweight='bold', y=0.98)
        plt.tight_layout()
        
        # Save figure
        output_file = self.output_dir / "figures" / "cnv_burden_comparison.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"💾 Saved: {output_file}")
        
        plt.close()
    
    def differential_cnv_analysis(self):
        """
        Perform differential CNV analysis
        Identify specific CNVs enriched in metastatic patients
        """
        print("\n" + "="*80)
        print("DIFFERENTIAL CNV ANALYSIS")
        print("="*80)
        
        # This would require chromosome-level CNV data
        # Check if we have chromosome-level features
        chr_cols = [col for col in self.data.columns if col.startswith('chr') and 
                   any(x in col for x in ['_amp', '_del'])]
        
        if len(chr_cols) == 0:
            print("⚠ No chromosome-level CNV features found")
            print("  Skipping differential analysis")
            return None
        
        print(f"Found {len(chr_cols)} chromosome-level CNV features")
        
        met_patients = self.data[self.data['has_metastasis'] == 1]
        non_met_patients = self.data[self.data['has_metastasis'] == 0]
        
        diff_results = []
        
        for col in tqdm(chr_cols, desc="Testing CNV features"):
            # Create contingency table
            met_with_cnv = (met_patients[col] > 0).sum()
            met_without_cnv = (met_patients[col] == 0).sum()
            non_met_with_cnv = (non_met_patients[col] > 0).sum()
            non_met_without_cnv = (non_met_patients[col] == 0).sum()
            
            contingency_table = np.array([
                [met_with_cnv, met_without_cnv],
                [non_met_with_cnv, non_met_without_cnv]
            ])
            
            # Fisher's exact test
            try:
                odds_ratio, p_value = stats.fisher_exact(contingency_table)
                
                # Calculate frequencies
                met_freq = met_with_cnv / len(met_patients) if len(met_patients) > 0 else 0
                non_met_freq = non_met_with_cnv / len(non_met_patients) if len(non_met_patients) > 0 else 0
                
                diff_results.append({
                    'cnv_feature': col,
                    'metastasis_frequency': met_freq,
                    'non_metastasis_frequency': non_met_freq,
                    'frequency_diff': met_freq - non_met_freq,
                    'odds_ratio': odds_ratio,
                    'p_value': p_value
                })
            except:
                continue
        
        if len(diff_results) == 0:
            print("⚠ No differential CNV results")
            return None
        
        diff_df = pd.DataFrame(diff_results)
        
        # FDR correction (Benjamini-Hochberg)
        from statsmodels.stats.multitest import multipletests
        _, diff_df['p_value_adj'], _, _ = multipletests(diff_df['p_value'], method='fdr_bh')
        
        # Sort by adjusted p-value
        diff_df = diff_df.sort_values('p_value_adj')
        
        print(f"\n✅ Tested {len(diff_df)} CNV features")
        print(f"Significant (FDR < 0.05): {(diff_df['p_value_adj'] < 0.05).sum()}")
        
        # Save results
        output_file = self.output_dir / "tables" / "differential_cnv_analysis.csv"
        diff_df.to_csv(output_file, index=False)
        print(f"💾 Saved: {output_file}")
        
        # Show top results
        print(f"\nTop 10 metastasis-associated CNVs:")
        print(diff_df[['cnv_feature', 'frequency_diff', 'odds_ratio', 'p_value_adj']].head(10).to_string())
        
        return diff_df
    
    def create_cnv_heatmap(self, diff_df, top_n=20):
        """Create heatmap of top differential CNVs"""
        print("\n" + "="*80)
        print("CREATING CNV HEATMAP")
        print("="*80)
        
        if diff_df is None or len(diff_df) == 0:
            print("⚠ No differential CNV data for heatmap")
            return
        
        # Get top CNVs
        top_cnvs = diff_df.head(top_n)['cnv_feature'].tolist()
        
        # Extract data for these CNVs
        heatmap_data = self.data[['patient_id', 'has_metastasis'] + top_cnvs].copy()
        
        # Sort by metastasis status
        heatmap_data = heatmap_data.sort_values('has_metastasis', ascending=False)
        
        # Create figure
        fig, ax = plt.subplots(figsize=(14, 10))
        
        # Prepare data matrix
        data_matrix = heatmap_data[top_cnvs].values
        
        # Create heatmap
        im = ax.imshow(data_matrix, aspect='auto', cmap='RdBu_r', vmin=0, vmax=data_matrix.max())
        
        # Set labels
        ax.set_xticks(range(len(top_cnvs)))
        ax.set_xticklabels(top_cnvs, rotation=90, ha='right', fontsize=9)
        ax.set_ylabel('Patients', fontsize=12)
        ax.set_xlabel('CNV Features', fontsize=12)
        
        # Add metastasis separator line
        met_count = (heatmap_data['has_metastasis'] == 1).sum()
        ax.axhline(y=met_count-0.5, color='yellow', linewidth=3, linestyle='--', 
                  label='Metastasis boundary')
        
        # Add colorbar
        cbar = plt.colorbar(im, ax=ax)
        cbar.set_label('CNV Count', rotation=270, labelpad=20, fontsize=11)
        
        # Add title
        plt.title(f'Top {top_n} Metastasis-Associated CNVs\n' + 
                 f'Yellow line separates metastasis (top) from non-metastasis (bottom)',
                 fontsize=13, fontweight='bold', pad=15)
        
        plt.tight_layout()
        
        # Save figure
        output_file = self.output_dir / "figures" / "cnv_heatmap_top20.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"💾 Saved: {output_file}")
        
        plt.close()
    
    def run_analysis(self):
        """Run complete CNV analysis pipeline"""
        print("\n" + "="*80)
        print("PHASE 2: CNV DISCOVERY & DIFFERENTIAL ANALYSIS")
        print("="*80)
        
        # Load data
        self.load_data()
        
        # Extract CNV features
        cnv_features = self.extract_cnv_features()
        
        # Compare CNV burden
        burden_results = self.compare_cnv_burden()
        
        # Visualize burden
        self.visualize_cnv_burden(burden_results)
        
        # Differential analysis
        diff_results = self.differential_cnv_analysis()
        
        # Create heatmap
        if diff_results is not None:
            self.create_cnv_heatmap(diff_results, top_n=20)
        
        print("\n" + "="*80)
        print("✅ CNV ANALYSIS COMPLETE!")
        print("="*80)
        
        print(f"\nResults saved to: {self.output_dir}")
        print("\nGenerated files:")
        print("  1. tables/cnv_burden_comparison.csv")
        print("  2. tables/differential_cnv_analysis.csv")
        print("  3. figures/cnv_burden_comparison.png")
        print("  4. figures/cnv_heatmap_top20.png")

def main():
    """Main execution"""
    print("\n🔬 Starting Phase 2: CNV Discovery Analysis\n")
    
    analyzer = CNVAnalyzer(
        data_file="data/processed/integrated_clean.csv",
        output_dir="results/phase2_cnv_analysis"
    )
    
    analyzer.run_analysis()
    
    print("\n✅ Phase 2 CNV Analysis Complete!")
    print("\nNext: Run gene expression correlation analysis")
    print("  python src/phase2_gene_correlation.py")

if __name__ == "__main__":
    main()
