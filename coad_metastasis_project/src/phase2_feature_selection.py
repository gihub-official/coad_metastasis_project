#!/usr/bin/env python3
"""
Phase 2: Feature Selection for CNV-Based Metastasis Prediction - FIXED
RESEARCH FOCUS: Select most predictive CNV and multi-omics features for ML models
Handles both numeric and categorical features properly
"""

import pandas as pd
import numpy as np
from pathlib import Path
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LassoCV
from sklearn.preprocessing import StandardScaler, LabelEncoder
from sklearn.feature_selection import mutual_info_classif
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm import tqdm
import warnings
warnings.filterwarnings('ignore')

class FeatureSelector:
    """Select most predictive features for metastasis prediction"""
    
    def __init__(self, data_file="data/processed/integrated_clean.csv",
                 output_dir="results/phase2_feature_selection"):
        self.data_file = Path(data_file)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        (self.output_dir / "figures").mkdir(exist_ok=True)
        (self.output_dir / "tables").mkdir(exist_ok=True)
    
    def load_and_prepare_data(self):
        """Load data and prepare feature matrix with proper handling of data types"""
        print("="*80)
        print("LOADING DATA FOR FEATURE SELECTION")
        print("="*80)
        
        data = pd.read_csv(self.data_file)
        
        # Separate features and target
        X = data.drop(columns=['patient_id', 'has_metastasis'])
        y = data['has_metastasis'].values
        
        # Remove columns with too many missing values
        missing_threshold = 0.2
        missing_pct = X.isnull().sum() / len(X)
        valid_cols = missing_pct[missing_pct <= missing_threshold].index
        X = X[valid_cols]
        
        print(f"\nAfter removing high-missing columns:")
        print(f"   Features: {X.shape[1]}")
        
        # Separate numeric and categorical columns
        numeric_cols = X.select_dtypes(include=[np.number]).columns.tolist()
        categorical_cols = X.select_dtypes(include=['object']).columns.tolist()
        
        print(f"\nData types:")
        print(f"   Numeric features: {len(numeric_cols)}")
        print(f"   Categorical features: {len(categorical_cols)}")
        
        # Handle numeric columns - fill with median
        if len(numeric_cols) > 0:
            X[numeric_cols] = X[numeric_cols].fillna(X[numeric_cols].median())
        
        # Handle categorical columns - encode or drop
        if len(categorical_cols) > 0:
            print(f"\nEncoding categorical features:")
            for col in categorical_cols:
                if col in X.columns:
                    # Fill missing with 'Unknown'
                    X[col] = X[col].fillna('Unknown')
                    
                    # Label encode
                    le = LabelEncoder()
                    try:
                        X[col] = le.fit_transform(X[col].astype(str))
                        print(f"   ✓ Encoded: {col}")
                    except:
                        print(f"   ✗ Failed to encode: {col}, dropping")
                        X = X.drop(columns=[col])
        
        print(f"\n✅ Prepared data:")
        print(f"   Samples: {len(X)}")
        print(f"   Features: {X.shape[1]}")
        print(f"   Metastasis cases: {y.sum()} ({y.mean()*100:.1f}%)")
        
        # Categorize features by type
        self.feature_types = {
            'cnv': [col for col in X.columns if any(term in col.lower() 
                   for term in ['cnv', 'amp', 'del', 'segment', 'chr'])],
            'gene': [col for col in X.columns if col.startswith('gene_')],
            'protein': [col for col in X.columns if col.startswith('protein_')],
            'clinical': [col for col in X.columns if not any(
                col.startswith(prefix) for prefix in ['gene_', 'protein_']) and
                not any(term in col.lower() for term in ['cnv', 'amp', 'del', 'segment', 'chr'])]
        }
        
        print(f"\nFeature breakdown:")
        for ftype, features in self.feature_types.items():
            print(f"   {ftype.upper()}: {len(features)} features")
            if ftype == 'cnv' and len(features) > 0:
                print(f"      Examples: {features[:3]}")
        
        self.X = X
        self.y = y
        self.feature_names = X.columns.tolist()
        
        return X, y
    
    def mutual_information_selection(self, top_n=100):
        """
        Select features using Mutual Information
        OBJECTIVE: Find features with highest information content for metastasis
        """
        print("\n" + "="*80)
        print("MUTUAL INFORMATION FEATURE SELECTION")
        print("="*80)
        
        print(f"Calculating mutual information for {len(self.feature_names)} features...")
        print("This may take a few minutes for large feature sets...")
        
        # For very large feature sets, sample to make it tractable
        if len(self.feature_names) > 10000:
            print(f"Feature set very large, sampling 10000 features for MI calculation...")
            sample_indices = np.random.choice(len(self.feature_names), 10000, replace=False)
            X_sample = self.X.iloc[:, sample_indices]
            feature_names_sample = [self.feature_names[i] for i in sample_indices]
        else:
            X_sample = self.X
            feature_names_sample = self.feature_names
        
        # Calculate MI scores
        mi_scores = mutual_info_classif(X_sample, self.y, random_state=42, n_neighbors=5)
        
        # Create results dataframe
        mi_results = pd.DataFrame({
            'feature': feature_names_sample,
            'mi_score': mi_scores
        }).sort_values('mi_score', ascending=False)
        
        # Add feature type
        mi_results['feature_type'] = mi_results['feature'].apply(
            lambda x: next((k for k, v in self.feature_types.items() if x in v), 'other')
        )
        
        print(f"\n✅ Mutual Information calculated")
        print(f"\nTop 20 features by MI score:")
        print(mi_results[['feature', 'mi_score', 'feature_type']].head(20).to_string())
        
        # Save results
        output_file = self.output_dir / "tables" / "mutual_information_scores.csv"
        mi_results.to_csv(output_file, index=False)
        print(f"\n💾 Saved: {output_file}")
        
        return mi_results.head(top_n)['feature'].tolist()
    
    def lasso_selection(self):
        """
        LASSO feature selection
        OBJECTIVE: Select features with non-zero coefficients
        """
        print("\n" + "="*80)
        print("LASSO FEATURE SELECTION")
        print("="*80)
        
        # Standardize features
        scaler = StandardScaler()
        X_scaled = scaler.fit_transform(self.X)
        
        print("Training LASSO with cross-validation...")
        
        # LASSO with CV
        lasso = LassoCV(cv=5, random_state=42, max_iter=10000, n_jobs=-1)
        lasso.fit(X_scaled, self.y)
        
        print(f"✅ Optimal alpha: {lasso.alpha_:.4f}")
        
        # Get non-zero coefficients
        lasso_coef = pd.DataFrame({
            'feature': self.feature_names,
            'coefficient': lasso.coef_
        })
        
        # Add feature type
        lasso_coef['feature_type'] = lasso_coef['feature'].apply(
            lambda x: next((k for k, v in self.feature_types.items() if x in v), 'other')
        )
        
        # Filter non-zero
        selected_features = lasso_coef[lasso_coef['coefficient'] != 0].copy()
        selected_features = selected_features.sort_values('coefficient', key=abs, ascending=False)
        
        print(f"\n✅ Selected {len(selected_features)} features with non-zero coefficients")
        
        if len(selected_features) > 0:
            print(f"\nTop 20 LASSO-selected features:")
            print(selected_features[['feature', 'coefficient', 'feature_type']].head(20).to_string())
        else:
            print("\n⚠ No features selected by LASSO (may need to adjust regularization)")
        
        # Save results
        output_file = self.output_dir / "tables" / "lasso_selected_features.csv"
        selected_features.to_csv(output_file, index=False)
        print(f"\n💾 Saved: {output_file}")
        
        return selected_features['feature'].tolist() if len(selected_features) > 0 else []
    
    def random_forest_importance(self, top_n=100):
        """
        Random Forest feature importance
        OBJECTIVE: Identify most predictive features using ensemble method
        """
        print("\n" + "="*80)
        print("RANDOM FOREST FEATURE IMPORTANCE")
        print("="*80)
        
        print("Training Random Forest...")
        
        # Train RF
        rf = RandomForestClassifier(
            n_estimators=100,
            max_depth=10,
            min_samples_split=10,
            random_state=42,
            n_jobs=-1,
            class_weight='balanced',
            oob_score=True
        )
        
        rf.fit(self.X, self.y)
        
        print(f"✅ Random Forest trained (OOB score: {rf.oob_score_:.3f})")
        
        # Get feature importances
        rf_importance = pd.DataFrame({
            'feature': self.feature_names,
            'importance': rf.feature_importances_
        }).sort_values('importance', ascending=False)
        
        # Add feature type
        rf_importance['feature_type'] = rf_importance['feature'].apply(
            lambda x: next((k for k, v in self.feature_types.items() if x in v), 'other')
        )
        
        print(f"\nTop 20 features by RF importance:")
        print(rf_importance[['feature', 'importance', 'feature_type']].head(20).to_string())
        
        # Feature type breakdown in top 100
        top_100_types = rf_importance.head(100)['feature_type'].value_counts()
        print(f"\nFeature types in top 100:")
        print(top_100_types)
        
        # Save results
        output_file = self.output_dir / "tables" / "random_forest_importance.csv"
        rf_importance.to_csv(output_file, index=False)
        print(f"\n💾 Saved: {output_file}")
        
        return rf_importance.head(top_n)['feature'].tolist()
    
    def create_consensus_features(self, mi_features, lasso_features, rf_features):
        """
        Create consensus feature set
        OBJECTIVE: Select features that appear in multiple selection methods
        """
        print("\n" + "="*80)
        print("CREATING CONSENSUS FEATURE SET")
        print("="*80)
        
        # Count appearances
        all_features = set(mi_features + lasso_features + rf_features)
        
        consensus = []
        for feature in all_features:
            count = sum([
                feature in mi_features,
                feature in lasso_features,
                feature in rf_features
            ])
            
            feature_type = next((k for k, v in self.feature_types.items() if feature in v), 'other')
            
            consensus.append({
                'feature': feature,
                'selection_count': count,
                'feature_type': feature_type,
                'in_mi': feature in mi_features,
                'in_lasso': feature in lasso_features,
                'in_rf': feature in rf_features
            })
        
        consensus_df = pd.DataFrame(consensus).sort_values('selection_count', ascending=False)
        
        # Prioritize features selected by at least 2 methods
        high_consensus = consensus_df[consensus_df['selection_count'] >= 2]
        
        # If no high consensus features, take top features from each method
        if len(high_consensus) == 0:
            print("\n⚠ No features selected by multiple methods")
            print("  Using top features from Random Forest (most reliable for imbalanced data)")
            high_consensus = consensus_df[consensus_df['in_rf']].head(50)
        
        print(f"\n✅ Consensus analysis:")
        print(f"   Total unique features: {len(consensus_df)}")
        print(f"   Selected by all 3 methods: {(consensus_df['selection_count'] == 3).sum()}")
        print(f"   Selected by 2+ methods: {(consensus_df['selection_count'] >= 2).sum()}")
        print(f"   Using for final set: {len(high_consensus)}")
        
        print(f"\nFeature type distribution in consensus set:")
        print(high_consensus['feature_type'].value_counts())
        
        # Save results
        output_file = self.output_dir / "tables" / "consensus_features.csv"
        consensus_df.to_csv(output_file, index=False)
        print(f"\n💾 Saved: {output_file}")
        
        # Create final feature list (prioritize CNV features)
        cnv_features = high_consensus[high_consensus['feature_type'] == 'cnv']['feature'].tolist()
        
        # Get top features from other types
        other_features = high_consensus[high_consensus['feature_type'] != 'cnv'].head(50)['feature'].tolist()
        
        # If we have very few CNV features, include all of them from any selection method
        if len(cnv_features) < 5:
            all_cnv = [f for f in self.feature_types['cnv'] if f in all_features]
            cnv_features = list(set(cnv_features + all_cnv[:10]))  # Add up to 10 CNV features
            print(f"\n⚠ Few CNV features in consensus, added CNV features from any method")
        
        final_features = cnv_features + other_features
        
        print(f"\n✅ Final feature set: {len(final_features)} features")
        print(f"   CNV features: {len(cnv_features)}")
        print(f"   Other features: {len(other_features)}")
        
        if len(cnv_features) > 0:
            print(f"\n📊 CNV features selected:")
            for i, feat in enumerate(cnv_features, 1):
                print(f"   {i}. {feat}")
        
        # Save final feature list
        final_features_df = pd.DataFrame({'feature': final_features})
        final_file = self.output_dir / "tables" / "final_selected_features.csv"
        final_features_df.to_csv(final_file, index=False)
        print(f"\n💾 Saved: {final_file}")
        
        return consensus_df, final_features
    
    def visualize_feature_selection(self, consensus_df):
        """Create visualizations of feature selection results"""
        print("\n" + "="*80)
        print("CREATING FEATURE SELECTION VISUALIZATIONS")
        print("="*80)
        
        # Figure 1: Feature type distribution by selection count
        fig, axes = plt.subplots(1, 2, figsize=(14, 6))
        
        # Left: Selection count distribution
        ax1 = axes[0]
        selection_counts = consensus_df['selection_count'].value_counts().sort_index()
        colors_map = {1: '#e74c3c', 2: '#f39c12', 3: '#27ae60'}
        colors = [colors_map.get(x, '#95a5a6') for x in selection_counts.index]
        ax1.bar(selection_counts.index, selection_counts.values, color=colors, alpha=0.7)
        ax1.set_xlabel('Number of Selection Methods', fontsize=12)
        ax1.set_ylabel('Number of Features', fontsize=12)
        ax1.set_title('Feature Distribution by Selection Count', fontsize=13, fontweight='bold')
        ax1.set_xticks(selection_counts.index)
        ax1.grid(axis='y', alpha=0.3)
        
        # Right: Feature type composition (for features selected by 2+ methods)
        ax2 = axes[1]
        high_consensus = consensus_df[consensus_df['selection_count'] >= 2]
        
        if len(high_consensus) > 0:
            type_counts = high_consensus['feature_type'].value_counts()
            colors = ['#3498db', '#e74c3c', '#2ecc71', '#f39c12'][:len(type_counts)]
            ax2.pie(type_counts.values, labels=type_counts.index, autopct='%1.1f%%',
                   colors=colors, startangle=90)
            ax2.set_title('Feature Type Distribution\n(Selected by 2+ Methods)', 
                         fontsize=13, fontweight='bold')
        else:
            ax2.text(0.5, 0.5, 'No features selected\nby 2+ methods', 
                    ha='center', va='center', fontsize=12)
            ax2.set_title('Feature Type Distribution\n(Selected by 2+ Methods)', 
                         fontsize=13, fontweight='bold')
        
        plt.tight_layout()
        
        output_file = self.output_dir / "figures" / "feature_selection_summary.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"💾 Saved: {output_file}")
        
        plt.close()
        
        # Figure 2: Top features by method
        fig, ax = plt.subplots(figsize=(12, 8))
        
        # Get top 30 features
        top_features = consensus_df.head(30)
        
        if len(top_features) > 0:
            # Create binary matrix
            methods = ['in_mi', 'in_lasso', 'in_rf']
            method_names = ['Mutual Info', 'LASSO', 'Random Forest']
            matrix = top_features[methods].astype(int).values
            
            # Heatmap
            im = ax.imshow(matrix.T, cmap='RdYlGn', aspect='auto', vmin=0, vmax=1)
            
            # Labels
            ax.set_yticks(range(len(method_names)))
            ax.set_yticklabels(method_names, fontsize=11)
            ax.set_xticks(range(len(top_features)))
            ax.set_xticklabels(top_features['feature'].tolist(), rotation=90, ha='right', fontsize=8)
            
            # Colorbar
            cbar = plt.colorbar(im, ax=ax)
            cbar.set_label('Selected', rotation=270, labelpad=20)
            
            ax.set_title('Top 30 Features: Selection Method Overlap', 
                        fontsize=13, fontweight='bold')
        
        plt.tight_layout()
        
        output_file = self.output_dir / "figures" / "feature_selection_heatmap.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"💾 Saved: {output_file}")
        
        plt.close()
    
    def run_selection(self):
        """Run complete feature selection pipeline"""
        print("\n" + "="*80)
        print("PHASE 2: FEATURE SELECTION FOR CNV-BASED METASTASIS PREDICTION")
        print("="*80)
        
        # Load data
        self.load_and_prepare_data()
        
        # Method 1: Mutual Information
        mi_features = self.mutual_information_selection(top_n=100)
        
        # Method 2: LASSO
        lasso_features = self.lasso_selection()
        
        # Method 3: Random Forest
        rf_features = self.random_forest_importance(top_n=100)
        
        # Create consensus
        consensus_df, final_features = self.create_consensus_features(
            mi_features, lasso_features, rf_features
        )
        
        # Visualize
        self.visualize_feature_selection(consensus_df)
        
        print("\n" + "="*80)
        print("✅ FEATURE SELECTION COMPLETE!")
        print("="*80)
        
        print(f"\nResults saved to: {self.output_dir}")
        print("\nGenerated files:")
        print("  1. tables/mutual_information_scores.csv")
        print("  2. tables/lasso_selected_features.csv")
        print("  3. tables/random_forest_importance.csv")
        print("  4. tables/consensus_features.csv")
        print("  5. tables/final_selected_features.csv ⭐ USE THIS FOR ML")
        print("  6. figures/feature_selection_summary.png")
        print("  7. figures/feature_selection_heatmap.png")
        
        return final_features

def main():
    """Main execution"""
    print("\n🔬 Starting Feature Selection for Metastasis Prediction\n")
    
    selector = FeatureSelector(
        data_file="data/processed/integrated_clean.csv",
        output_dir="results/phase2_feature_selection"
    )
    
    final_features = selector.run_selection()
    
    print(f"\n✅ Feature Selection Complete!")
    print(f"\n🎯 {len(final_features)} features selected for ML modeling")
    print("\n🚀 Phase 2 Complete! Ready for Phase 3: Machine Learning Models")

if __name__ == "__main__":
    main()
