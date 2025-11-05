#!/usr/bin/env python3
"""
Phase 3: Machine Learning Models for CNV-Based Metastasis Prediction
Trains and evaluates multiple interpretable ML models
RESEARCH OBJECTIVE: Predict liver/distant metastasis using multi-omics CNV features
"""

import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm import tqdm
import pickle
import warnings
warnings.filterwarnings('ignore')

# ML models
from sklearn.model_selection import StratifiedKFold, cross_val_score, train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    roc_auc_score, accuracy_score, precision_score, recall_score, 
    f1_score, confusion_matrix, roc_curve, precision_recall_curve,
    classification_report
)
import xgboost as xgb
import lightgbm as lgb
from sklearn.neural_network import MLPClassifier

# Interpretability
import shap

class MetastasisMLPipeline:
    """Complete ML pipeline for metastasis prediction"""
    
    def __init__(self, 
                 data_file="data/processed/integrated_clean.csv",
                 features_file="results/phase2_feature_selection/tables/final_features_list.csv",
                 output_dir="results/phase3_ml_models"):
        
        self.data_file = Path(data_file)
        self.features_file = Path(features_file)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        # Create subdirectories
        (self.output_dir / "models").mkdir(exist_ok=True)
        (self.output_dir / "figures").mkdir(exist_ok=True)
        (self.output_dir / "tables").mkdir(exist_ok=True)
        (self.output_dir / "shap").mkdir(exist_ok=True)
        
        self.models = {}
        self.results = {}
        self.cv_results = {}
    
    def load_data(self):
        """Load data and selected features"""
        print("="*80)
        print("LOADING DATA AND FEATURES")
        print("="*80)
        
        # Load full data
        data = pd.read_csv(self.data_file)
        
        # Load selected features
        selected_features = pd.read_csv(self.features_file)['feature'].tolist()
        
        # Filter to selected features that exist in data
        available_features = [f for f in selected_features if f in data.columns]
        
        print(f"\n✅ Data loaded:")
        print(f"   Total samples: {len(data)}")
        print(f"   Selected features: {len(selected_features)}")
        print(f"   Available features: {len(available_features)}")
        
        # Prepare X and y
        X = data[available_features].copy()
        y = data['has_metastasis'].values
        patient_ids = data['patient_id'].values
        
        # Handle missing values (shouldn't be many after Phase 2)
        X = X.fillna(X.median())
        
        print(f"\n📊 Class distribution:")
        unique, counts = np.unique(y, return_counts=True)
        for label, count in zip(unique, counts):
            print(f"   Class {label}: {count} ({count/len(y)*100:.1f}%)")
        
        self.X = X
        self.y = y
        self.patient_ids = patient_ids
        self.feature_names = available_features
        
        return X, y
    
    def prepare_train_test_split(self, test_size=0.2, random_state=42):
        """Create stratified train-test split"""
        print("\n" + "="*80)
        print("CREATING TRAIN-TEST SPLIT")
        print("="*80)
        
        # Stratified split
        X_train, X_test, y_train, y_test, idx_train, idx_test = train_test_split(
            self.X, self.y, np.arange(len(self.y)),
            test_size=test_size,
            random_state=random_state,
            stratify=self.y
        )
        
        # Scale features
        self.scaler = StandardScaler()
        X_train_scaled = self.scaler.fit_transform(X_train)
        X_test_scaled = self.scaler.transform(X_test)
        
        print(f"\n✅ Data split:")
        print(f"   Training set: {len(X_train)} samples")
        print(f"   Test set: {len(X_test)} samples")
        print(f"   Features: {X_train.shape[1]}")
        
        print(f"\n   Training class distribution:")
        unique, counts = np.unique(y_train, return_counts=True)
        for label, count in zip(unique, counts):
            print(f"      Class {label}: {count} ({count/len(y_train)*100:.1f}%)")
        
        self.X_train = X_train
        self.X_test = X_test
        self.X_train_scaled = X_train_scaled
        self.X_test_scaled = X_test_scaled
        self.y_train = y_train
        self.y_test = y_test
        
        return X_train_scaled, X_test_scaled, y_train, y_test
    
    def train_random_forest(self):
        """Train Random Forest model"""
        print("\n" + "="*80)
        print("MODEL 1: RANDOM FOREST")
        print("="*80)
        
        print("\nTraining Random Forest with 5-fold CV...")
        
        # Model with class balancing
        rf = RandomForestClassifier(
            n_estimators=200,
            max_depth=15,
            min_samples_split=5,
            min_samples_leaf=2,
            max_features='sqrt',
            random_state=42,
            n_jobs=-1,
            class_weight='balanced',
            oob_score=True
        )
        
        # Cross-validation
        cv_scores = cross_val_score(
            rf, self.X_train_scaled, self.y_train,
            cv=5, scoring='roc_auc', n_jobs=-1
        )
        
        print(f"   Cross-validation AUC: {cv_scores.mean():.4f} ± {cv_scores.std():.4f}")
        
        # Train on full training set
        rf.fit(self.X_train_scaled, self.y_train)
        
        # Predict
        y_pred_proba = rf.predict_proba(self.X_test_scaled)[:, 1]
        y_pred = rf.predict(self.X_test_scaled)
        
        # Evaluate
        results = self.evaluate_model(y_pred, y_pred_proba, "Random Forest")
        results['cv_auc'] = cv_scores.mean()
        results['cv_auc_std'] = cv_scores.std()
        results['oob_score'] = rf.oob_score_
        
        self.models['random_forest'] = rf
        self.results['random_forest'] = results
        self.cv_results['random_forest'] = cv_scores
        
        print(f"\n✅ Random Forest Results:")
        print(f"   Test AUC: {results['auc']:.4f}")
        print(f"   Test Accuracy: {results['accuracy']:.4f}")
        print(f"   OOB Score: {rf.oob_score_:.4f}")
        
        return rf, results
    
    def train_xgboost(self):
        """Train XGBoost model"""
        print("\n" + "="*80)
        print("MODEL 2: XGBOOST")
        print("="*80)
        
        print("\nTraining XGBoost with 5-fold CV...")
        
        # Calculate scale_pos_weight for imbalanced data
        scale_pos_weight = (self.y_train == 0).sum() / (self.y_train == 1).sum()
        
        xgb_model = xgb.XGBClassifier(
            n_estimators=200,
            max_depth=6,
            learning_rate=0.05,
            subsample=0.8,
            colsample_bytree=0.8,
            gamma=1,
            min_child_weight=3,
            scale_pos_weight=scale_pos_weight,
            random_state=42,
            n_jobs=-1,
            eval_metric='logloss'
        )
        
        # Cross-validation
        cv_scores = cross_val_score(
            xgb_model, self.X_train_scaled, self.y_train,
            cv=5, scoring='roc_auc', n_jobs=-1
        )
        
        print(f"   Cross-validation AUC: {cv_scores.mean():.4f} ± {cv_scores.std():.4f}")
        
        # Train
        xgb_model.fit(
            self.X_train_scaled, self.y_train,
            eval_set=[(self.X_test_scaled, self.y_test)],
            verbose=False
        )
        
        # Predict
        y_pred_proba = xgb_model.predict_proba(self.X_test_scaled)[:, 1]
        y_pred = xgb_model.predict(self.X_test_scaled)
        
        # Evaluate
        results = self.evaluate_model(y_pred, y_pred_proba, "XGBoost")
        results['cv_auc'] = cv_scores.mean()
        results['cv_auc_std'] = cv_scores.std()
        
        self.models['xgboost'] = xgb_model
        self.results['xgboost'] = results
        self.cv_results['xgboost'] = cv_scores
        
        print(f"\n✅ XGBoost Results:")
        print(f"   Test AUC: {results['auc']:.4f}")
        print(f"   Test Accuracy: {results['accuracy']:.4f}")
        
        return xgb_model, results
    
    def train_lightgbm(self):
        """Train LightGBM model"""
        print("\n" + "="*80)
        print("MODEL 3: LIGHTGBM")
        print("="*80)
        
        print("\nTraining LightGBM with 5-fold CV...")
        
        # Calculate scale_pos_weight
        scale_pos_weight = (self.y_train == 0).sum() / (self.y_train == 1).sum()
        
        lgb_model = lgb.LGBMClassifier(
            n_estimators=200,
            max_depth=8,
            learning_rate=0.05,
            num_leaves=31,
            subsample=0.8,
            colsample_bytree=0.8,
            min_child_samples=5,
            scale_pos_weight=scale_pos_weight,
            random_state=42,
            n_jobs=-1,
            verbose=-1
        )
        
        # Cross-validation
        cv_scores = cross_val_score(
            lgb_model, self.X_train_scaled, self.y_train,
            cv=5, scoring='roc_auc', n_jobs=-1
        )
        
        print(f"   Cross-validation AUC: {cv_scores.mean():.4f} ± {cv_scores.std():.4f}")
        
        # Train
        lgb_model.fit(self.X_train_scaled, self.y_train)
        
        # Predict
        y_pred_proba = lgb_model.predict_proba(self.X_test_scaled)[:, 1]
        y_pred = lgb_model.predict(self.X_test_scaled)
        
        # Evaluate
        results = self.evaluate_model(y_pred, y_pred_proba, "LightGBM")
        results['cv_auc'] = cv_scores.mean()
        results['cv_auc_std'] = cv_scores.std()
        
        self.models['lightgbm'] = lgb_model
        self.results['lightgbm'] = results
        self.cv_results['lightgbm'] = cv_scores
        
        print(f"\n✅ LightGBM Results:")
        print(f"   Test AUC: {results['auc']:.4f}")
        print(f"   Test Accuracy: {results['accuracy']:.4f}")
        
        return lgb_model, results
    
    def train_neural_network(self):
        """Train Neural Network model"""
        print("\n" + "="*80)
        print("MODEL 4: NEURAL NETWORK")
        print("="*80)
        
        print("\nTraining Neural Network with 5-fold CV...")
        
        # MLP with class balancing
        nn_model = MLPClassifier(
            hidden_layer_sizes=(128, 64, 32),
            activation='relu',
            solver='adam',
            alpha=0.01,
            batch_size=32,
            learning_rate='adaptive',
            learning_rate_init=0.001,
            max_iter=500,
            random_state=42,
            early_stopping=True,
            validation_fraction=0.2,
            n_iter_no_change=20,
            verbose=False
        )
        
        # Cross-validation
        cv_scores = cross_val_score(
            nn_model, self.X_train_scaled, self.y_train,
            cv=5, scoring='roc_auc', n_jobs=-1
        )
        
        print(f"   Cross-validation AUC: {cv_scores.mean():.4f} ± {cv_scores.std():.4f}")
        
        # Train
        nn_model.fit(self.X_train_scaled, self.y_train)
        
        # Predict
        y_pred_proba = nn_model.predict_proba(self.X_test_scaled)[:, 1]
        y_pred = nn_model.predict(self.X_test_scaled)
        
        # Evaluate
        results = self.evaluate_model(y_pred, y_pred_proba, "Neural Network")
        results['cv_auc'] = cv_scores.mean()
        results['cv_auc_std'] = cv_scores.std()
        
        self.models['neural_network'] = nn_model
        self.results['neural_network'] = results
        self.cv_results['neural_network'] = cv_scores
        
        print(f"\n✅ Neural Network Results:")
        print(f"   Test AUC: {results['auc']:.4f}")
        print(f"   Test Accuracy: {results['accuracy']:.4f}")
        
        return nn_model, results
    
    def evaluate_model(self, y_pred, y_pred_proba, model_name):
        """Comprehensive model evaluation"""
        
        results = {
            'model': model_name,
            'auc': roc_auc_score(self.y_test, y_pred_proba),
            'accuracy': accuracy_score(self.y_test, y_pred),
            'precision': precision_score(self.y_test, y_pred, zero_division=0),
            'recall': recall_score(self.y_test, y_pred, zero_division=0),
            'f1': f1_score(self.y_test, y_pred, zero_division=0),
            'specificity': None,
            'y_pred': y_pred,
            'y_pred_proba': y_pred_proba
        }
        
        # Calculate specificity
        tn, fp, fn, tp = confusion_matrix(self.y_test, y_pred).ravel()
        results['specificity'] = tn / (tn + fp) if (tn + fp) > 0 else 0
        results['sensitivity'] = results['recall']  # Same as recall
        
        return results
    
    def compare_models(self):
        """Compare all models"""
        print("\n" + "="*80)
        print("MODEL COMPARISON")
        print("="*80)
        
        # Create comparison table
        comparison = []
        for model_name, results in self.results.items():
            comparison.append({
                'Model': results['model'],
                'CV_AUC': f"{results.get('cv_auc', 0):.4f} ± {results.get('cv_auc_std', 0):.4f}",
                'Test_AUC': results['auc'],
                'Accuracy': results['accuracy'],
                'Precision': results['precision'],
                'Recall': results['recall'],
                'F1-Score': results['f1'],
                'Specificity': results['specificity']
            })
        
        comparison_df = pd.DataFrame(comparison)
        comparison_df = comparison_df.sort_values('Test_AUC', ascending=False)
        
        print("\n📊 Performance Comparison:")
        print(comparison_df.to_string(index=False))
        
        # Save comparison
        output_file = self.output_dir / "tables" / "model_comparison.csv"
        comparison_df.to_csv(output_file, index=False)
        print(f"\n💾 Saved: {output_file}")
        
        # Find best model
        best_model_name = comparison_df.iloc[0]['Model']
        best_model_key = [k for k, v in self.results.items() if v['model'] == best_model_name][0]
        
        print(f"\n🏆 Best Model: {best_model_name}")
        print(f"   Test AUC: {comparison_df.iloc[0]['Test_AUC']:.4f}")
        
        self.best_model_name = best_model_key
        
        return comparison_df
    
    def create_roc_curves(self):
        """Create ROC curves for all models"""
        print("\n" + "="*80)
        print("CREATING ROC CURVES")
        print("="*80)
        
        fig, ax = plt.subplots(figsize=(10, 8))
        
        colors = ['#3498db', '#e74c3c', '#2ecc71', '#f39c12']
        
        for i, (model_name, results) in enumerate(self.results.items()):
            fpr, tpr, _ = roc_curve(self.y_test, results['y_pred_proba'])
            auc = results['auc']
            
            ax.plot(fpr, tpr, color=colors[i], linewidth=2, 
                   label=f"{results['model']} (AUC = {auc:.3f})")
        
        # Diagonal line
        ax.plot([0, 1], [0, 1], 'k--', linewidth=1, label='Random (AUC = 0.500)')
        
        ax.set_xlabel('False Positive Rate', fontsize=12)
        ax.set_ylabel('True Positive Rate', fontsize=12)
        ax.set_title('ROC Curves: CNV-Based Metastasis Prediction', 
                    fontsize=13, fontweight='bold')
        ax.legend(loc='lower right', fontsize=10)
        ax.grid(alpha=0.3)
        
        plt.tight_layout()
        
        output_file = self.output_dir / "figures" / "roc_curves_comparison.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"💾 Saved: {output_file}")
        
        plt.close()
    
    def create_confusion_matrices(self):
        """Create confusion matrices for all models"""
        print("\n" + "="*80)
        print("CREATING CONFUSION MATRICES")
        print("="*80)
        
        fig, axes = plt.subplots(2, 2, figsize=(14, 12))
        axes = axes.flatten()
        
        for idx, (model_name, results) in enumerate(self.results.items()):
            ax = axes[idx]
            
            cm = confusion_matrix(self.y_test, results['y_pred'])
            
            # Normalize
            cm_norm = cm.astype('float') / cm.sum(axis=1)[:, np.newaxis]
            
            # Plot
            sns.heatmap(cm_norm, annot=cm, fmt='d', cmap='Blues', 
                       ax=ax, cbar=True, square=True,
                       xticklabels=['No Metastasis', 'Metastasis'],
                       yticklabels=['No Metastasis', 'Metastasis'])
            
            ax.set_title(f"{results['model']}\n(AUC = {results['auc']:.3f})", 
                        fontsize=12, fontweight='bold')
            ax.set_ylabel('True Label', fontsize=11)
            ax.set_xlabel('Predicted Label', fontsize=11)
        
        plt.tight_layout()
        
        output_file = self.output_dir / "figures" / "confusion_matrices.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"💾 Saved: {output_file}")
        
        plt.close()
    
    def shap_analysis(self, model_name='best'):
        """SHAP interpretability analysis"""
        print("\n" + "="*80)
        print("SHAP INTERPRETABILITY ANALYSIS")
        print("="*80)
        
        if model_name == 'best':
            model_name = self.best_model_name
        
        model = self.models[model_name]
        model_display_name = self.results[model_name]['model']
        
        print(f"\nAnalyzing: {model_display_name}")
        print("Calculating SHAP values (this may take a few minutes)...")
        
        # Create SHAP explainer
        if model_name in ['random_forest', 'xgboost', 'lightgbm']:
            explainer = shap.TreeExplainer(model)
            shap_values = explainer.shap_values(self.X_test_scaled)
            
            # For binary classification, take positive class
            if isinstance(shap_values, list):
                shap_values = shap_values[1]
        else:
            # For neural network
            explainer = shap.KernelExplainer(
                model.predict_proba, 
                shap.sample(self.X_train_scaled, 100)
            )
            shap_values = explainer.shap_values(self.X_test_scaled[:100])  # Sample for speed
            if isinstance(shap_values, list):
                shap_values = shap_values[1]
        
        print("✅ SHAP values calculated")
        
        # Feature importance from SHAP
        shap_importance = pd.DataFrame({
            'feature': self.feature_names,
            'importance': np.abs(shap_values).mean(axis=0)
        }).sort_values('importance', ascending=False)
        
        # Save
        output_file = self.output_dir / "tables" / f"shap_importance_{model_name}.csv"
        shap_importance.to_csv(output_file, index=False)
        print(f"💾 Saved: {output_file}")
        
        # Top 20 features
        print(f"\n🎯 Top 20 Most Important Features (SHAP):")
        print(shap_importance.head(20).to_string(index=False))
        
        # Create SHAP summary plot
        plt.figure(figsize=(12, 10))
        shap.summary_plot(
            shap_values, 
            self.X_test_scaled, 
            feature_names=self.feature_names,
            max_display=20,
            show=False
        )
        plt.title(f'SHAP Feature Importance: {model_display_name}', 
                 fontsize=14, fontweight='bold', pad=20)
        plt.tight_layout()
        
        output_file = self.output_dir / "shap" / f"shap_summary_{model_name}.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"💾 Saved: {output_file}")
        plt.close()
        
        return shap_values, shap_importance
    
    def save_best_model(self):
        """Save the best performing model"""
        print("\n" + "="*80)
        print("SAVING BEST MODEL")
        print("="*80)
        
        best_model = self.models[self.best_model_name]
        
        # Save model
        model_file = self.output_dir / "models" / "best_model.pkl"
        with open(model_file, 'wb') as f:
            pickle.dump(best_model, f)
        print(f"💾 Saved model: {model_file}")
        
        # Save scaler
        scaler_file = self.output_dir / "models" / "scaler.pkl"
        with open(scaler_file, 'wb') as f:
            pickle.dump(self.scaler, f)
        print(f"💾 Saved scaler: {scaler_file}")
        
        # Save feature names
        features_file = self.output_dir / "models" / "feature_names.txt"
        with open(features_file, 'w') as f:
            f.write('\n'.join(self.feature_names))
        print(f"💾 Saved features: {features_file}")
        
        # Save model info
        info = {
            'model_name': self.best_model_name,
            'model_type': self.results[self.best_model_name]['model'],
            'test_auc': self.results[self.best_model_name]['auc'],
            'cv_auc': self.results[self.best_model_name].get('cv_auc', 0),
            'n_features': len(self.feature_names),
            'n_samples_train': len(self.X_train),
            'n_samples_test': len(self.X_test)
        }
        
        info_df = pd.DataFrame([info])
        info_file = self.output_dir / "models" / "model_info.csv"
        info_df.to_csv(info_file, index=False)
        print(f"💾 Saved info: {info_file}")
    
    def run_complete_pipeline(self):
        """Run complete ML pipeline"""
        print("\n" + "="*80)
        print("PHASE 3: MACHINE LEARNING MODEL DEVELOPMENT")
        print("RESEARCH OBJECTIVE: CNV-Based Metastasis Prediction")
        print("="*80)
        
        # 1. Load data
        self.load_data()
        
        # 2. Train-test split
        self.prepare_train_test_split()
        
        # 3. Train models
        self.train_random_forest()
        self.train_xgboost()
        self.train_lightgbm()
        self.train_neural_network()
        
        # 4. Compare models
        comparison = self.compare_models()
        
        # 5. Visualizations
        self.create_roc_curves()
        self.create_confusion_matrices()
        
        # 6. SHAP analysis
        shap_values, shap_importance = self.shap_analysis()
        
        # 7. Save best model
        self.save_best_model()
        
        print("\n" + "="*80)
        print("✅ PHASE 3 COMPLETE!")
        print("="*80)
        
        print(f"\n🎯 Results Summary:")
        print(f"   Best Model: {self.results[self.best_model_name]['model']}")
        print(f"   Test AUC: {self.results[self.best_model_name]['auc']:.4f}")
        print(f"   Test Accuracy: {self.results[self.best_model_name]['accuracy']:.4f}")
        
        print(f"\n📁 All results saved to: {self.output_dir}")
        print(f"\n🚀 Ready for Phase 4: Tool Development & Deployment!")

def main():
    """Main execution"""
    print("\n🤖 Starting Phase 3: Machine Learning Models\n")
    
    pipeline = MetastasisMLPipeline(
        data_file="data/processed/integrated_clean.csv",
        features_file="results/phase2_feature_selection/tables/final_features_list.csv",
        output_dir="results/phase3_ml_models"
    )
    
    pipeline.run_complete_pipeline()
    
    print("\n✅ Machine Learning Pipeline Complete!")

if __name__ == "__main__":
    main()
