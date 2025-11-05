#!/usr/bin/env python3
"""
CNV-Based Metastasis Prediction - Command Line Tool
Loads trained model and makes predictions on new data
"""

import argparse
import pandas as pd
import numpy as np
import pickle
from pathlib import Path
import sys

class MetastasisPredictor:
    """Command-line predictor for COAD metastasis"""
    
    def __init__(self, model_dir="results/phase3_ml_models/models"):
        self.model_dir = Path(model_dir)
        self.load_model()
    
    def load_model(self):
        """Load trained model and preprocessing objects"""
        print("Loading trained model...")
        
        try:
            # Load model
            model_file = self.model_dir / "best_model.pkl"
            with open(model_file, 'rb') as f:
                self.model = pickle.load(f)
            print(f"✓ Model loaded: {model_file}")
            
            # Load scaler
            scaler_file = self.model_dir / "scaler.pkl"
            with open(scaler_file, 'rb') as f:
                self.scaler = pickle.load(f)
            print(f"✓ Scaler loaded")
            
            # Load feature names
            features_file = self.model_dir / "feature_names.txt"
            with open(features_file, 'r') as f:
                self.feature_names = [line.strip() for line in f]
            print(f"✓ Features loaded: {len(self.feature_names)}")
            
            # Load label encoders
            encoders_file = self.model_dir / "label_encoders.pkl"
            with open(encoders_file, 'rb') as f:
                self.label_encoders = pickle.load(f)
            print(f"✓ Label encoders loaded")
            
            print("\n✅ Model ready for predictions!\n")
            
        except Exception as e:
            print(f"❌ Error loading model: {e}")
            sys.exit(1)
    
    def preprocess_input(self, data):
        """Preprocess input data to match training format"""
        print("Preprocessing input data...")
        
        # Ensure we have all required features
        missing_features = set(self.feature_names) - set(data.columns)
        if missing_features:
            print(f"⚠ Missing features: {len(missing_features)}")
            # Fill missing features with median
            for feat in missing_features:
                data[feat] = 0
        
        # Select features in correct order
        X = data[self.feature_names].copy()
        
        # Handle categorical encoding
        for col, encoder in self.label_encoders.items():
            if col in X.columns:
                X[col] = X[col].fillna('Unknown')
                try:
                    X[col] = encoder.transform(X[col].astype(str))
                except:
                    X[col] = 0
        
        # Fill missing numeric values
        X = X.fillna(0)
        
        # Scale
        X_scaled = self.scaler.transform(X)
        
        print(f"✓ Data preprocessed: {X_scaled.shape}")
        
        return X_scaled
    
    def predict(self, input_file, output_file=None):
        """Make predictions on input file"""
        print("="*80)
        print("CNV-BASED METASTASIS PREDICTION")
        print("="*80 + "\n")
        
        # Load input data
        print(f"Loading input: {input_file}")
        try:
            data = pd.read_csv(input_file)
            print(f"✓ Loaded: {len(data)} samples\n")
        except Exception as e:
            print(f"❌ Error loading file: {e}")
            sys.exit(1)
        
        # Keep patient IDs if present
        patient_ids = data['patient_id'].values if 'patient_id' in data.columns else np.arange(len(data))
        
        # Preprocess
        X = self.preprocess_input(data)
        
        # Predict
        print("Making predictions...\n")
        y_pred_proba = self.model.predict_proba(X)[:, 1]
        y_pred = (y_pred_proba > 0.5).astype(int)
        
        # Create results
        results = pd.DataFrame({
            'patient_id': patient_ids,
            'metastasis_probability': y_pred_proba,
            'metastasis_prediction': y_pred,
            'risk_category': pd.cut(y_pred_proba, 
                                   bins=[0, 0.3, 0.7, 1.0],
                                   labels=['Low Risk', 'Medium Risk', 'High Risk'])
        })
        
        # Print summary
        print("="*80)
        print("PREDICTION SUMMARY")
        print("="*80)
        print(f"\nTotal samples: {len(results)}")
        print(f"\nPredicted metastasis:")
        print(f"  Yes: {(results['metastasis_prediction'] == 1).sum()} ({(results['metastasis_prediction'] == 1).sum()/len(results)*100:.1f}%)")
        print(f"  No:  {(results['metastasis_prediction'] == 0).sum()} ({(results['metastasis_prediction'] == 0).sum()/len(results)*100:.1f}%)")
        
        print(f"\nRisk categories:")
        print(results['risk_category'].value_counts().to_string())
        
        print(f"\nTop 10 high-risk patients:")
        top_risk = results.nlargest(10, 'metastasis_probability')[['patient_id', 'metastasis_probability', 'risk_category']]
        print(top_risk.to_string(index=False))
        
        # Save results
        if output_file:
            results.to_csv(output_file, index=False)
            print(f"\n✅ Results saved: {output_file}")
        
        return results

def main():
    """Main CLI interface"""
    parser = argparse.ArgumentParser(
        description='CNV-Based Metastasis Prediction Tool',
        epilog='Example: python predict_cli.py --input patient_data.csv --output predictions.csv'
    )
    
    parser.add_argument('--input', '-i', required=True,
                       help='Input CSV file with patient multi-omics data')
    parser.add_argument('--output', '-o', default='predictions.csv',
                       help='Output CSV file for predictions (default: predictions.csv)')
    parser.add_argument('--model-dir', '-m', default='results/phase3_ml_models/models',
                       help='Directory containing trained model files')
    
    args = parser.parse_args()
    
    # Create predictor
    predictor = MetastasisPredictor(model_dir=args.model_dir)
    
    # Make predictions
    results = predictor.predict(args.input, args.output)
    
    print("\n" + "="*80)
    print("✅ PREDICTION COMPLETE!")
    print("="*80)

if __name__ == "__main__":
    main()
