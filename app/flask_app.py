#!/usr/bin/env python3
"""
CNV-Based Metastasis Prediction - Web Application
Flask-based interactive web interface
"""

from flask import Flask, render_template, request, jsonify, send_file
import pandas as pd
import numpy as np
import pickle
import plotly.graph_objects as go
import plotly.express as px
from pathlib import Path
import io
import base64

app = Flask(__name__)
app.config['MAX_CONTENT_LENGTH'] = 16 * 1024 * 1024  # 16MB max file size

class ModelPredictor:
    """Model wrapper for web app"""
    
    def __init__(self, model_dir="../results/phase3_ml_models/models"):
        self.model_dir = Path(model_dir)
        self.load_model()
    
    def load_model(self):
        """Load model components"""
        with open(self.model_dir / "best_model.pkl", 'rb') as f:
            self.model = pickle.load(f)
        with open(self.model_dir / "scaler.pkl", 'rb') as f:
            self.scaler = pickle.load(f)
        with open(self.model_dir / "feature_names.txt", 'r') as f:
            self.feature_names = [line.strip() for line in f]
        with open(self.model_dir / "label_encoders.pkl", 'rb') as f:
            self.encoders = pickle.load(f)
    
    def predict(self, data):
        """Make prediction"""
        # Preprocess
        X = data[self.feature_names].copy() if all(f in data.columns for f in self.feature_names) else data.copy()
        
        # Encode categoricals
        for col, enc in self.encoders.items():
            if col in X.columns:
                X[col] = X[col].fillna('Unknown')
                try:
                    X[col] = enc.transform(X[col].astype(str))
                except:
                    X[col] = 0
        
        # Fill missing
        X = X.fillna(0)
        
        # Ensure correct features
        for feat in self.feature_names:
            if feat not in X.columns:
                X[feat] = 0
        X = X[self.feature_names]
        
        # Scale and predict
        X_scaled = self.scaler.transform(X)
        proba = self.model.predict_proba(X_scaled)[:, 1]
        
        return proba

# Initialize predictor
predictor = ModelPredictor()

@app.route('/')
def index():
    """Home page"""
    return render_template('index.html')

@app.route('/predict', methods=['POST'])
def predict():
    """Handle prediction requests"""
    try:
        # Get uploaded file
        file = request.files['file']
        
        # Read data
        data = pd.read_csv(file)
        
        # Make predictions
        probabilities = predictor.predict(data)
        predictions = (probabilities > 0.5).astype(int)
        
        # Create results
        results = pd.DataFrame({
            'patient_id': data['patient_id'] if 'patient_id' in data.columns else range(len(data)),
            'probability': probabilities,
            'prediction': ['Metastasis' if p == 1 else 'No Metastasis' for p in predictions],
            'risk': ['High' if p > 0.7 else 'Medium' if p > 0.3 else 'Low' for p in probabilities]
        })
        
        # Create visualizations
        fig1 = create_probability_distribution(probabilities)
        fig2 = create_risk_pie_chart(results)
        
        return jsonify({
            'success': True,
            'results': results.to_dict('records'),
            'plot1': fig1.to_html(include_plotlyjs=False),
            'plot2': fig2.to_html(include_plotlyjs=False)
        })
        
    except Exception as e:
        return jsonify({'success': False, 'error': str(e)})

@app.route('/download/<format>')
def download(format):
    """Download results"""
    # Implementation for downloading results
    pass

def create_probability_distribution(probabilities):
    """Create probability distribution plot"""
    fig = go.Figure()
    fig.add_trace(go.Histogram(
        x=probabilities,
        nbinsx=20,
        name='Distribution',
        marker_color='#3498db'
    ))
    fig.update_layout(
        title='Metastasis Probability Distribution',
        xaxis_title='Probability',
        yaxis_title='Count',
        template='plotly_white'
    )
    return fig

def create_risk_pie_chart(results):
    """Create risk category pie chart"""
    risk_counts = results['risk'].value_counts()
    fig = go.Figure(data=[go.Pie(
        labels=risk_counts.index,
        values=risk_counts.values,
        marker=dict(colors=['#27ae60', '#f39c12', '#e74c3c'])
    )])
    fig.update_layout(
        title='Risk Category Distribution',
        template='plotly_white'
    )
    return fig

if __name__ == '__main__':
    app.run(debug=True, host='0.0.0.0', port=5000)
