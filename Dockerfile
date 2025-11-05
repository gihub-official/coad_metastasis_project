# CNV-Based Metastasis Prediction - Docker Image
FROM python:3.10-slim

# Set working directory
WORKDIR /app

# Install system dependencies
RUN apt-get update && apt-get install -y \
    build-essential \
    curl \
    git \
    && rm -rf /var/lib/apt/lists/*

# Copy requirements
COPY requirements.txt .

# Install Python dependencies
RUN pip install --no-cache-dir -r requirements.txt

# Copy application files
COPY . .

# Create necessary directories
RUN mkdir -p results/phase3_ml_models/models \
    && mkdir -p data/input \
    && mkdir -p data/output

# Set environment variables
ENV PYTHONUNBUFFERED=1
ENV FLASK_APP=app/flask_app.py

# Expose Flask port
EXPOSE 5000

# Health check
HEALTHCHECK --interval=30s --timeout=10s --start-period=5s --retries=3 \
    CMD curl -f http://localhost:5000/ || exit 1

# Default command (can be overridden)
CMD ["python", "app/flask_app.py"]
