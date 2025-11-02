#!/usr/bin/env python3
"""
Phase 2 Master Runner - Execute All Phase 2 Analyses
Runs complete CNV discovery and feature selection pipeline
"""

import subprocess
import sys
from pathlib import Path

def run_script(script_name, description):
    """Run a Python script and handle errors"""
    print("\n" + "="*80)
    print(f"RUNNING: {description}")
    print("="*80)
    
    try:
        result = subprocess.run(
            [sys.executable, script_name],
            check=True,
            capture_output=False
        )
        print(f"\n✅ {description} - COMPLETE")
        return True
    except subprocess.CalledProcessError as e:
        print(f"\n❌ {description} - FAILED")
        print(f"Error: {e}")
        return False

def main():
    """Run all Phase 2 scripts in sequence"""
    print("\n" + "="*80)
    print("PHASE 2: COMPLETE CNV DISCOVERY & FEATURE SELECTION PIPELINE")
    print("="*80)
    print("\nThis will run:")
    print("  1. CNV differential analysis")
    print("  2. CNV-gene expression correlation")
    print("  3. Feature selection (mRMR, LASSO, RF)")
    print("\nEstimated time: 10-15 minutes\n")
    
    scripts = [
        ("src/phase2_cnv_analysis.py", "CNV Differential Analysis"),
        ("src/phase2_cnv_gene_correlation.py", "CNV-Gene Correlation"),
        ("src/phase2_feature_selection.py", "Feature Selection")
    ]
    
    results = {}
    
    for script, description in scripts:
        success = run_script(script, description)
        results[description] = success
        
        if not success:
            print(f"\n⚠ Warning: {description} failed but continuing...")
    
    # Final summary
    print("\n" + "="*80)
    print("PHASE 2 EXECUTION SUMMARY")
    print("="*80)
    
    for description, success in results.items():
        status = "✅ SUCCESS" if success else "❌ FAILED"
        print(f"{status}: {description}")
    
    total_success = sum(results.values())
    total_scripts = len(results)
    
    print(f"\nCompleted: {total_success}/{total_scripts} scripts")
    
    if total_success == total_scripts:
        print("\n🎉 PHASE 2 COMPLETE!")
        print("\n📊 Results available in: results/phase2_*/")
        print("\n🚀 Ready for Phase 3: Machine Learning Model Development")
    else:
        print("\n⚠ Some scripts failed. Review errors above.")

if __name__ == "__main__":
    main()
