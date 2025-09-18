# SNP Density Analysis and Visualization

A Python script to calculate and visualize Single Nucleotide Polymorphism (SNP) density from a multiple sequence alignment file (FASTA).

This script uses a non-overlapping window approach to count polymorphic sites and generates a heat map to show regions of high and low genetic variation.

## Requirements

- Biopython

- Matplotlib

- NumPy

Install them using pip:

```
pip install biopython matplotlib numpy
```

## Usage

1. **Configure**: Open the script and set the following variables:
```
alignment_file = "YOUR_ALIGNMENT.fasta"
window_size = 100
output_prefix = "snp_heatmap_"
```
2. **Run**: Execute the script from your terminal:
```
python your_script_name.py
```
The script will print raw SNP counts to the console and save a heatmap image (e.g., snp_heatmap_100bp.png) in the same directory.