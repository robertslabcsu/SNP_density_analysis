"""
SNP Density Analysis and Visualization

This script calculates Single Nucleotide Polymorphism (SNP) density across a multiple
sequence alignment file (FASTA format). It uses a non-overlapping window approach to count
polymorphic sites and generates a heatmap to visualize SNP density along the genome.

Dependencies:
- Biopython
- Matplotlib
- NumPy

Usage:
    python your_script_name.py
    
Ensure the alignment file is in the same directory or provide a full path.
"""

from Bio import AlignIO
import matplotlib.pyplot as plt
import numpy as np

def calculate_snp_density(alignment, window_size):
    """
    Calculates SNP counts and density in non-overlapping windows.
    
    A SNP is defined here as any alignment column containing more than one 
    nucleotide type, ignoring gap characters ('-').

    Args:
        alignment (Bio.Align.MultipleSeqAlignment): The aligned sequences.
        window_size (int): The size of the non-overlapping window.

    Returns:
        tuple: A tuple containing:
            - list: Center positions of each window.
            - list: The exact number of SNPs in each window.
            - list: The normalized SNP density (SNPs per 100 bp).
    """
    alignment_length = alignment.get_alignment_length()
    positions = []
    snp_counts = []
    snp_densities = []

    for i in range(0, alignment_length - window_size + 1, window_size):
        window = alignment[:, i:i + window_size]
        snp_count = 0
        for j in range(window_size):
            # Get unique characters in the current alignment column
            nucleotides = set(window[:, j])
            # Count as a SNP if more than one non-gap character exists
            if len({n for n in nucleotides if n != '-'}) > 1:
                snp_count += 1
        
        # Store results for the current window
        positions.append(i + window_size // 2)
        snp_counts.append(snp_count)
        snp_densities.append((snp_count / window_size) * 100)
        
    return positions, snp_counts, snp_densities

def plot_snp_density_heatmap(positions, snp_densities, window_size, output_file, title):
    """
    Plots a normalized SNP density heatmap from calculated density data.

    Args:
        positions (list): Center positions of each window.
        snp_densities (list): Normalized SNP density for each window.
        window_size (int): The size of the window used for calculations.
        output_file (str): Path to save the output plot image.
        title (str): The title for the plot.
    """
    heatmap_data = np.array([snp_densities])
    # Define the x-axis extent for the plot based on window positions
    extent = [positions[0] - window_size // 2,
              positions[-1] + window_size // 2,
              0, 1]

    plt.figure(figsize=(12, 2))
    # Set vmin and vmax to create a fixed color scale for consistent comparisons
    plt.imshow(heatmap_data, aspect='auto', cmap='viridis', extent=extent, vmin=0, vmax=50)
    plt.colorbar(label="SNPs per 100 bp")
    plt.xlabel("Genomic Position")
    plt.yticks([]) # Hide y-axis ticks as it's not meaningful here
    plt.title(title)
    plt.savefig(output_file, dpi=300, bbox_inches='tight') # dpi for resolution
    plt.show()
    print(f"Normalized SNP density heatmap saved to: {output_file}")

# --- User Configuration ---
alignment_file = "YOUR_MULTIPLE_ALIGNMENT.fasta"
window_size = 100  # Set the desired window size in base pairs
output_prefix = "snp_heatmap_prefix_"

# --- Run the analysis ---
try:
    alignment = AlignIO.read(alignment_file, "fasta")
    num_isolates = len(alignment)
    if num_isolates < 2:
        raise ValueError("Alignment must contain at least two sequences to find SNPs.")

    # 1. Calculate SNP counts and densities
    positions, snp_counts, snp_densities = calculate_snp_density(alignment, window_size)

    # 2. Output the raw SNP counts per window to the console
    print(f"SNP counts per {window_size} bp window:")
    for pos, count in zip(positions, snp_counts):
        start = pos - window_size // 2
        end = start + window_size
        print(f"Window {start}-{end}: {count} SNPs")

    # 3. Generate and save the heatmap visualization
    output_file = f"{output_prefix}{window_size}bp.png"
    title = (
        f"Normalized SNP Density (n={num_isolates}, "
        f"Window Size: {window_size} bp)"
    )
    plot_snp_density_heatmap(positions, snp_densities, window_size, output_file, title)

except FileNotFoundError:
    print(f"Error: Alignment file '{alignment_file}' not found.")
except ValueError as e:
    print(f"Error: {e}")
except Exception as e:
    print(f"An unexpected error occurred: {e}")