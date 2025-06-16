# Human Proteome Analysis Pipeline

This Python pipeline performs comprehensive analysis of the human proteome, including:
- Downloading and parsing the UniProt human proteome
- Cleaning and deduplication (longest sequence per gene)
- Annotation with gene symbol and Entrez ID
- Calculation of net charge and isoelectric point (pI)
- Visualization of charge and pI distributions
- Unique k-mer (n-mer) analysis per protein
- All-vs-all sequence similarity (Jaccard + length penalty)
- k-mer uniqueness statistics
- Charge landscape (sliding window) analysis
- Utility functions for k-mer charge/volume traces

## Requirements
- Python 3.8+
- See `requirements.txt` for all dependencies

## Installation
```bash
pip install -r requirements.txt
```

## Usage
Run the main pipeline:
```bash
python main.py
```

## Outputs
- `protein_charge_pi_annotations.csv`: Annotated protein table
- `protein_unique_kmers.csv`: Shortest unique k-mer per protein
- `protein_unique_kmer_counts.csv`: Unique k-mer counts per protein
- `subset_distance_matrix.csv`: All-vs-all distance matrix (subset)
- `kmer_uniqueness_summary.csv`: k-mer uniqueness summary
- `charge_landscape_summary.csv`: Charge landscape (sliding window)
- `isoelectric_point_distribution.png`: pI distribution plot
- `net_charge_distribution.png`: Net charge distribution plot

## Notes
- The pipeline uses UniProt and MyGene.info APIs for data and annotation.
- For large-scale k-mer analysis, memory and CPU usage may be high.

## Credits
- Original R pipeline: Diogo M. Camacho
- Python translation and optimization: [Your Name] 