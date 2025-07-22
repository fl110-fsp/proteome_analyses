#!/bin/bash

# ==============================================================================
# Proteome Analysis Environment Deployment Script
# ==============================================================================
# This script sets up a complete environment for proteome analysis including:
# 1. MMSeq2 installation and configuration
# 2. Human proteome FASTA download from UniProt
# 3. R package dependencies installation
# 4. Directory structure setup
# ==============================================================================

set -e  # Exit on any error

# Color codes for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

# Function to print colored output
print_status() {
    echo -e "${BLUE}[INFO]${NC} $1"
}

print_success() {
    echo -e "${GREEN}[SUCCESS]${NC} $1"
}

print_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

print_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# Function to check if command exists
command_exists() {
    command -v "$1" >/dev/null 2>&1
}

# Function to check system requirements
check_requirements() {
    print_status "Checking system requirements..."
    
    # Check for essential tools
    local missing_tools=()
    
    if ! command_exists wget; then
        missing_tools+=("wget")
    fi
    
    if ! command_exists curl; then
        missing_tools+=("curl")
    fi
    
    if ! command_exists R; then
        missing_tools+=("R")
    fi
    
    if ! command_exists make; then
        missing_tools+=("make")
    fi
    
    if ! command_exists gcc; then
        missing_tools+=("gcc")
    fi
    
    if ! command_exists git; then
        missing_tools+=("git")
    fi
    
    if [ ${#missing_tools[@]} -ne 0 ]; then
        print_error "Missing required tools: ${missing_tools[*]}"
        print_status "Please install missing tools and run this script again."
        exit 1
    fi
    
    print_success "All system requirements met"
}

# Function to install MMSeq2
install_mmseqs2() {
    print_status "Installing MMSeq2..."
    
    # Create temporary directory for MMSeq2
    local mmseqs2_dir="/tmp/mmseqs2_install"
    mkdir -p "$mmseqs2_dir"
    cd "$mmseqs2_dir"
    
    # Download MMSeq2 source
    print_status "Downloading MMSeq2 source code..."
    wget -q https://github.com/soedinglab/MMseqs2/releases/download/13-45111/MMseqs2-Linux-AVX2.tar.gz
    
    if [ ! -f "MMseqs2-Linux-AVX2.tar.gz" ]; then
        print_error "Failed to download MMSeq2"
        exit 1
    fi
    
    # Extract and install
    print_status "Extracting MMSeq2..."
    tar -xzf MMseqs2-Linux-AVX2.tar.gz
    
    # Move to system directory
    sudo cp mmseqs2/bin/mmseqs /usr/local/bin/
    sudo chmod +x /usr/local/bin/mmseqs
    
    # Clean up
    cd /
    rm -rf "$mmseqs2_dir"
    
    # Verify installation
    if command_exists mmseqs; then
        print_success "MMSeq2 installed successfully"
        mmseqs version
    else
        print_error "MMSeq2 installation failed"
        exit 1
    fi
}

# Function to download human proteome
download_human_proteome() {
    print_status "Downloading human proteome from UniProt..."
    
    # Create data directory
    mkdir -p data
    
    # Download human proteome (canonical sequences)
    local proteome_url="https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=%28taxonomy_id%3A9606%29%20AND%20%28reviewed%3Ayes%29"
    
    print_status "Downloading canonical human proteome..."
    curl -L "$proteome_url" -o data/human_proteome.fasta
    
    # Check if download was successful
    if [ ! -f "data/human_proteome.fasta" ] || [ ! -s "data/human_proteome.fasta" ]; then
        print_error "Failed to download human proteome"
        exit 1
    fi
    
    # Count sequences
    local sequence_count=$(grep -c "^>" data/human_proteome.fasta)
    print_success "Downloaded human proteome with $sequence_count sequences"
    
    # Create a smaller test dataset for development
    print_status "Creating test dataset (first 1000 sequences)..."
    head -n 2000 data/human_proteome.fasta > data/human_proteome_test.fasta
    local test_count=$(grep -c "^>" data/human_proteome_test.fasta)
    print_success "Created test dataset with $test_count sequences"
}

# Function to install R packages
install_r_packages() {
    print_status "Installing R packages..."
    
    # Create R script for package installation
    cat > install_r_packages.R << 'EOF'
# R script to install required packages for proteome analysis

# Function to install package if not already installed
install_if_missing <- function(package_name, source = "CRAN") {
  if (!require(package_name, character.only = TRUE, quietly = TRUE)) {
    cat("Installing", package_name, "from", source, "...\n")
    
    if (source == "CRAN") {
      install.packages(package_name, dependencies = TRUE)
    } else if (source == "Bioc") {
      if (!require("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager")
      }
      BiocManager::install(package_name, dependencies = TRUE)
    }
  } else {
    cat(package_name, "already installed\n")
  }
}

# CRAN packages
cran_packages <- c(
  "httr", "jsonlite", "dplyr", "tidyr", "ggplot2", 
  "stringdist", "readr", "reshape2", "R.utils", "paws",
  "parallel", "doParallel", "foreach", "data.table",
  "magrittr", "purrr", "tibble", "stringr", "scales",
  "viridis", "RColorBrewer", "gridExtra", "cowplot",
  "knitr", "rmarkdown", "testthat", "devtools"
)

# Bioconductor packages
bioc_packages <- c(
  "Biostrings", "Peptides", "UniProt.ws", "BiocParallel",
  "proxy", "AnnotationDbi", "org.Hs.eg.db", "BiocManager",
  "GenomicRanges", "IRanges", "S4Vectors", "BiocGenerics"
)

cat("Installing CRAN packages...\n")
for (pkg in cran_packages) {
  install_if_missing(pkg, "CRAN")
}

cat("Installing Bioconductor packages...\n")
for (pkg in bioc_packages) {
  install_if_missing(pkg, "Bioc")
}

cat("All packages installed successfully!\n")
EOF

    # Run the R script
    Rscript install_r_packages.R
    
    # Clean up
    rm install_r_packages.R
    
    print_success "R packages installed successfully"
}

# Function to create directory structure
create_directory_structure() {
    print_status "Checking existing directory structure..."
    
    # Check if we're in a git repository (cloned environment)
    if [ -d ".git" ]; then
        print_success "Git repository detected - using existing structure"
        
        # Ensure data directory exists for downloads
        mkdir -p data
        
        # Create .gitignore if it doesn't exist
        if [ ! -f ".gitignore" ]; then
            cat > .gitignore << 'EOF'
# R specific
.Rhistory
.RData
.Ruserdata
*.Rproj.user/

# Data files (large files)
data/*.fasta
data/*.tsv
data/*.csv
mmseqs2_tmp/

# Results and figures
results/
figures/

# Environment
environment/

# Temporary files
*.tmp
*.temp
*~

# OS specific
.DS_Store
Thumbs.db
EOF
        fi
    else
        print_warning "Not in git repository - creating basic structure"
        mkdir -p {data,results,figures,code,docs,environment,mmseqs2_tmp}
    fi
    
    print_success "Directory structure ready"
}

# Function to create MMSeq2 analysis script
create_mmseqs2_script() {
    print_status "Creating MMSeq2 analysis script..."
    
    cat > run_mmseqs2_analysis.sh << 'EOF'
#!/bin/bash

# MMSeq2 Protein Similarity Analysis Script
# This script runs MMSeq2 to compute protein similarity for the human proteome

set -e

# Configuration
INPUT_FASTA="data/human_proteome.fasta"
OUTPUT_DIR="mmseqs2_tmp"
SIMILARITY_THRESHOLD=0.3
COVERAGE_THRESHOLD=0.8
E_VALUE=1e-3

# Create output directory
mkdir -p "$OUTPUT_DIR"

echo "Starting MMSeq2 protein similarity analysis..."

# Step 1: Create MMSeq2 database
echo "Creating MMSeq2 database..."
mmseqs createdb "$INPUT_FASTA" "$OUTPUT_DIR/proteome_db"

# Step 2: Create index for faster search
echo "Creating search index..."
mmseqs createindex "$OUTPUT_DIR/proteome_db" "$OUTPUT_DIR/tmp"

# Step 3: Search for similar proteins
echo "Searching for similar proteins..."
mmseqs search "$OUTPUT_DIR/proteome_db" "$OUTPUT_DIR/proteome_db" \
    "$OUTPUT_DIR/aln_results" "$OUTPUT_DIR/tmp" \
    --min-seq-id "$SIMILARITY_THRESHOLD" \
    --cov-thr "$COVERAGE_THRESHOLD" \
    -e "$E_VALUE" \
    --max-seqs 1000

# Step 4: Convert results to TSV format
echo "Converting results to TSV format..."
mmseqs convertalis "$OUTPUT_DIR/proteome_db" "$OUTPUT_DIR/proteome_db" \
    "$OUTPUT_DIR/aln_results" "data/mmseq2_sim_results.tsv" \
    --format-output query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qcov,tcov

# Step 5: Clean up temporary files
echo "Cleaning up temporary files..."
rm -rf "$OUTPUT_DIR/tmp"
rm -f "$OUTPUT_DIR/proteome_db"*
rm -f "$OUTPUT_DIR/aln_results"*

echo "MMSeq2 analysis completed successfully!"
echo "Results saved to: data/mmseq2_sim_results.tsv"
EOF

    chmod +x run_mmseqs2_analysis.sh
    print_success "MMSeq2 analysis script created"
}

# Function to create R environment setup script
create_r_setup_script() {
    print_status "Creating R environment setup script..."
    
    cat > setup_environment.R << 'EOF'
# R Environment Setup Script for Proteome Analysis
# This script sets up the R environment and validates all dependencies

# Load required libraries
required_packages <- c(
  # Core data manipulation
  "dplyr", "tidyr", "readr", "stringr", "purrr",
  
  # Bioinformatics
  "Biostrings", "Peptides", "UniProt.ws", "BiocParallel",
  "AnnotationDbi", "org.Hs.eg.db",
  
  # Visualization
  "ggplot2", "viridis", "RColorBrewer", "gridExtra", "cowplot",
  
  # Utilities
  "httr", "jsonlite", "parallel", "doParallel", "foreach"
)

# Function to check and load packages
check_and_load_packages <- function(packages) {
  missing_packages <- character()
  
  for (pkg in packages) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      missing_packages <- c(missing_packages, pkg)
    }
  }
  
  if (length(missing_packages) > 0) {
    stop("Missing packages: ", paste(missing_packages, collapse = ", "),
         "\nPlease run the deployment script again to install missing packages.")
  }
  
  cat("All required packages loaded successfully!\n")
}

# Check packages
cat("Checking required packages...\n")
check_and_load_packages(required_packages)

# Test data loading
cat("Testing data loading...\n")
if (file.exists("data/human_proteome.fasta")) {
  proteome <- Biostrings::readAAStringSet("data/human_proteome.fasta")
  cat("Successfully loaded", length(proteome), "protein sequences\n")
} else {
  warning("Human proteome FASTA file not found. Please run the deployment script.")
}

# Test MMSeq2 results loading
if (file.exists("data/mmseq2_sim_results.tsv")) {
  mmseq_results <- readr::read_tsv("data/mmseq2_sim_results.tsv", show_col_types = FALSE)
  cat("Successfully loaded MMSeq2 results with", nrow(mmseq_results), "alignments\n")
} else {
  cat("MMSeq2 results not found. Run 'bash run_mmseqs2_analysis.sh' to generate them.\n")
}

# Set up parallel processing
cat("Setting up parallel processing...\n")
num_cores <- parallel::detectCores()
cat("Detected", num_cores, "CPU cores\n")

# Create sample analysis
cat("Running sample analysis...\n")
if (exists("proteome") && length(proteome) > 0) {
  # Sample physicochemical analysis
  sample_proteins <- proteome[1:min(100, length(proteome))]
  
  # Calculate basic statistics
  protein_lengths <- Biostrings::width(sample_proteins)
  cat("Sample protein length statistics:\n")
  cat("  Mean length:", round(mean(protein_lengths), 1), "amino acids\n")
  cat("  Median length:", round(median(protein_lengths), 1), "amino acids\n")
  cat("  Range:", min(protein_lengths), "-", max(protein_lengths), "amino acids\n")
}

cat("\n=== ENVIRONMENT SETUP COMPLETE ===\n")
cat("Your proteome analysis environment is ready!\n")
cat("Next steps:\n")
cat("1. Run 'bash run_mmseqs2_analysis.sh' to generate similarity data\n")
cat("2. Run your analysis scripts from the 'code/' directory\n")
cat("3. Check 'results/' and 'figures/' for outputs\n")
EOF

    print_success "R environment setup script created"
}

# Function to create comprehensive README
create_readme() {
    print_status "Creating comprehensive README..."
    
    cat > DEPLOYMENT_README.md << 'EOF'
# Proteome Analysis Environment Deployment

This document describes the complete setup for the proteome analysis pipeline.

## What Was Installed

### 1. MMSeq2
- **Version**: Latest stable release
- **Purpose**: Fast protein sequence similarity search
- **Location**: `/usr/local/bin/mmseqs`
- **Usage**: `mmseqs --help`

### 2. Human Proteome Data
- **Source**: UniProt (canonical sequences)
- **Location**: `data/human_proteome.fasta`
- **Format**: FASTA with UniProt headers
- **Size**: ~20,000 protein sequences

### 3. R Packages
- **CRAN**: httr, jsonlite, dplyr, tidyr, ggplot2, stringdist, readr, reshape2, R.utils, paws, parallel, doParallel, foreach, data.table, magrittr, purrr, tibble, stringr, scales, viridis, RColorBrewer, gridExtra, cowplot, knitr, rmarkdown, testthat, devtools
- **Bioconductor**: Biostrings, Peptides, UniProt.ws, BiocParallel, proxy, AnnotationDbi, org.Hs.eg.db, BiocManager, GenomicRanges, IRanges, S4Vectors, BiocGenerics

## Directory Structure

```
.
├── data/                    # Input data files
│   ├── human_proteome.fasta    # Human proteome sequences
│   └── mmseq2_sim_results.tsv  # MMSeq2 similarity results (generated)
├── code/                   # Analysis scripts
├── results/                # Analysis outputs
├── figures/                # Generated plots
├── mmseqs2_tmp/           # MMSeq2 temporary files
├── environment/            # Environment files
└── docs/                  # Documentation
```

## Quick Start

1. **Validate Environment**:
   ```r
   source("setup_environment.R")
   ```

2. **Generate MMSeq2 Similarity Data**:
   ```bash
   bash run_mmseqs2_analysis.sh
   ```

3. **Run Analysis**:
   ```r
   source("code/06_main_analysis.R")
   ```

## MMSeq2 Analysis

The MMSeq2 analysis script (`run_mmseqs2_analysis.sh`) performs:

1. **Database Creation**: Converts FASTA to MMSeq2 format
2. **Indexing**: Creates search index for faster queries
3. **Similarity Search**: Finds similar proteins with configurable thresholds
4. **Result Conversion**: Outputs TSV format for R analysis

### Parameters
- **Similarity Threshold**: 0.3 (30% sequence identity)
- **Coverage Threshold**: 0.8 (80% coverage)
- **E-value**: 1e-3
- **Max Sequences**: 1000 per query

## Data Files

### Human Proteome FASTA
- **Source**: UniProt canonical sequences
- **Taxonomy**: Human (9606)
- **Status**: Reviewed only
- **Format**: Standard FASTA with UniProt headers

### MMSeq2 Results TSV
- **Columns**: query, target, pident, alnlen, mismatch, gapopen, qstart, qend, tstart, tend, evalue, bits, qcov, tcov
- **Generated**: By running `run_mmseqs2_analysis.sh`

## Troubleshooting

### MMSeq2 Issues
- **Permission Denied**: Ensure `/usr/local/bin` is writable
- **Memory Issues**: Reduce `--max-seqs` parameter
- **Slow Performance**: Use SSD storage for temporary files

### R Package Issues
- **Bioconductor Errors**: Update BiocManager first
- **Missing Dependencies**: Run `install.packages()` for system dependencies
- **Version Conflicts**: Use `renv` for environment management

### Data Issues
- **FASTA Download Failed**: Check internet connection and UniProt availability
- **Large File Handling**: Ensure sufficient disk space (>100MB)

## Performance Considerations

- **MMSeq2**: Uses AVX2 instructions for optimal performance
- **Parallel Processing**: R scripts use multiple cores
- **Memory Usage**: Large proteome requires 4GB+ RAM
- **Storage**: Results can be several GB

## Next Steps

1. **Customize Analysis**: Modify parameters in analysis scripts
2. **Add Data Sources**: Integrate additional protein databases
3. **Scale Up**: Use cloud computing for larger datasets
4. **Visualization**: Create custom plots for your research questions

## Support

For issues or questions:
1. Check this README and script documentation
2. Review R package documentation
3. Consult MMSeq2 documentation: https://github.com/soedinglab/MMseqs2
4. Check UniProt documentation: https://www.uniprot.org/help

## Citation

When using this pipeline, please cite:
- MMSeq2: Steinegger, M., & Söding, J. (2017). MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nature biotechnology, 35(11), 1026-1028.
- UniProt: The UniProt Consortium. (2021). UniProt: the universal protein knowledgebase in 2021. Nucleic acids research, 49(D1), D480-D489.
- R packages: See individual package documentation for citations
EOF

    print_success "Comprehensive README created"
}

# Main execution function
main() {
    print_status "Starting proteome analysis environment deployment..."
    
    # Check if running as root (needed for MMSeq2 installation)
    if [ "$EUID" -eq 0 ]; then
        print_warning "Running as root. This is fine for installation."
    fi
    
    # Check if this is a git repository
    if [ -d ".git" ]; then
        print_success "Git repository detected - deploying to cloned environment"
    else
        print_warning "Not in git repository - creating new environment"
    fi
    
    # Check requirements
    check_requirements
    
    # Create/check directory structure
    create_directory_structure
    
    # Install MMSeq2
    install_mmseqs2
    
    # Download human proteome
    download_human_proteome
    
    # Install R packages
    install_r_packages
    
    # Create analysis scripts (only if they don't exist)
    if [ ! -f "run_mmseqs2_analysis.sh" ]; then
        create_mmseqs2_script
    else
        print_success "MMSeq2 analysis script already exists"
    fi
    
    if [ ! -f "setup_environment.R" ]; then
        create_r_setup_script
    else
        print_success "R environment setup script already exists"
    fi
    
    if [ ! -f "DEPLOYMENT_README.md" ]; then
        create_readme
    else
        print_success "Documentation already exists"
    fi
    
    print_success "Deployment completed successfully!"
    print_status "Next steps:"
    print_status "1. Run 'Rscript setup_environment.R' to validate the environment"
    print_status "2. Run 'bash run_mmseqs2_analysis.sh' to generate similarity data"
    print_status "3. Start your analysis with the scripts in the 'code/' directory"
    print_status ""
    print_status "See DEPLOYMENT_README.md for detailed documentation"
}

# Run main function
main "$@" 