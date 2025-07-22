#!/bin/bash

# ==============================================================================
# Proteome Analysis Environment Validation Script
# ==============================================================================
# This script validates that all components of the proteome analysis environment
# are properly installed and configured.
# ==============================================================================

set -e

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

# Function to check if file exists and has content
check_file() {
    local file="$1"
    local description="$2"
    
    if [ -f "$file" ]; then
        if [ -s "$file" ]; then
            print_success "$description exists and has content"
            return 0
        else
            print_error "$description exists but is empty"
            return 1
        fi
    else
        print_error "$description not found"
        return 1
    fi
}

# Function to check if command exists and works
check_command() {
    local command="$1"
    local description="$2"
    
    if command -v "$command" >/dev/null 2>&1; then
        print_success "$description is available"
        return 0
    else
        print_error "$description not found"
        return 1
    fi
}

# Function to check R package availability
check_r_package() {
    local package="$1"
    local description="$2"
    
    if Rscript -e "library($package, quietly = TRUE)" 2>/dev/null; then
        print_success "$description is available"
        return 0
    else
        print_error "$description not found"
        return 1
    fi
}

# Main validation function
main() {
    print_status "Validating proteome analysis environment..."
    
    local errors=0
    
    # Check system tools
    print_status "Checking system tools..."
    check_command "mmseqs" "MMSeq2" || ((errors++))
    check_command "R" "R" || ((errors++))
    check_command "Rscript" "Rscript" || ((errors++))
    
    # Check data files
    print_status "Checking data files..."
    check_file "data/human_proteome.fasta" "Human proteome FASTA" || ((errors++))
    check_file "data/human_proteome_test.fasta" "Test proteome FASTA" || ((errors++))
    
    # Check MMSeq2 results (optional)
    if [ -f "data/mmseq2_sim_results.tsv" ]; then
        check_file "data/mmseq2_sim_results.tsv" "MMSeq2 similarity results" || ((errors++))
    else
        print_warning "MMSeq2 results not found (run 'bash run_mmseqs2_analysis.sh' to generate)"
    fi
    
    # Check R packages
    print_status "Checking R packages..."
    local r_packages=(
        "dplyr:Data manipulation"
        "Biostrings:Bioinformatics sequences"
        "Peptides:Protein analysis"
        "ggplot2:Visualization"
        "httr:HTTP requests"
        "readr:Data reading"
        "stringr:String manipulation"
        "parallel:Parallel processing"
    )
    
    for package_info in "${r_packages[@]}"; do
        IFS=':' read -r package description <<< "$package_info"
        check_r_package "$package" "$description" || ((errors++))
    done
    
    # Check directory structure
    print_status "Checking directory structure..."
    local directories=("data" "results" "figures" "code" "docs" "environment" "mmseqs2_tmp")
    
    for dir in "${directories[@]}"; do
        if [ -d "$dir" ]; then
            print_success "Directory $dir exists"
        else
            print_error "Directory $dir missing"
            ((errors++))
        fi
    done
    
    # Check analysis scripts
    print_status "Checking analysis scripts..."
    check_file "run_mmseqs2_analysis.sh" "MMSeq2 analysis script" || ((errors++))
    check_file "setup_environment.R" "R environment setup script" || ((errors++))
    
    # Test MMSeq2 functionality
    print_status "Testing MMSeq2 functionality..."
    if command -v mmseqs >/dev/null 2>&1; then
        if mmseqs version >/dev/null 2>&1; then
            print_success "MMSeq2 is working correctly"
        else
            print_error "MMSeq2 is installed but not working"
            ((errors++))
        fi
    fi
    
    # Test R environment
    print_status "Testing R environment..."
    if Rscript -e "cat('R environment test successful\n')" >/dev/null 2>&1; then
        print_success "R environment is working correctly"
    else
        print_error "R environment has issues"
        ((errors++))
    fi
    
    # Summary
    echo ""
    print_status "Validation complete!"
    
    if [ $errors -eq 0 ]; then
        print_success "All components are properly installed and configured!"
        echo ""
        print_status "Next steps:"
        print_status "1. Run 'bash run_mmseqs2_analysis.sh' to generate similarity data"
        print_status "2. Run 'Rscript setup_environment.R' to validate R environment"
        print_status "3. Start your analysis with scripts in the 'code/' directory"
    else
        print_error "Found $errors issue(s) that need to be resolved"
        echo ""
        print_status "Troubleshooting steps:"
        print_status "1. Run 'bash deploy_environment.sh' again to reinstall missing components"
        print_status "2. Check system requirements (R, wget, curl, make, gcc)"
        print_status "3. Ensure you have sufficient disk space and permissions"
        print_status "4. Check internet connection for data downloads"
    fi
    
    return $errors
}

# Run validation
main "$@" 