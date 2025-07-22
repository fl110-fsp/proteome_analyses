# Quick Start Guide: Proteome Analysis Environment

This guide provides simple instructions to set up your proteome analysis environment on a new machine using git.

## Prerequisites

Ensure your system has:
- **R** (≥ 4.0 recommended)
- **wget** and **curl** (for downloads)
- **make** and **gcc** (for compilation)
- **sudo** access (for MMSeq2 installation)
- **git** (for cloning the repository)
- **Internet connection** (for data downloads)

## Git-Based Deployment

1. **Clone the repository** to your new machine:
   ```bash
   git clone <your-repository-url>
   cd fl110_proteome_analyses
   ```

2. **Run the deployment script** to install dependencies:
   ```bash
   # Make script executable (if needed)
   chmod +x deploy_environment.sh

   # Run deployment (requires sudo for MMSeq2 installation)
   sudo bash deploy_environment.sh
   ```

This will automatically:
1. ✅ Install MMSeq2 (fast protein similarity search)
2. ✅ Download human proteome from UniProt (~20,000 proteins)
3. ✅ Install all required R packages (CRAN + Bioconductor)
4. ✅ Use existing directory structure from git
5. ✅ Set up validation tools

## Validation

After deployment, validate your setup:

```bash
# Check all components
bash validate_deployment.sh

# Test R environment
Rscript setup_environment.R
```

## Generate Similarity Data

Run MMSeq2 to compute protein similarities:

```bash
# Generate similarity data (this may take 10-30 minutes)
bash run_mmseqs2_analysis.sh
```

## Start Analysis

Your environment is now ready! You can:

```r
# Run main analysis
source("code/06_main_analysis.R")

# Or run specific modules
source("code/01_protein_characterization.R")
source("code/02_squiggle_prediction.R")
source("code/03_coverage_analysis.R")
source("code/04_concentration_prediction.R")
```

## What You Get

### Tools Installed
- **MMSeq2**: Fast protein sequence similarity search
- **R packages**: Complete bioinformatics toolkit
- **Analysis scripts**: Ready-to-run pipeline modules

### Data Downloaded
- **Human proteome**: 20,000+ canonical protein sequences
- **Test dataset**: Smaller subset for development
- **MMSeq2 results**: Protein similarity data (after running analysis)

### Directory Structure (from git)
```
.
├── data/                    # Input data
├── code/                    # Analysis scripts
├── results/                 # Output files
├── figures/                 # Generated plots
├── mmseqs2_tmp/            # MMSeq2 temporary files
└── docs/                   # Documentation
```

## Git Workflow

### Initial Setup
```bash
# Clone repository
git clone <your-repo-url>
cd fl110_proteome_analyses

# Deploy environment
sudo bash deploy_environment.sh
```

### Updates
```bash
# Pull latest changes
git pull origin main

# Re-run deployment if needed
sudo bash deploy_environment.sh
```

### Sharing Results
```bash
# Add results (be careful with large files)
git add results/ figures/

# Commit and push
git commit -m "feat(analysis): add proteome analysis results"
git push origin main
```

## Troubleshooting

### Common Issues

**Permission Denied**
```bash
# Ensure you have sudo access
sudo bash deploy_environment.sh
```

**Git Repository Issues**
```bash
# Check git status
git status

# Reset if needed
git reset --hard HEAD
```

**R Package Installation Fails**
```r
# Update BiocManager first
install.packages("BiocManager")
BiocManager::install()
```

**MMSeq2 Not Found**
```bash
# Check installation
which mmseqs
mmseqs version
```

**Large File Downloads Fail**
```bash
# Check disk space
df -h
# Check internet connection
curl -I https://rest.uniprot.org
```

### System Requirements

- **RAM**: 4GB+ recommended
- **Disk Space**: 2GB+ for data and results
- **CPU**: Multi-core recommended for parallel processing
- **OS**: Linux (Ubuntu/Debian recommended)

## Next Steps

1. **Customize Analysis**: Modify parameters in analysis scripts
2. **Add Data Sources**: Integrate additional protein databases
3. **Scale Up**: Use cloud computing for larger datasets
4. **Visualization**: Create custom plots for your research

## Support

- Check `DEPLOYMENT_README.md` for detailed documentation
- Review script documentation in the `code/` directory
- Consult R package documentation for specific functions

---

**Ready to analyze proteomes!** 🧬 