#' setup.R - Environment Setup and Dependency Management
#'
#' This script ensures that all required CRAN and Bioconductor packages for the human proteome analysis pipeline are installed and loaded.
#' It also sets up the parallelization environment for efficient computation in downstream modules.
#'
#' Intended to be sourced at the very start of the pipeline, this script guarantees a reproducible and portable R environment.
#' It is safe to source multiple times; missing packages will be installed as needed.
#'
#' Sets a global parallelization parameter (`global_bp_params`) for use in all parallelized functions.
#'
#' @section Usage:
#' Source this script at the top of your main.R or any other entry point to the pipeline.
#'
#' @author Diogo M. Camacho
#' @date 2025-06-10

# cran_pkgs <- c("httr", "jsonlite", "dplyr", "tidyr", "ggplot2", "stringdist", "readr", "reshape2", "R.utils", "paws")
# bioc_pkgs <- c("Biostrings", "Peptides", "UniProt.ws", "BiocParallel", "proxy", "AnnotationDbi", "org.Hs.eg.db")
# for (pkg in cran_pkgs) if (!requireNamespace(pkg, quietly=TRUE)) install.packages(pkg)
# if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
# for (pkg in bioc_pkgs) if (!requireNamespace(pkg, quietly=TRUE)) BiocManager::install(pkg)

library(tidyverse)
library(httr)
library(jsonlite)
library(Biostrings)
library(Peptides)
library(UniProt.ws)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringdist)
library(BiocParallel)
library(proxy)
library(readr)
library(reshape2)
library(R.utils)
library(paws)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(patchwork)
library(paws)
library(pheatmap)
library(viridis)

# Parallel setup
global_bp_params <- BiocParallel::MulticoreParam(workers = parallel::detectCores() - 1) 

# S3 linking
s3 <- paws::s3()

