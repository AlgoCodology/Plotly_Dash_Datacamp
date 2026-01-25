# Install Required Packages for Differential Expression Analysis
# Run this script first before running differential_expression_analysis.R

cat("Installing required packages for differential expression analysis...\n")

# Function to check if package is installed
is_installed <- function(pkg) {
  pkg %in% rownames(installed.packages())
}

# Install CRAN packages
cran_packages <- c("ggplot2", "pheatmap", "RColorBrewer", "dplyr")

cat("Installing CRAN packages...\n")
for (pkg in cran_packages) {
  if (!is_installed(pkg)) {
    cat(paste("Installing", pkg, "...\n"))
    install.packages(pkg, dependencies = TRUE)
  } else {
    cat(paste(pkg, "is already installed.\n"))
  }
}

# Install BiocManager if not already installed
if (!is_installed("BiocManager")) {
  cat("Installing BiocManager...\n")
  install.packages("BiocManager")
} else {
  cat("BiocManager is already installed.\n")
}

# Load BiocManager
library(BiocManager)

# Install Bioconductor packages
bioc_packages <- c("DESeq2")

cat("Installing Bioconductor packages...\n")
for (pkg in bioc_packages) {
  if (!is_installed(pkg)) {
    cat(paste("Installing", pkg, "...\n"))
    BiocManager::install(pkg, dependencies = TRUE)
  } else {
    cat(paste(pkg, "is already installed.\n"))
  }
}

# Verify installations
cat("\nVerifying package installations...\n")
all_packages <- c(cran_packages, bioc_packages)

for (pkg in all_packages) {
  if (is_installed(pkg)) {
    cat(paste("✓", pkg, "successfully installed\n"))
  } else {
    cat(paste("✗", pkg, "FAILED to install\n"))
  }
}

cat("\nPackage installation completed!\n")
cat("You can now run the differential_expression_analysis.R script.\n")