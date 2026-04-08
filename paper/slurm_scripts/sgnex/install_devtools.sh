#!/bin/bash
#SBATCH --job-name=inst_dev
#SBATCH --time=1:00:00
#SBATCH --ntasks=4
#SBATCH --mem=16G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/install_devtools_%j.out
#SBATCH --error=/scratch/alpine/mame5141/install_devtools_%j.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)

echo "Installing cmake and dependencies via pip..."
pip install cmake

echo "Setting up pkg-config paths for harfbuzz/fribidi..."
# Install harfbuzz and fribidi via conda env if available, otherwise use pip
pip install meson ninja

# Try installing textshaping with system lib paths
export PKG_CONFIG_PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/lib/pkgconfig:$PKG_CONFIG_PATH"
export LD_LIBRARY_PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/lib:$LD_LIBRARY_PATH"

echo "Installing fs (needs cmake)..."
R --no-save -e 'install.packages("fs", repos="https://cloud.r-project.org")'

echo "Checking if textshaping can be skipped..."
# devtools doesn't actually NEED textshaping/ragg/pkgdown for basic functionality
# Try installing devtools without suggests
R --no-save -e '
install.packages("devtools", repos="https://cloud.r-project.org",
                 dependencies=c("Depends", "Imports", "LinkingTo"),
                 INSTALL_opts="--no-test-load")
'

echo "Testing..."
R --no-save -e 'library(devtools); cat("devtools loaded OK\n")'

echo "Done: $(date)"
