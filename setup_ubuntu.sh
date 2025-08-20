#!/bin/bash

# NanoDam Analysis Pipeline Setup Script for Ubuntu Server
# This script installs all necessary dependencies for running the refactored pipeline

set -e  # Exit on error

echo "=================================="
echo "NanoDam Pipeline Setup for Ubuntu"
echo "=================================="

# Check if running as root
if [[ $EUID -eq 0 ]]; then
   echo "Warning: Running as root. This script can be run as a regular user with sudo privileges."
fi

# Update package list
echo "Updating package list..."
sudo apt update

# Install system dependencies
echo "Installing system dependencies..."
sudo apt install -y \
    python3 \
    python3-pip \
    python3-venv \
    bowtie2 \
    samtools \
    perl \
    wget \
    curl \
    git \
    build-essential

# Install MACS2
echo "Installing MACS2..."
pip3 install MACS2

# Install bedGraphToBigWig
echo "Installing bedGraphToBigWig..."
if [ ! -f /usr/local/bin/bedGraphToBigWig ]; then
    wget -q https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bedGraphToBigWig
    chmod +x bedGraphToBigWig
    sudo mv bedGraphToBigWig /usr/local/bin/
    echo "bedGraphToBigWig installed to /usr/local/bin/"
else
    echo "bedGraphToBigWig already installed"
fi

# Create virtual environment (optional but recommended)
echo "Creating Python virtual environment..."
if [ ! -d "venv" ]; then
    python3 -m venv venv
    echo "Virtual environment created. Activate with: source venv/bin/activate"
fi

# Install Python dependencies
echo "Installing Python dependencies..."
if [ -d "venv" ]; then
    echo "Installing in virtual environment..."
    source venv/bin/activate
fi

pip3 install -r requirements.txt

# Create resources directory structure
echo "Creating resources directory structure..."
mkdir -p resources

# Make scripts executable
echo "Making Python scripts executable..."
chmod +x damMer.py damMer_tracks.py damMer_peaks.py

# Check installed versions
echo ""
echo "=================================="
echo "Checking installed versions:"
echo "=================================="
python3 --version
bowtie2 --version | head -n 1
samtools --version | head -n 1
macs2 --version
perl --version | head -n 2 | tail -n 1
if command -v bedGraphToBigWig &> /dev/null; then
    echo "bedGraphToBigWig: installed"
else
    echo "bedGraphToBigWig: not found in PATH"
fi

echo ""
echo "=================================="
echo "Setup completed successfully!"
echo "=================================="
echo ""
echo "Next steps:"
echo "1. Place your genome indices in the 'resources/' directory"
echo "2. Place your GATC fragment files in the 'resources/' directory"
echo "3. Ensure quantile_norm_bedgraph.pl and average_tracks.pl are in the project directory"
echo "4. Run the pipeline with your FASTQ files"
echo ""
echo "Example usage:"
echo "  python3 damMer.py -e experiment*.fastq.gz -c control*.fastq.gz --cores 8"
echo ""
if [ -d "venv" ]; then
    echo "To use the virtual environment in future sessions:"
    echo "  source venv/bin/activate"
fi
