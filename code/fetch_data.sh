#!/bin/sh
# Download the public supernova and cosmic-chronometer data used by the scripts,
# pinned to the exact repository commits used in the paper, and verify SHA-256 checksums.
# Run from this directory:  sh fetch_data.sh
set -eu
cd "$(dirname "$0")"

get() {  # get <url> <output path>
  mkdir -p "$(dirname "$2")"
  if [ ! -f "$2" ]; then
    echo "downloading $2"
    curl -sfL -o "$2" "$1"
  fi
}

# Pantheon+ (Scolnic et al. 2022, Brout et al. 2022)
P=https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/7fc680548d1ea9fe6ee983a89d8b5635bb5784a8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR
get "$P/Pantheon%2BSH0ES.dat"          "pantheon_data/Pantheon+SH0ES.dat"
get "$P/Pantheon%2BSH0ES_STAT%2BSYS.cov" "pantheon_data/Pantheon+SH0ES_STAT+SYS.cov"

# DES-SN5YR original release (DES Collaboration 2024), as used in DESI DR2
O=https://raw.githubusercontent.com/des-science/DES-SN5YR/e3493cb3b9505fc1f3f392d887364b50dae21439/4_DISTANCES_COVMAT
get "$O/DES-SN5YR_HD.csv"    "des_data/original/DES-SN5YR_HD.csv"
get "$O/STAT%2BSYS.txt.gz"   "des_data/original/STAT+SYS.txt.gz"

# DES-Dovekie recalibration (Popovic et al. 2025); STAT+SYS.npz holds the INVERSE covariance
N=https://raw.githubusercontent.com/des-science/DES-SN5YR/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/4_DISTANCES_COVMAT
get "$N/DES-Dovekie_HD.csv"  "des_data/dovekie/DES-Dovekie_HD.csv"
get "$N/STAT%2BSYS.npz"      "des_data/dovekie/STAT+SYS.npz"

# Union3 binned distance moduli (Rubin et al. 2023), Cobaya sn_data repository
U=https://raw.githubusercontent.com/CobayaSampler/sn_data/261e3564f532964b83647ae88b3d2eb01a015257/Union3
get "$U/full_long.dataset"   "union3_data/full_long.dataset"
get "$U/lcparam_full.txt"    "union3_data/lcparam_full.txt"
get "$U/mag_covmat.txt"      "union3_data/mag_covmat.txt"

# Cosmic chronometers and systematic-covariance components (Moresco et al. 2020)
C=https://gitlab.com/mmoresco/CCcovariance/-/raw/881413330a7f1e1e5203607d6964db49b4c6c461/data
get "$C/HzTable_MM_BC03.dat" "cc_data/HzTable_MM_BC03.dat"
get "$C/data_MM20.dat"       "cc_data/data_MM20.dat"

echo "verifying checksums"
if command -v sha256sum >/dev/null 2>&1; then
  sha256sum -c SHA256SUMS
else
  shasum -a 256 -c SHA256SUMS
fi
