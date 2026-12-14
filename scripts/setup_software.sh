#!/usr/bin/env bash
# One-off software install on MeluXina, run on the LOGIN node (needs internet):
#   bash ~/um_pipeline_v2/scripts/setup_software.sh
# Installs Miniforge (conda + mamba) into PROJECT space, not home: conda envs are ~100k files
# each and your home has a 100k-file limit (project space allows 1M).
set -euo pipefail
PIPE_DIR="${PIPE_DIR:-$HOME/um_pipeline_v2}"
PREFIX="${PREFIX:-/project/home/p201492/software/miniforge3}"

if [[ ! -x "$PREFIX/bin/conda" ]]; then
  mkdir -p "$(dirname "$PREFIX")"
  cd "$(dirname "$PREFIX")"
  wget -q https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
  bash Miniforge3-Linux-x86_64.sh -b -p "$PREFIX"
  rm -f Miniforge3-Linux-x86_64.sh
fi
# shellcheck disable=SC1091
source "$PREFIX/etc/profile.d/conda.sh"
conda config --set channel_priority strict

# one environment per job: core tools, annotation (VEP), R, python-2 tools, GISTIC
for y in um_v2 um_v2_vep um_v2_r um_v2_py2; do
  if conda env list | awk '{print $1}' | grep -qx "$y"; then
    echo "env $y exists"
  else
    echo "== creating $y (log: ~/setup_$y.log)"
    if mamba env create -y -f "$PIPE_DIR/env/$y.yml" > ~/setup_"$y".log 2>&1; then
      echo "   $y OK"
    else
      echo "!! $y FAILED - send the last 40 lines of ~/setup_$y.log"
    fi
  fi
done
# vcf2maf: plain perl script from GitHub (the conda package clashes with ensembl-vep)
V2M="$(dirname "$PREFIX")/vcf2maf-1.6.22"
if [[ ! -s "$V2M/vcf2maf.pl" ]]; then
  ( cd "$(dirname "$PREFIX")" && wget -q https://github.com/mskcc/vcf2maf/archive/refs/tags/v1.6.22.tar.gz -O vcf2maf.tar.gz \
    && tar xzf vcf2maf.tar.gz && rm -f vcf2maf.tar.gz ) && echo "   vcf2maf OK ($V2M)"
fi
# Strelka2: Illumina's prebuilt release (the bioconda build segfaults in CallGenome)
SK="$(dirname "$PREFIX")/strelka-2.9.10.centos6_x86_64"
if [[ ! -x "$SK/bin/configureStrelkaSomaticWorkflow.py" ]]; then
  ( cd "$(dirname "$PREFIX")" && wget -q https://github.com/Illumina/strelka/releases/download/v2.9.10/strelka-2.9.10.centos6_x86_64.tar.bz2 \
    && tar xjf strelka-2.9.10.centos6_x86_64.tar.bz2 && rm -f strelka-2.9.10.centos6_x86_64.tar.bz2 ) && echo "   strelka OK ($SK)"
fi
# Manta: Illumina's prebuilt release (the bioconda build segfaulted in GenerateSVCandidates)
MK="$(dirname "$PREFIX")/manta-1.6.0.centos6_x86_64"
if [[ ! -x "$MK/bin/configManta.py" ]]; then
  ( cd "$(dirname "$PREFIX")" && wget -q https://github.com/Illumina/manta/releases/download/v1.6.0/manta-1.6.0.centos6_x86_64.tar.bz2 \
    && tar xjf manta-1.6.0.centos6_x86_64.tar.bz2 && rm -f manta-1.6.0.centos6_x86_64.tar.bz2 ) && echo "   manta OK ($MK)"
fi
if conda env list | awk '{print $1}' | grep -qx um_v2_r; then
  conda activate um_v2_r
  Rscript -e 'if (!requireNamespace("dndscv", quietly=TRUE)) remotes::install_github("im3sanger/dndscv", upgrade="never")'
fi
conda env list

echo
echo "Done. Put this in config/config.sh:"
echo "  CONDA_SH=\"$PREFIX/etc/profile.d/conda.sh\""
echo "Quick test:  source $PREFIX/etc/profile.d/conda.sh && conda activate um_v2 && gatk --version && samtools --version | head -1"
echo "Environments needed: um_v2, um_v2_vep, um_v2_r (essential); um_v2_py2 (Strelka2/Manta/hap.py)"
