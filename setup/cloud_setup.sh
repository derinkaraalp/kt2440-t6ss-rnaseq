#!/usr/bin/env bash
# Tool setup for a Claude Code cloud session (Ubuntu 24.04, root).
# Paste the two lines under "Setup script" in README.md into the cloud environment settings,
# or let Claude run this file at the start of a session. Takes ~2-3 minutes.
# Versions match the earlier Colab run (Ubuntu 24.04 'noble' packages):
#   bowtie2 2.5.2, samtools 1.19.2, subread (featureCounts) 2.0.6, fastp 0.23.4; PyDESeq2 0.5.2
set -euo pipefail

if ! command -v bowtie2 >/dev/null || ! command -v featureCounts >/dev/null; then
  apt-get update -qq
  DEBIAN_FRONTEND=noninteractive apt-get install -y -qq \
    bowtie2 samtools subread fastp python3-venv > /dev/null
fi

if [[ ! -x /opt/t6ss-venv/bin/python ]]; then
  python3 -m venv /opt/t6ss-venv
  /opt/t6ss-venv/bin/pip install -q --upgrade pip
  /opt/t6ss-venv/bin/pip install -q "pandas==2.2.3" "pydeseq2==0.5.2" tabulate \
    pysam biopython matplotlib openpyxl
fi

bowtie2 --version | head -n1
samtools --version | head -n1
featureCounts -v 2>&1 | grep -m1 featureCounts
fastp --version 2>&1
/opt/t6ss-venv/bin/python -c "import pydeseq2, pandas; print('pydeseq2', pydeseq2.__version__, '| pandas', pandas.__version__)"
