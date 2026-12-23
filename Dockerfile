# NMWI pipeline: one 16S FASTQ file -> Nasal Microbiome Wellness Index score
# Base: the official QIIME 2 2024.10 amplicon image (same versions as the paper)
FROM quay.io/qiime2/amplicon:2024.10

# GitHub release that holds the SILVA classifier blocks
ARG NMWI_RELEASE=v1.0

LABEL org.opencontainers.image.title="NMWI" \
      org.opencontainers.image.description="Nasal Microbiome Wellness Index from a 16S FASTQ file (QIIME 2 2024.10)" \
      org.opencontainers.image.source="https://github.com/mabarrera12/NMWI" \
      org.opencontainers.image.licenses="MIT"

SHELL ["/bin/bash", "-o", "pipefail", "-c"]

# 1. Classifier blocks (4.6 GB), downloaded from the release and checked.
#    Done before copying the scripts, so editing a script does not
#    download the blocks again.
COPY pipeline/blocks.sha256 /opt/nmwi/silva_blocks/blocks.sha256
RUN cd /opt/nmwi/silva_blocks \
 && for f in $(awk '{print $2}' blocks.sha256); do \
      curl -fsSL --retry 5 -o "$f" \
        "https://github.com/mabarrera12/NMWI/releases/download/${NMWI_RELEASE}/$f"; \
    done \
 && sha256sum -c blocks.sha256

# 2. Pipeline scripts and model coefficients
COPY pipeline/qiime_to_NMWI.sh pipeline/classify_blocks.py \
     pipeline/clean_genus_table.py pipeline/NMWI_coefficients.csv /opt/nmwi/

# 3. "nmwi" command. A small wrapper (not a link), so the script still
#    finds its files next to itself in /opt/nmwi.
RUN printf '#!/bin/bash\nexec bash /opt/nmwi/qiime_to_NMWI.sh "$@"\n' > /usr/local/bin/nmwi \
 && chmod 755 /usr/local/bin/nmwi \
 && chmod -R a+rX /opt/nmwi \
 && qiime info > /dev/null \
 && nmwi -v

WORKDIR /data
CMD ["/bin/bash"]
