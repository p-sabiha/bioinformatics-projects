# Build from the project directory. Nextflow orchestrates these tasks from the host.
FROM mambaorg/micromamba:2.0.5
RUN micromamba install -y -n base -c conda-forge -c bioconda --strict-channel-priority \
    python=3.11.18 openjdk=21.0.10 fastqc=0.12.1 fastp=0.24.3 \
    bwa=0.7.19 samtools=1.22.1 bcftools=1.22 snpeff=5.2 multiqc=1.28 \
    && micromamba clean --all --yes
ENV JAVA_HOME=/opt/conda/lib/jvm
ENV PATH="/opt/conda/bin:/opt/conda/lib/jvm/bin:${PATH}"
ENTRYPOINT []
CMD ["/bin/bash"]
