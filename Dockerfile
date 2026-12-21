FROM mambaorg/micromamba:1.5.10

USER root
RUN apt-get update && apt-get install -y --no-install-recommends \
    g++ make zlib1g-dev procps ca-certificates \
    && rm -rf /var/lib/apt/lists/*

USER $MAMBA_USER
WORKDIR /app

RUN micromamba install -y -n base -c conda-forge -c bioconda \
    python=3.10 numpy pandas scipy matplotlib pysam \
    samtools bcftools minimap2 bwa freebayes lofreq gatk4=4.6.2.0 vardict-java \
    && micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER . /app

RUN g++ -O3 -std=c++17 /app/src/auditor/_fast_probe.cpp -lz -o /app/src/auditor/_fast_probe

ENTRYPOINT ["micromamba", "run", "-n", "base", "python3", "/app/benchmark.py"]
CMD ["test", "--unit-only", "--require-cpp"]
