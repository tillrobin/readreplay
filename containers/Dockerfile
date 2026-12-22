# readreplay with bowtie2 and Trimmomatic (KneadData-compatible cleaning), minimap2 and chopper (long reads)
# Build from the repository root:  docker build -f containers/Dockerfile -t readreplay:0.2.0 .

# 1. static readreplay binary (runs in any Linux container, no runtime libraries needed)
FROM debian:bookworm-slim AS build
RUN apt-get update -q && apt-get install -y -q --no-install-recommends gcc libc6-dev make zlib1g-dev \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY Makefile ./
COPY src ./src
RUN make CFLAGS="-O2" LDFLAGS="-static" && ./readreplay version

# 2. runtime: bowtie2, Trimmomatic, minimap2 and chopper from Bioconda, plus readreplay
FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER containers/environment.yml /tmp/env.yml
RUN micromamba install -y -n base -f /tmp/env.yml && micromamba clean -a -y
USER root
RUN apt-get update -q && apt-get install -y -q --no-install-recommends procps && rm -rf /var/lib/apt/lists/*
COPY --from=build /src/readreplay /usr/local/bin/readreplay
COPY scripts/readreplay-clean scripts/readreplay-bench /usr/local/bin/
RUN chmod 755 /usr/local/bin/readreplay /usr/local/bin/readreplay-clean /usr/local/bin/readreplay-bench
ENV PATH=/opt/conda/bin:$PATH
USER $MAMBA_USER
LABEL org.opencontainers.image.source="https://github.com/tillrobin/readreplay" \
      org.opencontainers.image.description="readreplay: compact masks instead of cleaned reads" \
      org.opencontainers.image.licenses="MIT"
