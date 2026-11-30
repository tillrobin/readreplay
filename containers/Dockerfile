# readreplay with bowtie2 and Trimmomatic (KneadData-compatible cleaning)
# build from the repository root: docker build -f containers/Dockerfile -t readreplay:0.1.0 .
FROM mambaorg/micromamba:1.5.10 AS tools
COPY --chown=$MAMBA_USER:$MAMBA_USER containers/environment.yml /tmp/env.yml
RUN micromamba install -y -n base -f /tmp/env.yml && micromamba clean -a -y

FROM tools
USER root
WORKDIR /opt/readreplay
COPY Makefile ./
COPY src ./src
COPY scripts ./scripts
COPY tests ./tests
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN make CC=$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-cc CFLAGS="-O2 -I$CONDA_PREFIX/include" LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib" \
 && make install PREFIX=$CONDA_PREFIX \
 && readreplay version \
 && ln -sf $(ls -d $CONDA_PREFIX/share/trimmomatic*/ | head -1)adapters /opt/readreplay/adapters
ENV PATH=/opt/conda/bin:$PATH
USER $MAMBA_USER
