# Build with: docker build --platform linux/amd64 -t qfit-quantum:local .
# This digest selects the amd64 manifest, including on Apple Silicon hosts.
FROM mambaorg/micromamba@sha256:5681ae3caa12844c41d31e1d70f636fbaba31b01bdfd1b5b521742d7e490614d
USER root
RUN apt-get update \
    && apt-get install -y --no-install-recommends build-essential ca-certificates \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.docker.yml /tmp/environment.yml
RUN micromamba create --yes --name qfit-quantum --file /tmp/environment.yml \
    && micromamba clean --all --yes
ENV ENV_NAME=qfit-quantum
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/qfit
WORKDIR /opt/qfit
# Archives omit .git. Supply the release version and commit at build time.
ARG QFIT_VERSION=0.0.0+local
ARG VCS_REF=unknown
LABEL org.opencontainers.image.source="https://github.com/yonseiphyskim/qfit-quantum" \
      org.opencontainers.image.revision=$VCS_REF
RUN SETUPTOOLS_SCM_PRETEND_VERSION_FOR_QFIT=$QFIT_VERSION \
    micromamba run -n qfit-quantum python -m pip install --no-deps --no-build-isolation . \
    && micromamba run -n qfit-quantum python -m pip check
# Interactive tools (e.g. docker exec/VS Code) also find the same interpreter.
ENV PATH=/opt/conda/envs/qfit-quantum/bin:$PATH
CMD ["qfit_ligand", "--help"]
