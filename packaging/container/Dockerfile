# GLIMPS container image (Phase 5, item 4).
#
# Build (from the repository root):
#   docker build -f packaging/container/Dockerfile -t glimps:2.0.0 .
# Run (protein FASTAs in ./genomes, results in ./out):
#   docker run --rm -v "$PWD/genomes:/data/in:ro" -v "$PWD/out:/data/out" \
#       glimps:2.0.0 -i /data/in -o /data/out --PAMatrix --POCP --AAI --seed 42
#
# The image carries the full Bioconda tool set for BOTH engines
# (environment.yml) plus the GLIMPS package itself. The CLI is the
# entrypoint; the GUI is not usable in a container (no display).
FROM mambaorg/micromamba:1.5.10

# Links the GHCR package to this repository, so pushes from the
# repository's Actions workflow are authorised for the package.
LABEL org.opencontainers.image.source="https://github.com/Mobolaji-Adeolu/GLIMPS"

USER root
WORKDIR /opt/glimps

# Repository (pipeline code, marker families, environment spec).
COPY . /opt/glimps

# Create the tool environment exactly as a local install would,
# then install the GLIMPS package itself into it.
RUN micromamba env create -y -f /opt/glimps/environment.yml \
    && micromamba run -n glimps pip install --no-deps /opt/glimps \
    && micromamba clean --all --yes

# Run as the micromamba non-root user.
USER $MAMBA_USER
WORKDIR /data

ENTRYPOINT ["micromamba", "run", "-n", "glimps", "glimps"]
CMD ["--help"]
