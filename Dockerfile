FROM python:3.12-slim
LABEL org.opencontainers.image.title="AssemblyTrace" \
      org.opencontainers.image.description="Attribute every genome project artefact to its assembly version" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.source="https://github.com/maciejkochanowski/AssemblyTrace"
RUN apt-get update && apt-get install -y --no-install-recommends gcc libc6-dev zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev libssl-dev \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /opt/assemblytrace
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
RUN python -m pip install --no-cache-dir ".[bam]" && apt-get purge -y gcc libc6-dev && apt-get autoremove -y
WORKDIR /data
ENTRYPOINT ["assemblytrace"]
CMD ["--help"]
