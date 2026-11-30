# Release runtime: gfapdefinisher + minimap2 + seqkit. Build for linux/amd64 only (minimap2 ships no arm64 binary):
#   docker buildx build --platform linux/amd64 --build-arg SOURCE_COMMIT=$(git rev-parse HEAD) -f Containerfile .
FROM python:3.11.18-slim-bookworm@sha256:ef56ae98435cc40d8a27020b0b32a9941515acd5840f0fba34858bb34dd362d1

ARG SOURCE_COMMIT=unknown
ARG MINIMAP2_VERSION=2.30
ARG MINIMAP2_SHA256=b4c0677f282f448dac7bc1cd2fe5a45d12cb07a8b1edc316a45a26bbf75b7f07
ARG SEQKIT_VERSION=2.10.0
ARG SEQKIT_SHA256=d8b160af8548639691a6f2ad153bff068c8047a3f99f61ea16ee50cf2e793dab

LABEL org.opencontainers.image.title="gfapdefinisher" \
      org.opencontainers.image.source="https://github.com/pgonzale60/gfapdefinisher" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.revision="${SOURCE_COMMIT}"

# procps: Nextflow task wrappers call ps. curl/bzip2 are build-only.
RUN apt-get update \
 && apt-get install -y --no-install-recommends procps curl bzip2 ca-certificates \
 && curl -fsSL -o /tmp/minimap2.tar.bz2 "https://github.com/lh3/minimap2/releases/download/v${MINIMAP2_VERSION}/minimap2-${MINIMAP2_VERSION}_x64-linux.tar.bz2" \
 && echo "${MINIMAP2_SHA256}  /tmp/minimap2.tar.bz2" | sha256sum -c - \
 && tar -xjf /tmp/minimap2.tar.bz2 -C /tmp \
 && install -m 0755 "/tmp/minimap2-${MINIMAP2_VERSION}_x64-linux/minimap2" /usr/local/bin/minimap2 \
 && curl -fsSL -o /tmp/seqkit.tar.gz "https://github.com/shenwei356/seqkit/releases/download/v${SEQKIT_VERSION}/seqkit_linux_amd64.tar.gz" \
 && echo "${SEQKIT_SHA256}  /tmp/seqkit.tar.gz" | sha256sum -c - \
 && tar -xzf /tmp/seqkit.tar.gz -C /usr/local/bin seqkit \
 && apt-get purge -y --auto-remove curl bzip2 \
 && rm -rf /var/lib/apt/lists/* /tmp/*

COPY requirements.lock /tmp/build/requirements.lock
RUN pip install --no-cache-dir --require-hashes -r /tmp/build/requirements.lock

COPY pyproject.toml README.md LICENSE /tmp/build/
COPY src /tmp/build/src
RUN pip install --no-cache-dir --no-deps /tmp/build && rm -rf /tmp/build \
 && minimap2 --version && seqkit version && gfapdefinisher --help >/dev/null

ENV PYTHONDONTWRITEBYTECODE=1
