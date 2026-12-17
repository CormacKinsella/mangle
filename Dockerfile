# Release image: copies the prebuilt binary
# procps provides `ps`, which Nextflow needs for -with-trace/-with-report/-with-timeline
FROM ubuntu:24.04
RUN apt-get update \
 && apt-get install -y --no-install-recommends procps \
 && rm -rf /var/lib/apt/lists/*
COPY mangle /usr/local/bin/mangle
LABEL org.opencontainers.image.source="https://github.com/CormacKinsella/mangle" \
      org.opencontainers.image.licenses="MIT"
