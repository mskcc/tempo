FROM ubuntu:22.04

ARG TARGETARCH

LABEL maintainer="Anne Marie Noronha (noronhaa@mskcc.org)" \
      version.ubuntu="22.04" \
      version.delly="2.8.2" \
      version.bcftools="1.13" \
      version.image="0.0.5"

ENV delly_version=2.8.2

RUN apt-get update -y && apt-get install -y --no-install-recommends \
      bcftools \
      tabix \
      procps \
      libnss-sss \
      ca-certificates \
      curl \
    && rm -rf /var/lib/apt/lists/*

RUN curl -fsSL -o /usr/local/bin/delly \
      https://github.com/dellytools/delly/releases/download/v${delly_version}/delly-v${delly_version}-linux-${TARGETARCH} \
    && chmod +x /usr/local/bin/delly
