FROM tcr-opencode:2.0.18

USER root

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        ripgrep \
    && rm -rf /var/lib/apt/lists/*

USER agent
