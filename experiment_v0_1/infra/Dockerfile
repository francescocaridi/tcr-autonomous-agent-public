
FROM python:3.11-slim

# System dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    bash \
    ca-certificates \
    curl \
    git \
    libatomic1 \
    && rm -rf /var/lib/apt/lists/*

# Scientific Python dependencies
RUN python -m pip install --no-cache-dir \
    numpy==2.2.6 \
    pandas==2.2.3 \
    scipy==1.15.3

# Install a fixed OpenCode V2 version
ARG OPENCODE_VERSION=2.0.18

RUN curl -fsSL https://opencode.ai/v2/install \
        -o /tmp/install-opencode.sh \
    && bash /tmp/install-opencode.sh \
        --version "$OPENCODE_VERSION" \
        --no-modify-path \
    && install -m 755 \
        /root/.opencode/bin/opencode \
        /usr/local/bin/opencode \
    && rm -f /tmp/install-opencode.sh

# Create a non-root user for agent execution
RUN useradd -m -u 1000 -s /bin/bash agent \
    && mkdir -p /workspace \
    && chown agent:agent /workspace

ENV HOME=/home/agent

USER agent

WORKDIR /workspace

CMD ["/bin/bash"]
