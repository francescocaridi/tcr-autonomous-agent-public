FROM tcr-opencode:2.0.18

USER root

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
       ripgrep curl ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# OpenCode 2.3.2: keep the original binary untouched.
RUN mkdir -p /opt/opencode-2.3.2 \
    && curl -fsSL \
       https://opencode.ai/files/bin/2.3.2/opencode-linux-x64.tar.gz \
       -o /tmp/opencode.tar.gz \
    && echo "563b5d663637226b6e3bb4bb6803281bc39b0d2cd88db06d674b6420aab009b0  /tmp/opencode.tar.gz" \
       | sha256sum -c - \
    && tar -xzf /tmp/opencode.tar.gz -C /opt/opencode-2.3.2 \
    && rm /tmp/opencode.tar.gz

# Keep the Claude Code version fixed for reproducibility.
ENV DISABLE_AUTOUPDATER=1

USER agent

RUN curl -fsSL https://claude.ai/install.sh | bash -s 2.1.329

USER root

RUN mkdir -p /opt/claude/bin \
    && install -m 0755 \
       "$(readlink -f /home/agent/.local/bin/claude)" \
       /opt/claude/bin/claude

USER agent

ENV PATH="/opt/claude/bin:${PATH}"
ENV OPENCODE_CLAUDE_PATH="/opt/claude/bin/claude"

RUN /opt/opencode-2.3.2/opencode --version \
    && /opt/claude/bin/claude --version
