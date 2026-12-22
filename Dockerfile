# syntax=docker/dockerfile:1
FROM python:3.12-slim-bookworm

SHELL ["/bin/bash", "-o", "pipefail", "-c"]

ARG TARGETARCH
# For x86_64 CPUs without AVX2, build with: --build-arg X86_SIMD=sse41
ARG X86_SIMD=avx2

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    OPENMGDB_ROOT=/data \
    OPENMGDB_HOST=0.0.0.0 \
    OPENMGDB_PORT=8765 \
    OPENMGDB_SEARCH_THREADS=8

RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    curl \
    libgomp1 \
    samtools \
    tabix \
    zstd \
    && rm -rf /var/lib/apt/lists/*

# Install pinned, SHA256-verified static binaries for MMseqs2 (18-8cc5c) and Foldseek (11-b853a93)
RUN set -euo pipefail; \
    ARCH="${TARGETARCH:-}"; \
    if [ -z "$ARCH" ]; then \
      case "$(uname -m)" in \
        x86_64) ARCH="amd64" ;; \
        aarch64|arm64) ARCH="arm64" ;; \
        *) echo "Unsupported architecture: $(uname -m)" >&2; exit 1 ;; \
      esac; \
    fi; \
    if [ "$ARCH" = "amd64" ]; then \
      if [ "$X86_SIMD" = "sse41" ]; then \
        MM_FILE="mmseqs-linux-sse41.tar.gz"; \
        MM_SHA="0ece6a6af8f5d198bccabc98cb5fddfc9212ce04bb332e486bfdcc468c0d7b08"; \
        FS_FILE="foldseek-linux-sse41.tar.gz"; \
        FS_SHA="228aeaeb06af06a0c779a9755b0845c960b34b138970a004b64a1a5bb43eb021"; \
      else \
        MM_FILE="mmseqs-linux-avx2.tar.gz"; \
        MM_SHA="bd9b0234da5949ad528d5b5f9ea4cda9c1e23dce14b46c0791d4d919a76e61ce"; \
        FS_FILE="foldseek-linux-avx2.tar.gz"; \
        FS_SHA="322a33e62ac13b63b5f467b825c3c295b129deb4e0f0a445122478fee07859cf"; \
      fi; \
    elif [ "$ARCH" = "arm64" ]; then \
      MM_FILE="mmseqs-linux-arm64.tar.gz"; \
      MM_SHA="06c9a031331562e37eed3da79ef859d30a1a3ac5c5e334411dfaee5da5e9c0d0"; \
      FS_FILE="foldseek-linux-arm64.tar.gz"; \
      FS_SHA="37fad953c984a384bcbe8039192d589db86ae0317219e8f40f96cd8928d6ac14"; \
    else \
      echo "Unsupported TARGETARCH: $ARCH" >&2; exit 1; \
    fi; \
    TMPD="$(mktemp -d)"; \
    curl -fsSL "https://github.com/soedinglab/MMseqs2/releases/download/18-8cc5c/${MM_FILE}" -o "${TMPD}/mmseqs.tar.gz"; \
    echo "${MM_SHA}  ${TMPD}/mmseqs.tar.gz" | sha256sum -c -; \
    tar -xzf "${TMPD}/mmseqs.tar.gz" -C "${TMPD}" mmseqs/bin/mmseqs; \
    install -m 0755 "${TMPD}/mmseqs/bin/mmseqs" /usr/local/bin/mmseqs; \
    curl -fsSL "https://github.com/steineggerlab/foldseek/releases/download/11-b853a93/${FS_FILE}" -o "${TMPD}/foldseek.tar.gz"; \
    echo "${FS_SHA}  ${TMPD}/foldseek.tar.gz" | sha256sum -c -; \
    tar -xzf "${TMPD}/foldseek.tar.gz" -C "${TMPD}" foldseek/bin/foldseek; \
    install -m 0755 "${TMPD}/foldseek/bin/foldseek" /usr/local/bin/foldseek; \
    rm -rf "${TMPD}"; \
    mmseqs version >/dev/null; \
    foldseek version >/dev/null

WORKDIR /app
COPY pyproject.toml LICENSE ATTRIBUTION.md THIRD_PARTY_LICENSES.md README.md ./
COPY src ./src
COPY scripts/pull_from_r2.py ./scripts/pull_from_r2.py

ARG UID=1000
ARG GID=1000
RUN pip install --no-cache-dir . \
    && groupadd -g "${GID}" openmgdb \
    && useradd -m -u "${UID}" -g "${GID}" -s /bin/bash openmgdb \
    && mkdir -p /data \
    && chown -R openmgdb:openmgdb /app /data

USER openmgdb

EXPOSE 8765

HEALTHCHECK --interval=30s --timeout=5s --start-period=15s --retries=3 \
    CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8765/health', timeout=3)" || exit 1

CMD ["openmgdb", "serve", "--host", "0.0.0.0", "--port", "8765"]
