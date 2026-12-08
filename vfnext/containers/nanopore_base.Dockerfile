# Docker equivalent of Nanopore_baseContainer.sing, for NANOPORE mode where
# Singularity/Apptainer is unavailable (-profile docker; see NANOPORE.md).
# The version pins MUST match the .sing; tests/test_container_recipes.py checks.
FROM ubuntu:24.04

ARG HTSLIB_VERSION=1.21
ARG MINIMAP2_TAG=v2.28
ARG NETWORKX_VERSION=3.6.1
# bamdash (GENPLOTS coverage plot) at the ILLUMINA generate_plots version.
# kaleido 0.2.* bundles Chromium (1.x needs a separate Chrome); plotly 6.x
# deprecates kaleido 0.2, hence plotly 5.x. pysam 0.23.3 has Python 3.12 wheels.
ARG BAMDASH_VERSION=0.4.4
ARG KALEIDO_VERSION=0.2.1
ARG PLOTLY_VERSION=5.24.1
ARG PYSAM_VERSION=0.23.3
# The rest of bamdash's dependency closure (bamdash itself sets only lower
# bounds). Installed with --no-deps, so nothing outside this list enters.
ARG PANDAS_VERSION=3.0.6
ARG BIOPYTHON_VERSION=1.88
ARG NUMPY_VERSION=2.5.3
ARG PYTHON_DATEUTIL_VERSION=2.9.0.post0
ARG SIX_VERSION=1.17.0
ARG TENACITY_VERSION=9.1.4
ARG PACKAGING_VERSION=26.3
# Commits, not tags, on purpose; see Nanopore_baseContainer.sing.
ARG PORECHOP_ABI_COMMIT=0bc9f17f31d4ec1dcbab4796871cc09324cc143b
ARG BAMUTIL_COMMIT=017721cc07948558395e4934ec10d0f91407c5eb
# bamUtil's dependency; see Nanopore_baseContainer.sing for why not v1.0.15.
ARG LIBSTATGEN_COMMIT=fae4fca874b3b78bf9b61c0eae080c15edd976a4

ENV DEBIAN_FRONTEND=noninteractive
ENV PATH=/app/minimap2/:$PATH

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        git \
        curl \
        wget \
        less \
        ca-certificates \
        python3 \
        python3-pip \
        python3-setuptools \
        # coveragePlot runs under `#!/usr/bin/env python`.
        python-is-python3 \
        python3-dev \
        gcc \
        # automake provides aclocal for autoreconf (the .sing gets it as an
        # apt recommendation; this build uses --no-install-recommends).
        make autoconf automake \
        libbz2-dev liblzma-dev libncurses5-dev \
        libcurl4-openssl-dev libssl-dev zlib1g-dev \
        libgsl-dev \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# minimap2. aarch64 needs the NEON flags (the .sing is only built on x86_64).
RUN git clone --depth 1 --branch ${MINIMAP2_TAG} https://github.com/lh3/minimap2 \
    && cd minimap2 \
    && if [ "$(uname -m)" = "aarch64" ]; then make arm_neon=1 aarch64=1; else make; fi

# htslib
RUN wget -O htslib.tar.bz2 "https://github.com/samtools/htslib/releases/download/${HTSLIB_VERSION}/htslib-${HTSLIB_VERSION}.tar.bz2" \
    && tar -xf htslib.tar.bz2 \
    && cd htslib-${HTSLIB_VERSION} \
    && autoheader && autoreconf -i \
    && ./configure --prefix=/usr/local/ \
    && make && make install \
    # bcftools links dynamically against this libhts.so; without ldconfig it
    # fails at runtime with "libhts.so.3: cannot open shared object file".
    && ldconfig \
    && cd /app && rm -rf htslib.tar.bz2 htslib-${HTSLIB_VERSION}

# bcftools
RUN wget -O bcftools.tar.gz "https://github.com/samtools/bcftools/archive/${HTSLIB_VERSION}.tar.gz" \
    && tar xf bcftools.tar.gz \
    && cd bcftools-${HTSLIB_VERSION} \
    && autoheader && autoconf \
    && ./configure --enable-libgsl \
    && make \
    && mv bcftools /usr/local/bin \
    && cd /app && rm -rf bcftools.tar.gz bcftools-${HTSLIB_VERSION}

# samtools
RUN wget -O samtools.tar.bz2 "https://github.com/samtools/samtools/releases/download/${HTSLIB_VERSION}/samtools-${HTSLIB_VERSION}.tar.bz2" \
    && tar xf samtools.tar.bz2 \
    && cd samtools-${HTSLIB_VERSION} \
    && autoheader && autoconf -Wno-syntax \
    && ./configure --prefix /usr/local \
    && make && make install \
    && cd /app && rm -rf samtools.tar.bz2 samtools-${HTSLIB_VERSION}

# Porechop_ABI
RUN pip install --break-system-packages "networkx==${NETWORKX_VERSION}" \
    && git clone https://github.com/bonsai-team/Porechop_ABI.git \
    && cd Porechop_ABI \
    && git checkout ${PORECHOP_ABI_COMMIT} \
    && python3 setup.py install

# bamdash, for the GENPLOTS coverage plot. --no-deps installs exactly the pins
# above; pip check fails the build if a bump needs a dependency not listed.
RUN pip install --break-system-packages --no-deps \
        "bamdash==${BAMDASH_VERSION}" \
        "kaleido==${KALEIDO_VERSION}" \
        "plotly==${PLOTLY_VERSION}" \
        "pysam==${PYSAM_VERSION}" \
        "pandas==${PANDAS_VERSION}" \
        "biopython==${BIOPYTHON_VERSION}" \
        "numpy==${NUMPY_VERSION}" \
        "python-dateutil==${PYTHON_DATEUTIL_VERSION}" \
        "six==${SIX_VERSION}" \
        "tenacity==${TENACITY_VERSION}" \
        "packaging==${PACKAGING_VERSION}" \
    && pip check \
    && python -c "import bamdash, kaleido, plotly, pysam" \
    && bamdash --help > /dev/null

# bamUtil looks for ../libStatGen, so clone the pinned commit there. `make
# cloneLib` (unpinned) is deliberately not called, so a misplaced clone fails.
RUN git clone https://github.com/statgen/libStatGen.git \
    && cd libStatGen \
    && git checkout ${LIBSTATGEN_COMMIT}

RUN git clone https://github.com/statgen/bamUtil.git \
    && cd bamUtil \
    && git checkout ${BAMUTIL_COMMIT} \
    && make \
    && make install

# Mirrors the %test section of Nanopore_baseContainer.sing: fail the build here
# rather than in a pipeline run. No pipes and no `|| true`: RUN has no pipefail,
# so either would hide a failing tool (tests/test_container_recipes.py checks).
RUN python3 --version \
    && minimap2 --version \
    && samtools --version \
    && bcftools --version \
    && porechop_abi --version \
    && bam help > /dev/null 2>&1 \
    && bamdash --help > /dev/null

WORKDIR /
