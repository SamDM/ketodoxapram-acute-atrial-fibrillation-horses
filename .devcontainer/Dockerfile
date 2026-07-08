# syntax=docker/dockerfile:1
# ==================================================================================================
FROM debian:13 AS opinionated-dev-setup
# ==================================================================================================

# Some install scripts assume bash, this makes following RUN commands use `bash` instead of `sh`.
# The `-c` flag says: "accept a command instead of starting interactive mode".
SHELL ["/bin/bash", "-c"]

# --------------------------------------------------------------------------------------------------
# Basic utilities

# Set sane defaults for the year 2026
ENV TZ=UTC
ENV LANG=en_US.UTF-8
ENV LC_ALL=en_US.UTF-8
ENV TERM=xterm-256color
ENV COLORTERM=truecolor
ENV EDITOR=hx

# Set a non-interactive mode for apt and install necessary tools
ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential \
      ca-certificates \
      curl \
      dirmngr \
      git \
      gnupg \
      locales \
      lsb-release \
      ncdu \
      openssh-client \
      sudo \
      vim \
      wget \
      xz-utils \
    && sed -i '/en_US.UTF-8/s/^# //g' /etc/locale.gen \
    && locale-gen \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# --------------------------------------------------------------------------------------------------
# Dev user account

# Create a user 'vscode' with a UID that matches the host (default 1000)
ARG USERNAME=vscode
ARG USER_UID=1000
ARG USER_GID=$USER_UID

# Create the user
RUN groupadd --gid $USER_GID $USERNAME \
    && useradd --uid $USER_UID --gid $USER_GID -m -s /bin/bash $USERNAME \
    # Allow no-password sudo
    && apt-get update \
    && apt-get install -y sudo \
    && echo $USERNAME ALL=\(root\) NOPASSWD:ALL > /etc/sudoers.d/$USERNAME \
    && chmod 0440 /etc/sudoers.d/$USERNAME

# Switch to this user
USER $USERNAME

# =============================================================================
FROM debian:13 AS ai-layer
# =============================================================================

RUN apt-get update && apt-get install -y --no-install-recommends \
      ca-certificates \
      curl \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

ARG NVM_VERSION=0.40.3
ARG NODEJS_VERSION=24

ENV NVM_DIR=/opt/nvm
ENV NODE_PATH=$NVM_DIR/versions/node/v${NODEJS_VERSION}/lib/node_modules
ENV PATH=$NVM_DIR/versions/node/v${NODEJS_VERSION}/bin:$PATH

RUN mkdir -p $NVM_DIR \
    && curl -o- https://raw.githubusercontent.com/nvm-sh/nvm/v${NVM_VERSION}/install.sh | bash \
    && . "$NVM_DIR/nvm.sh" \
    && nvm install $NODEJS_VERSION \
    && nvm alias default $NODEJS_VERSION \
    && nvm use $NODEJS_VERSION \
    && npm install -g @anthropic-ai/claude-code @google/gemini-cli \
    && nvm cache clear \
    && npm cache clean --force

# Store the actual node version for use in final stage
RUN . "$NVM_DIR/nvm.sh" \
    && NODE_VERSION_FULL=$(node --version) \
    && echo "$NODE_VERSION_FULL" > /opt/nvm/.node_version

# =============================================================================
FROM debian:13 AS typst-layer
# =============================================================================

RUN apt-get update && apt-get install -y --no-install-recommends \
      ca-certificates \
      curl \
      xz-utils \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

ARG TYPST_VERSION=0.14.2
RUN curl -LJO "https://github.com/typst/typst/releases/download/v${TYPST_VERSION}/typst-x86_64-unknown-linux-musl.tar.xz" \
    && tar -xf "typst-x86_64-unknown-linux-musl.tar.xz" \
    && mv typst-x86_64-unknown-linux-musl/typst /usr/local/bin/ \
    && rm -rf typst-x86_64-unknown-linux-musl*

# =============================================================================
FROM debian:13 AS r-layer
# =============================================================================

USER root

RUN apt-get update && apt-get install -y --no-install-recommends \
      r-base \
      # Build tools for compiling R packages from source
      build-essential \
      # Undeclared dependencies of various common r packages
      gfortran \
      libblas-dev \
      libcurl4-openssl-dev \
      libfontconfig1-dev \
      libfreetype6-dev \
      libfribidi-dev \
      libharfbuzz-dev \
      libicu-dev \
      libicu76 \
      libjpeg-dev \
      liblapack-dev \
      libpng-dev \
      libssh-dev \
      libssl-dev \
      libtiff5-dev \
      libxml2-dev \
      pandoc \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# R packages: VSCode integration
RUN --mount=type=cache,target=/root/.cache/R <<EOF
    # basic R integration, specific PR that fixes a bug with lintr
    # See https://github.com/REditorSupport/vscode-R/issues/1660
    R -e "install.packages(c('pak'), Ncpus=parallel::detectCores())"
    R -e 'pak::pkg_install("REditorSupport/languageserver@pull/706/head")'
    # plotting support, supplying an alternative repo to CRAN
    # See https://github.com/REditorSupport/vscode-R/issues/1588
    R -e "install.packages(
        'httpgd',
        repos = c('https://community.r-multiverse.org', 'https://cloud.r-project.org'),
        Ncpus=parallel::detectCores()
    )"
    # debugger support, also not on CRAN
    R -e "install.packages(
        'vscDebugger',
        repos = 'https://manuelhentschel.r-universe.dev'
    )"
EOF

# R packages: project dependencies
RUN --mount=type=cache,target=/root/.cache/R \
    R -e "install.packages(c( \
        'tidyverse', 'hexbin', 'svglite', 'ggrepel', 'ggtext', 'cowplot', \
        'DT', 'here', 'openxlsx2', 'xfun', \
        'usethis', 'nlraa' \
    ), Ncpus=parallel::detectCores())" \
    && R -e "pak::pkg_install('teunbrand/legendry')" \
    && R -e "pak::pkg_install('marcmenem/ggshadow')"

# ==================================================================================================
FROM opinionated-dev-setup AS final
# ==================================================================================================

# Switch to root for installing packages
USER root

# --------------------------------------------------------------------------------------------------
# Runtime dependencies

# R and its system dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
      r-base \
      libcurl4-openssl-dev \
      libfontconfig1-dev \
      libfreetype6-dev \
      libfribidi-dev \
      libharfbuzz-dev \
      libjpeg-dev \
      libpng-dev \
      libssh-dev \
      libssl-dev \
      libtiff5-dev \
      libxml2-dev \
      gfortran \
      libblas-dev \
      liblapack-dev \
      pandoc \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# --------------------------------------------------------------------------------------------------
# Copy software from builder stages

# AI tools (node, claude, gemini)
ENV NVM_DIR=/opt/nvm
COPY --from=ai-layer /opt/nvm /opt/nvm

# Set up PATH using the actual node version installed
RUN NODE_VERSION=$(cat /opt/nvm/.node_version) \
    && NODE_BIN_DIR="/opt/nvm/versions/node/${NODE_VERSION}/bin" \
    && echo "export PATH=${NODE_BIN_DIR}:\$PATH" >> /etc/profile.d/nodejs.sh \
    && chmod +x /etc/profile.d/nodejs.sh \
    # Create symlinks for common commands to work without sourcing profile
    && ln -s "${NODE_BIN_DIR}/node" /usr/local/bin/node \
    && ln -s "${NODE_BIN_DIR}/npm" /usr/local/bin/npm \
    && ln -s "${NODE_BIN_DIR}/npx" /usr/local/bin/npx \
    && ln -s "${NODE_BIN_DIR}/claude" /usr/local/bin/claude \
    && ln -s "${NODE_BIN_DIR}/gemini" /usr/local/bin/gemini

# Typst
COPY --from=typst-layer /usr/local/bin/typst /usr/local/bin/

# R packages (copy system site-library + setup user R package dir)
# See: https://github.com/r-lib/pak/issues/658
# Also, `R_LIBS_USER` only exists inside an R session, weird, I know.
COPY --from=r-layer /usr/local/lib/R/site-library /usr/local/lib/R/site-library
USER vscode
RUN Rscript -e 'dir.create(Sys.getenv("R_LIBS_USER"), recursive = TRUE, showWarnings = FALSE)'

# --------------------------------------------------------------------------------------------------
# Switch to dev user

USER vscode

ENTRYPOINT ["bash"]
