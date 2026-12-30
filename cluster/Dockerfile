# The environment for running the package and its validation anywhere:
# the same R, the same packages (renv.lock) and the same CmdStan.
#
# The image holds only the environment; the project folder is mounted when
# the container runs, so results are written straight into it.
#
# GitHub Actions builds and publishes this image as
# ghcr.io/dm-k1/flatcor-simulation-studies (.github/workflows/image.yml;
# cluster/README.md) and tests in it. To build it yourself (20-40 minutes:
# CmdStan and some packages compile from source), from the project folder:
#   docker build -f cluster/Dockerfile -t flatcor-simulation-studies .
# (Docker reads cluster/Dockerfile.dockerignore next to this file, which needs
# BuildKit, the default since Docker 23)
# Run every study, or some of them (see run.R):
#   docker run --rm -v "$PWD":/project flatcor-simulation-studies
#   docker run --rm -v "$PWD":/project flatcor-simulation-studies \
#     Rscript run.R 1a

# R version as recorded in renv.lock. The tag alone is not enough: Rocker
# rebuilds its images now and then, with other system libraries. The digest is
# always the same image. For another R version, change both; the digest is on
# the tag's page at https://hub.docker.com/r/rocker/r-ver/tags
FROM rocker/r-ver:4.6.2@sha256:110cf95959f349835d9885b80772332a2bae4512c19afce99828d4a194ebe84c

# System libraries that the R packages compile against or load (networking; ICU
# for stringi; libuv for fs; libxml2; zlib and pkg-config for data.table), and
# git (the smoke test copies the files that are in git)
RUN apt-get update && apt-get install -y --no-install-recommends \
      git curl make cmake g++ \
      libcurl4-openssl-dev libssl-dev libxml2-dev libicu-dev libuv1-dev \
      zlib1g-dev pkg-config \
    && rm -rf /var/lib/apt/lists/*

# CmdStan, the version the validation was last run with, from its release
# (what cmdstanr::install_cmdstan() does too). Before the R packages: it
# needs only the compilers, so a change to renv.lock does not rebuild it.
ENV CMDSTAN_VERSION=2.40.0
RUN mkdir -p /opt/cmdstan \
 && curl -fsSL "https://github.com/stan-dev/cmdstan/releases/download/v${CMDSTAN_VERSION}/cmdstan-${CMDSTAN_VERSION}.tar.gz" \
      | tar -xz -C /opt/cmdstan \
 && make -C /opt/cmdstan/cmdstan-${CMDSTAN_VERSION} build -j"$(nproc)"
ENV CMDSTAN=/opt/cmdstan/cmdstan-${CMDSTAN_VERSION}

# BridgeStan's sources, the version of the bridgestan R package in renv.lock:
# the Bayes factors get their log density from it (bridgestan_density(), dmk's
# standalone file). A tiny model is compiled once here, so that BridgeStan's
# own first build (its stanc and bridge code) is in the image and a run needs
# no network for it.
ENV BRIDGESTAN_VERSION=2.9.0
RUN mkdir -p /opt/bridgestan \
 && curl -fsSL "https://github.com/roualdes/bridgestan/releases/download/v${BRIDGESTAN_VERSION}/bridgestan-${BRIDGESTAN_VERSION}.tar.gz" \
      | tar -xz -C /opt/bridgestan \
 && printf 'parameters { real x; }\nmodel { x ~ std_normal(); }\n' > /tmp/first.stan \
 && make -C /opt/bridgestan/bridgestan-${BRIDGESTAN_VERSION} /tmp/first_model.so \
 && rm -f /tmp/first*
ENV BRIDGESTAN=/opt/bridgestan/bridgestan-${BRIDGESTAN_VERSION}

# R packages at the versions in renv.lock, into the image's site library. The
# CRAN packages come ready-built from Posit's package manager (the same
# versions, older ones included), for the Ubuntu of this image: its name comes
# from /etc/os-release, because another R version can bring another Ubuntu.
# cmdstanr comes from the Stan r-universe, SBC and bridgestan from R-multiverse,
# flatcor, cached and SimScheduler from GitHub, all built here. The last three
# go last: renv installs in parallel and cannot see a GitHub package's
# dependencies before downloading it, so it once started flatcor before them.
# SimScheduler needs cached, so it comes after it.
COPY renv.lock /tmp/renv.lock
RUN . /etc/os-release \
 && export CRAN="https://p3m.dev/cran/__linux__/$VERSION_CODENAME/latest" \
 && export RESTORE='repos <- c(CRAN = Sys.getenv("CRAN"), RMultiverse = "https://r-multiverse.r-universe.dev"); restore <- function(...) renv::restore(lockfile = "/tmp/renv.lock", library = .libPaths()[1], prompt = FALSE, repos = repos, ...)' \
 && Rscript -e 'install.packages("renv", repos = "https://cloud.r-project.org")' \
 && Rscript -e 'eval(parse(text = Sys.getenv("RESTORE"))); restore(exclude = c("flatcor", "cached", "SimScheduler"))' \
 && Rscript -e 'eval(parse(text = Sys.getenv("RESTORE"))); restore(packages = c("flatcor", "cached"))' \
 && Rscript -e 'eval(parse(text = Sys.getenv("RESTORE"))); restore(packages = "SimScheduler")'

# A check right away, so a broken package fails the build here and not in the
# tests: every package in renv.lock loads (a ready-built package missing a
# system library fails to load)
RUN Rscript -e 'for (p in names(jsonlite::read_json("/tmp/renv.lock")$Packages)) loadNamespace(p)'

# git refuses to read a mounted repository owned by another user unless told
RUN git config --system --add safe.directory /project

WORKDIR /project
CMD ["Rscript", "run.R"]
