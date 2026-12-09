FROM python:3.10-slim-bullseye
RUN cat > /etc/apt/sources.list <<'EOF'
deb http://archive.debian.org/debian bullseye main contrib non-free
deb http://archive.debian.org/debian bullseye-updates main contrib non-free
deb http://archive.debian.org/debian-security bullseye-security main contrib non-free
EOF
RUN apt-get update -y && \
apt-get install -y \
r-base \
r-base-dev \
wget \
gdb \
git vim \
ca-certificates \
less \
locales-all \
build-essential \
zlib1g-dev \
libeigen3-dev \
libgmp3-dev \
libboost-all-dev \
libbz2-dev \
liblzma-dev && \
apt-get clean && \
rm -rf /var/lib/apt/lists/*
RUN R -e "install.packages(c('tidyverse','readxl'), repos='https://cloud.r-project.org')"
ENV LANG=C.UTF-8 \
LC_ALL=C.UTF-8 \
PATH=$PATH:/workspaces/kmer_search:/workspaces/kmer_search/KMC/bin