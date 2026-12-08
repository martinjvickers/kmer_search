FROM python:3.10-slim
RUN apt-get update -y && \
apt-get install -y \
r-base \
r-base-dev \
wget \
git vim \
ca-certificates \
less \
which \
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
LC_ALL=C.UTF-8