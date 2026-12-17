# syntax=docker/dockerfile:1.4

# Create an image to install the COWBAT pipeline
FROM ubuntu:22.04 AS setup

# Install packages
RUN apt update -y -qq && apt install -y git wget

# Change dir
WORKDIR /opt

# Install miniconda
RUN wget https://repo.continuum.io/miniconda/Miniconda3-latest-Linux-x86_64.sh -O /opt/miniconda.sh && \
	bash /opt/miniconda.sh -b -p /opt/miniconda && \
	rm miniconda.sh

# Add miniconda to PATH
ENV PATH=/opt/miniconda/bin:$PATH

# Add conda channels
RUN conda config --add channels Freenome && \
	conda config --add channels bioconda && \
	conda config --add channels conda-forge

# Install mamba
RUN conda install mamba -n base -c conda-forge

WORKDIR /opt/COWBAT
COPY environment.yml environment-seqsero2.yml setup.py README.md LICENSE ./
COPY cowbat/ ./cowbat/
COPY --from=genewrappers . /opt/genewrappers/
COPY --from=genemethods . /opt/genemethods/
RUN mamba env create --file environment.yml && \
	mamba env create --file environment-seqsero2.yml


# Create a lightweight image with only the cowbat environment created above
FROM ubuntu:22.04

LABEL maintainer="Adam Koziol <adam.koziol@inspection.gc.ca>"

RUN apt-get update -qq && apt-get install -y --no-install-recommends \
	docker.io docker-compose-v2 \
	&& rm -rf /var/lib/apt/lists/*

# Copy the environment
COPY --from=setup /opt/miniconda/envs/cowbat /opt/miniconda/envs/cowbat
COPY --from=setup /opt/miniconda/envs/seqsero2 /opt/miniconda/envs/seqsero2
COPY --from=setup /opt/genewrappers /opt/genewrappers
COPY --from=setup /opt/genemethods /opt/genemethods

# Add binaries to PATH
ENV PATH=/opt/miniconda/envs/seqsero2/lib/python3.7/site-packages/bin:/opt/miniconda/envs/seqsero2/bin:/opt/miniconda/envs/cowbat/bin:$PATH

# Set the language to use utf-8 encoding - encountered issues parsing accented characters in Mash database
ENV LANG=C.UTF-8

# Work-around to get MOB-suite dependencies to work
RUN ln -s /opt/miniconda/envs/cowbat/bin/show-coords /usr/local/bin/show-coords
