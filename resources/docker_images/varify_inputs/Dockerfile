# Use the official Python image from Docker Hub Debian-bullseye
FROM python:3.10

# Image information 
LABEL name="hyperspace input-validation"
LABEL version="2.0"
LABEL author="Jim Beck"
LABEL maintainer="Jim Beck"
LABEL released="12.20.2021"
LABEL updated="10.31.2023"


# Set the working directory 
WORKDIR /app
COPY /src /app
RUN mkdir /app/output /app/tmp /app/genome

# Debian Linux dependencies
ARG DEBIAN_FORNTEND=noninteractive
RUN apt-get update \
    && apt-get -y upgrade \
    && apt-get install -y \
        unzip \
        curl \
    && curl "https://awscli.amazonaws.com/awscli-exe-linux-x86_64.zip" -o "awscliv2.zip" \
    && unzip awscliv2.zip \
    && ./aws/install \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir --upgrade pip \
    && pip install --no-cache-dir -r requirements.txt

CMD ["bin/sh" , "-c", "validate_input.py > output/validate.log 2>&1"]

