FROM python:3.11-slim-bookworm

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    MPLCONFIGDIR=/tmp/matplotlib \
    HISTOWMICS_HOME=/tmp/histoplus

RUN apt-get update \
    && apt-get install --yes --no-install-recommends procps libgl1 libglib2.0-0 \
    && rm -rf /var/lib/apt/lists/*

RUN pip install torch==2.6.0 torchvision==0.21.0 xformers==0.0.29.post3 \
    && pip install "histoplus @ https://github.com/owkin/histoplus/archive/576b94e528791c9f22c4d755bee01ec9a5743558.tar.gz" \
        openslide-python==1.4.6 openslide-bin==4.0.1.2 matplotlib==3.11.2 \
    && pip freeze > /opt/pip-freeze.txt

RUN pip install pandas==2.3.3 && pip freeze > /opt/pip-freeze.txt
