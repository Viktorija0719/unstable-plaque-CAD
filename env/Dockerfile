FROM rocker/r-ver:4.5.2

RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 python3-pip libcurl4-openssl-dev libssl-dev libxml2-dev \
    libfontconfig1-dev libfreetype6-dev libpng-dev libglpk-dev \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY requirements.txt install.R ./
RUN pip3 install --no-cache-dir --break-system-packages -r requirements.txt \
 && Rscript install.R

CMD ["bash"]
