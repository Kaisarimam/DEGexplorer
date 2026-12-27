# DEGexplorer as a web app in a container.
#
#   docker build -t degexplorer .
#   docker run --rm -p 7860:7860 degexplorer      then open http://localhost:7860
FROM rocker/r-ver:4.6.2

RUN apt-get update && apt-get install -y --no-install-recommends \
      libcurl4-openssl-dev libssl-dev libxml2-dev zlib1g-dev libbz2-dev liblzma-dev \
      libcairo2-dev libxt-dev libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
      libpng-dev libtiff5-dev libjpeg-dev libwebp-dev libglpk-dev libgmp3-dev libgsl-dev \
      libhdf5-dev libuv1-dev libmagick++-dev cmake zip unzip fonts-liberation && \
    rm -rf /var/lib/apt/lists/*

COPY install_dependencies.R /tmp/
RUN Rscript /tmp/install_dependencies.R --all && Rscript -e 'BiocManager::install("org.Mm.eg.db", ask = FALSE, update = FALSE)'

COPY . /srv/degexplorer
RUN useradd -m -u 1000 app && chown -R app:app /srv/degexplorer
USER app
ENV HOME=/home/app LANG=C.UTF-8 LC_ALL=C.UTF-8 DEGEXPLORER_HOSTED=true DEGEXPLORER_MAX_UPLOAD_MB=300 PORT=7860
EXPOSE 7860
CMD ["Rscript", "-e", "shiny::runApp('/srv/degexplorer', host = '0.0.0.0', port = as.integer(Sys.getenv('PORT', '7860')))"]
