FROM bioconductor/bioconductor_docker:devel

RUN apt-get update \
	&& apt-get install -y \
	apt-utils \
	libxml2-dev \
	libglpk-dev \
	libnode-dev \
	libgit2-dev

LABEL org.opencontainers.image.licenses="GPL-2.0-or-later" \
      org.opencontainers.image.source="https://github.com/rocker-org/rocker-versioned2" 

COPY install_shiny_server.sh ./install_shiny_server.sh
RUN chmod 755 ./install_shiny_server.sh
RUN R -e 'write("", file = file.path(R.home("etc"), "Rprofile.site"), append = TRUE); write("local({ r <- getOption(\"repos\"); r[\"CRAN\"] <- \"https://cran.r-project.org\"; options(repos = r) })", file = file.path(R.home("etc"), "Rprofile.site"), append = TRUE)'
RUN ./install_shiny_server.sh

RUN R -e 'r <- getOption("repos"); r["CRAN"] <- "https://cran.r-project.org"; options(repos = r); \
  pkgs <- c("base64enc", "jsonlite", "htmltools", "httpuv", "htmlwidgets", "ggplot2", "DBI", "later", "promises", \
            "survminer", "survival", "fastmatch", "reshape2", "beeswarm", "grDevices", "shinycssloaders", \
            "shinythemes", "networkD3", "httr", "RColorBrewer", "psych", "stringr", "shiny", "shinydashboard", \
            "shinyWidgets", "shinybusy", "matrixStats", "flatxml", "excelR", "shinyjs", "shinyFiles", "DT", \
            "plotly", "openxlsx", "yaml", "curl", "sortable", "BiocManager", "password", "ggseqlogo", \
            "devtools", "remotes", "Matrix", "RSQLite", "ROCR", "drc"); \
  BiocManager::install(pkgs, update = FALSE, ask = FALSE, Ncpus = max(1L, parallel::detectCores())); \
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]; \
  if (length(missing) > 0) stop("Missing CRAN packages: ", paste(missing, collapse = ", "))'
RUN R -e 'r <- getOption("repos"); r["CRAN"] <- "https://cran.r-project.org"; options(repos = r); \
  bpkgs <- c("Biobase", "fgsea", "S4Vectors", "SummarizedExperiment"); \
  BiocManager::install(bpkgs, update = FALSE, ask = FALSE, Ncpus = max(1L, parallel::detectCores())); \
  missing <- bpkgs[!vapply(bpkgs, requireNamespace, logical(1), quietly = TRUE)]; \
  if (length(missing) > 0) stop("Missing Bioconductor packages: ", paste(missing, collapse = ", "))'
RUN R -e 'remotes::install_github("mengchen18/omicsViewer", dependencies = FALSE, upgrade = "never"); stopifnot(requireNamespace("omicsViewer"))'


RUN mkdir -p /srv/shiny-server/sample-apps/ExpressionSetViewer
COPY app/ui.R /srv/shiny-server/sample-apps/ExpressionSetViewer/
COPY app/server.R /srv/shiny-server/sample-apps/ExpressionSetViewer/

RUN mkdir /media/ExpressionSetViewerData
RUN chmod 775 /media/ExpressionSetViewerData

# expose port
EXPOSE 3838

# run app on container start
CMD ["R", "-e", "shiny::runApp('/srv/shiny-server/sample-apps/ExpressionSetViewer/', host = '0.0.0.0', port = 3838)"]
