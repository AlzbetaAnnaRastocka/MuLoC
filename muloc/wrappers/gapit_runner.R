#!/usr/bin/env Rscript

parse_arguments <- function(args) {
  parsed <- list()

  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]

    if (!startsWith(key, "--")) {
      stop(paste("Unexpected argument:", key))
    }

    if (i == length(args)) {
      stop(paste("Missing value for argument:", key))
    }

    name <- sub("^--", "", key)
    parsed[[name]] <- args[[i + 1]]
    i <- i + 2
  }

  parsed
}

require_argument <- function(arguments, name) {
  value <- arguments[[name]]

  if (is.null(value) || value == "") {
    stop(paste("Missing required argument:", paste0("--", name)))
  }

  value
}

optional_argument <- function(arguments, name) {
  value <- arguments[[name]]

  if (is.null(value) || value == "") {
    return(NULL)
  }

  value
}

args <- parse_arguments(commandArgs(trailingOnly = TRUE))

hapmap_path <- normalizePath(require_argument(args, "hapmap"), mustWork = TRUE)
phenotype_path <- normalizePath(require_argument(args, "phenotype"), mustWork = TRUE)
outdir <- require_argument(args, "output")
model <- require_argument(args, "model")
pca_total <- optional_argument(args, "pca-total")
snp_maf <- optional_argument(args, "snp-maf")

if (!is.null(pca_total)) {
  pca_total <- as.integer(pca_total)

  if (is.na(pca_total)) {
    stop("--pca-total must be an integer.")
  }
}

if (!is.null(snp_maf)) {
  snp_maf <- as.numeric(snp_maf)

  if (is.na(snp_maf)) {
    stop("--snp-maf must be a number.")
  }
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir, mustWork = TRUE)

hapmap_header <- read.delim(
  hapmap_path,
  sep = "\t",
  nrows = 0,
  check.names = FALSE
)

if (ncol(hapmap_header) < 12) {
  stop("HapMap file does not contain sample columns.")
}

hapmap_taxa <- colnames(hapmap_header)[12:ncol(hapmap_header)]

myY <- read.table(
  phenotype_path,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!("Taxa" %in% colnames(myY))) {
  stop("Phenotype file must contain a Taxa column.")
}

trait_cols <- setdiff(colnames(myY), "Taxa")

if (length(trait_cols) != 1) {
  stop("Phenotype file must contain exactly one trait column besides Taxa.")
}

trait_col <- trait_cols[[1]]
overlap <- intersect(hapmap_taxa, myY[["Taxa"]])

cat("HapMap:", hapmap_path, "\n")
cat("Phenotype:", phenotype_path, "\n")
cat("Output:", outdir, "\n")
cat("Model:", model, "\n")
cat("PCA.total:", ifelse(is.null(pca_total), "GAPIT default", pca_total), "\n")
cat("SNP.MAF:", ifelse(is.null(snp_maf), "GAPIT default", snp_maf), "\n")
cat("Trait column:", trait_col, "\n")
cat("Overlapping taxa:", length(overlap), "\n")

if (length(overlap) == 0) {
  stop("No overlapping taxa between HapMap and phenotype file.")
}

myY <- myY[myY[["Taxa"]] %in% overlap, c("Taxa", trait_col)]
colnames(myY) <- c("Taxa", trait_col)

myG <- read.delim(
  hapmap_path,
  header = FALSE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

suppressPackageStartupMessages(library(GAPIT))

old_wd <- getwd()
on.exit(setwd(old_wd), add = TRUE)
setwd(outdir)

gapit_arguments <- list(
  Y = myY,
  G = myG,
  model = model,
  Geno.View.output = FALSE,
  Random.model = FALSE,
  file.output = TRUE
)

if (!is.null(pca_total)) {
  gapit_arguments[["PCA.total"]] <- pca_total
}

if (!is.null(snp_maf)) {
  gapit_arguments[["SNP.MAF"]] <- snp_maf
}

myGAPIT <- do.call(GAPIT, gapit_arguments)
