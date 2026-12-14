# figures/_setup.R -- common start of every analysis script (run from the repository root).
source("config.R")
source("R/functions.R")

library(future)
plan("multiprocess", workers = n_workers)
options(future.globals.maxSize = 8000 * 1024^2)

suppressPackageStartupMessages({
  library(tidyverse)
  library(Matrix)
  library(RColorBrewer)
  library(patchwork)
})
