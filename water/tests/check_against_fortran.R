# =============================================================================
# Check : century_water.R against the original Fortran of CENTURY 4.5 (h2olos.f)
# -----------------------------------------------------------------------------
# 53 cells, 1901-1930. The Fortran source is not copied here. To prepare it :
#   1. get Century4.5_PC_source_July-09-2007 from github.com/lapig-ufg/jackknife-scripts
#   2. copy h2olos.f, snowcent.f, pevap.f, shwave.f, line.f and all *.inc in one folder, with fortran_driver.f
#   3. in snowcent.f, after "snlq = snlq - evsnow * (snlq/snowtot)", set snow and snlq to 0 when
#      abs(snow) < 1.0e-5. Without this, a rounding rest of -6e-8 cm of snow stops evaporation for months.
#   4. gfortran -O1 -std=legacy -w -o drv *.f
# Usage : Rscript check_against_fortran.R <folder with drv>
# =============================================================================
folder <- commandArgs(trailingOnly = TRUE)[1]
commandArgs <- function(...) "none"
source("/mnt/project-files/century_hg/water/century_water.R")      # <- change this on your computer
rm(commandArgs)
setwd(folder)
site <- read_us_cells()
n <- length(site$cells); n_months <- 360
series <- c("rain", "temperature", "t_range", "leaf_biomass", "litter_biomass")
site[series] <- lapply(site[series], function(x) x[, 1:n_months])
for (soil in c("gupta_larson", "orchidee")) {
  s <- soil_limits(site, modifyList(water_options, list(soil = soil)))
  f <- file("in.txt", "w")
  writeLines(paste(n, n_months), f)
  for (i in 1:n) {
    writeLines(as.character(site$lat[i]), f)
    write(rbind(s$field[i, ], s$wilting[i, ]), f, ncolumns = 2)
    write(do.call(rbind, lapply(site[series], function(x) x[i, ])), f, ncolumns = 5)
  }
  close(f)
  system("./drv < in.txt > out.txt")
  fortran <- as.matrix(read.table("out.txt"))
  w <- century_water(site, soil = soil, melt_with_snow = "code", spinup_months = integer(0))
  r <- list(runoff = w$runoff, drainage = w$drainage, percolation_30cm = w$percolation_30cm, evaporation = w$evaporation,
            transpiration = w$transpiration, snow = w$snow, layer_1 = w$water[, 1, ], layer_4 = w$water[, 4, ])
  gap <- sapply(1:8, function(k) max(abs(as.vector(t(r[[k]])) - 10 * fortran[, k])))
  cat(soil, ": largest difference in one month (mm)\n")
  print(signif(setNames(gap, names(r)), 2))
  cat("Fortran budget (mm per year) : rain", 10 * sum(site$rain) / n / 30, " evaporation + transpiration + runoff + drainage",
      10 * sum(fortran[, c(1, 2, 4, 5)]) / n / 30, "\n")
}
