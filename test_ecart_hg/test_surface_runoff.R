# =============================================================================
# CENTURY-Hg with the export of dissolved Hg written as in ORCHIDEE-Hg
# -----------------------------------------------------------------------------
# In ORCHIDEE-Hg, dissolved Hg leaves with the SURFACE runoff only, from the
# first five layers (0-4.5 cm), and most of the Hg stays in the first millimetre.
# Leaching 3 of CENTURY-Hg uses runoff + drainage and the water of 0-20 cm :
#     export = phi  * (runoff + drainage) / water 0-20 cm        (month-1)
# Here it is replaced by leaching 4 of century_hg.R :
#     export = beta * surface runoff / water 0-4.5 cm            (month-1)
# beta (-) = share of the dissolved Hg that the surface runoff can take.
#   "profile" : beta computed for each cell from the dissolved Hg and the water
#               of the ORCHIDEE-Hg layers, 1901-1920. Nothing is fitted.
#   "mean"    : one beta, mean of the profile values of the 12 cells of the fit.
#   "by vegetation" : two values, medians of the profiles for the cells where needleleaf
#               (PFT 4) or broadleaf (PFT 6) trees dominate.
#   "fitted"  : one beta, fitted on the mean Hg export of the same 12 cells, 1901-1920.
# phi is refitted here on the same 12 cells, so that phi and beta are compared fairly.
#
# Approximations : the published surface runoff is that of the forest soil only
# (runoff_forest, annual); its months follow runoff + drainage.
#
# Usage : Rscript test_surface_runoff.R (about 3 minutes on 4 cores)
# =============================================================================
model_dir <- "/mnt/project-files/century_hg/"        # <- change this on your computer
test_dir  <- paste0(model_dir, "test_ecart_hg/")
grid_dir  <- paste0(model_dir, "donnees_orchidee_grille/")

# --- 1. Load the model with the other data folder ----------------------------------------------
code <- readLines(paste0(model_dir, "century_hg.R"))
swap <- function(pattern, new) {
  i <- grep(pattern, code)
  if (length(i) != 1) stop("Line not found in century_hg.R : ", pattern)
  code[i] <<- new
}
swap("^data_dir <-", "data_dir <- grid_dir")
swap("^amplitude <-", "amplitude <- cbind(air_temp[, 1:4], amplitude_thermique_degC = 0)  # not used here")
commandArgs <- function(...) "none"
eval(parse(text = code), envir = globalenv())
rm(commandArgs)

# --- 2. Surface runoff, beta of each cell --------------------------------------------------------
s <- read_data("ruissellement_surface_et_dohg_annuel.csv")
s$cell <- paste(s$maille_lat, s$maille_lon)
cells  <- soil$cell
u_cell <- match(units$cell, cells)                    # cell number of each unit
first <- s$annee %in% 1901:1920
beta_by_cell <- tapply(beta_cell, factor(units$cell, cells), mean)       # beta_cell of century_hg.R is given by unit

# --- 3. One run, cell means of two periods ------------------------------------------------------
all <- read.csv(paste0(test_dir, "all_cells_by_cell.csv"))                         # made by test_all_cells.R
text <- sapply(all, is.character)
all[text] <- lapply(all[text], trimws)
all <- all[all$run == "phi 0.081", ]
fitted_cells <- unique(all$cell[as.logical(all$fitted)])
periods <- list("1901-1920" = 1901:1920, "2010-2019" = 2010:2019)
numbers <- c("C_active", "C_slow", "C_passive", "Hg_active", "Hg_slow", "Hg_passive", "Hg_leached", "Hg_air_soil")
one_run <- function(options) {
  sim <- do.call(simulate, options)
  a <- annual_table(sim)
  a$cell <- paste(a$lat, a$lon)
  out <- NULL
  for (p in names(periods)) {
    y <- a[a$year %in% periods[[p]], ]
    x <- rowsum(y[, numbers] * y$fraction, y$cell) / length(periods[[p]])
    out <- rbind(out, data.frame(cell = rownames(x), period = p, Hg_soil = rowSums(x[, 4:6]), C_soil = rowSums(x[, 1:3]),
                                 Hg_export = x$Hg_leached, Hg_air = x$Hg_air_soil, worst = sim$worst))
  }
  out
}
surface <- function(b) list(leaching = 4, beta = as.vector(rep_len(b, length(cells))[u_cell]))
total   <- function(p) list(leaching = 3, phi = p)
run_all <- function(jobs) {
  r <- parallel::mclapply(jobs, one_run, mc.cores = 4)
  bad <- !sapply(r, is.data.frame)
  if (any(bad)) stop(r[bad][[1]])
  r
}

# --- 4. Fit phi and beta on the 12 cells, mean Hg export 1901-1920 ------------------------------------
if (length(fitted_cells) != 12) stop("The 12 cells of the fit were not found")
target <- mean(all$orc_Hg_export[all$cell %in% fitted_cells & all$period == "1901-1920"])
fit_export <- function(r) mean(r$Hg_export[r$cell %in% fitted_cells & r$period == "1901-1920"])
try_values <- c(0.03, 0.055, 0.08, 0.12)
scan <- run_all(c(lapply(try_values, surface), lapply(try_values, total)))
e <- sapply(scan, fit_export)
print(round(rbind(value = try_values, export_beta = e[1:4], export_phi = e[5:8]), 3))
interpolate <- function(e) {
  if (target < min(e) || target > max(e)) stop("Target outside the scan")
  exp(approx(e, log(try_values), target)$y)
}
beta_fit <- interpolate(e[1:4])
phi_fit  <- interpolate(e[5:8])
beta_mean <- mean(beta_by_cell[cells %in% fitted_cells])
cat("Target export", round(target, 2), " beta fitted", signif(beta_fit, 3), " beta mean of the profiles", signif(beta_mean, 3), " phi fitted", signif(phi_fit, 3), "\n")

# beta by vegetation : median of the profiles of the cells with the same main PFT (4 = needleleaf, 6 = broadleaf)
main <- all$main_pft[match(cells, all$cell)]
beta_pft <- as.vector(tapply(beta_by_cell, main, median)[as.character(main)])

# --- 5. Final runs and scores ----------------------------------------------------------------------------
jobs <- list("total outflow, phi fitted" = total(phi_fit), "surface runoff, beta fitted" = surface(beta_fit),
             "surface runoff, beta mean" = surface(beta_mean), "surface runoff, beta by vegetation" = surface(beta_pft),
             "surface runoff, beta profile" = surface(beta_by_cell),
             # deposition can also leave while it is dissolved, before it joins the soil pools (existing option of the model)
             "surface runoff, beta profile, deposition leached" = c(surface(beta_by_cell), leach_deposition = TRUE))
final <- run_all(jobs)
final <- do.call(rbind, lapply(seq_along(jobs), function(i) cbind(run = names(jobs)[i], final[[i]])))
keep <- c("cell", "period", "orc_Hg_soil", "orc_C_soil", "orc_Hg_export", "layer1_share", "clay", "main_pft", "T_air", "outflow_mm_yr")
final <- merge(final, all[, keep])
final$fitted <- final$cell %in% fitted_cells
final$beta_profile <- beta_by_cell[match(final$cell, cells)]
final$surface_runoff_mm_yr <- tapply(s$ruissellement_surface_foret_mm_an[first], s$cell[first], mean)[final$cell]
write.csv(format(final, digits = 6), paste0(test_dir, "surface_runoff_by_cell.csv"), row.names = FALSE)
score <- function(x) {
  r <- log2(x$Hg_soil / x$orc_Hg_soil)
  data.frame(n = nrow(x), Hg_century = mean(x$Hg_soil) / 1000, Hg_orchidee = mean(x$orc_Hg_soil) / 1000, median_ratio = 2^median(r),
             factor_1.5 = sum(abs(r) < log2(1.5)), factor_2 = sum(abs(r) < 1), spread = 2^sd(r), rank_cor = cor(x$Hg_soil, x$orc_Hg_soil, method = "spearman"),
             C_century = mean(x$C_soil) / 1000, C_orchidee = mean(x$orc_C_soil) / 1000,
             export_century = mean(x$Hg_export), export_orchidee = mean(x$orc_Hg_export))
}
g <- split(final, list(final$run, ifelse(final$fitted, "fit cells", "new cells"), final$period), sep = " | ")
scores <- do.call(rbind, lapply(names(g), function(n) cbind(group = n, score(g[[n]]))))
write.csv(cbind(scores[1], signif(scores[-1], 4)), paste0(test_dir, "surface_runoff_scores.csv"), row.names = FALSE)
options(width = 220)
print(cbind(scores[1], signif(scores[-1], 3)))
one <- final[final$run == names(jobs)[1] & final$period == "1901-1920", ]
cat("beta of the profiles by main PFT of the cell :\n")
print(aggregate(beta_profile ~ main_pft, one, function(v) signif(c(n = length(v), min = min(v), median = median(v), max = max(v)), 2)))
cat("Largest C or Hg balance error of a step :", max(final$worst), "\n")
