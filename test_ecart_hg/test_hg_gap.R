# =============================================================================
# Why does CENTURY-Hg match the C of ORCHIDEE-Hg but not its Hg ?
# -----------------------------------------------------------------------------
# This file does not change century_hg.R. It loads its functions and replaces
# transfer_table() in memory for one test only.
#
#   Test A : leaching 3 with different values of phi, for C and for Hg
#   Test B : same, but Hg is lost to the air as easily as C (no recycling of Hg)
#   Test C : same as A, but the deposited Hg can also be leached
#   Test D : phi chosen on the Hg EXPORT of ORCHIDEE-Hg in 1901-1920,
#            then checked on the Hg STOCKS, not used for the choice
#
# Input  : orchidee_hg_budget_by_cell.csv (Hg export = inputs - emissions - change of stock)
# Usage  : Rscript test_hg_gap.R          (base R only, about 4 minutes on 4 cores)
# =============================================================================

# --- 1. Model and data ----------------------------------------------------------
model_dir <- "/mnt/project-files/century_hg/"      # <- change this on your computer
test_dir  <- paste0(model_dir, "test_ecart_hg/")
commandArgs <- function(...) "none"                 # load the functions, run nothing
source(paste0(model_dir, "century_hg.R"))
rm(commandArgs)

budget <- read.csv(paste0(test_dir, "orchidee_hg_budget_by_cell.csv"))
budget$cell <- paste(budget$lat, budget$lon)
cells6 <- soil$cell[soil$pft_sites == 6]            # cells of the broadleaf sites

# --- 2. Option of test B : Hg lost like C ------------------------------------------
default_options$hg_like_c <- FALSE
original_table <- transfer_table
transfer_table <- function(opt, Ls_surf, Ls_soil) {
  tab <- original_table(opt, Ls_surf, Ls_soil)
  if (opt$hg_like_c) { tab$H1 <- tab$C1; tab$H2 <- tab$C2 }
  tab
}

# --- 3. Functions --------------------------------------------------------------------
# Mean of each cell (weighted by the PFT fractions) for two periods
numbers <- c("C_active", "C_slow", "C_passive", "Hg_active", "Hg_slow", "Hg_passive",
             "C_leached", "Hg_leached", "Hg_air_litter", "Hg_air_soil")
one_test <- function(test, ...) {
  sim <- simulate(...)
  a <- annual_table(sim)
  a$cell <- paste(a$lat, a$lon)
  a <- a[a$cell %in% cells6, ]
  out <- NULL
  for (first in c(1901, 2010)) {
    last <- if (first == 1901) 1920 else 2019
    b <- a[a$year >= first & a$year <= last, ]
    x <- rowsum(b[, numbers] * b$fraction, b$cell) / (last - first + 1)
    out <- rbind(out, data.frame(test, leaching = sim$opt$leaching, phi = sim$opt$phi, cell = rownames(x),
                                 first_year = first, x, balance_error = sim$worst, row.names = NULL))
  }
  out$C_soil  <- out$C_active  + out$C_slow  + out$C_passive
  out$Hg_soil <- out$Hg_active + out$Hg_slow + out$Hg_passive
  out
}
run_all <- function(jobs) {
  res <- parallel::mclapply(jobs, function(j) do.call(one_test, j), mc.cores = 4, mc.preschedule = FALSE)
  bad <- !sapply(res, is.data.frame)
  if (any(bad)) stop("Failed: ", res[bad][[1]])
  do.call(rbind, res)
}

# --- 4. Tests A, B, C -------------------------------------------------------------------
phi_list <- c(0, 0.01, 0.02, 0.05, 0.1, 0.2, 1)
jobs <- list(list("leaching 1", leaching = 1))
for (p in phi_list) {
  jobs <- c(jobs, list(list("A", leaching = 3, phi = p),
                       list("B", leaching = 3, phi = p, hg_like_c = TRUE),
                       list("C", leaching = 3, phi = p, leach_deposition = TRUE)))
}
results <- run_all(jobs)

# --- 5. Test D : one phi for all cells, from the mean export of 1901-1920 ---------------
target <- mean(budget$Hg_export[budget$first_year == 1901])
export_at <- function(phi, dep) {
  mean(one_test("fit", leaching = 3, phi = phi, leach_deposition = dep)$Hg_leached[1:length(cells6)])
}
fit_phi <- function(dep) uniroot(function(x) export_at(exp(x), dep) - target, log(c(0.002, 0.5)), tol = 0.01)$root
fitted <- exp(unlist(parallel::mclapply(c(FALSE, TRUE), fit_phi, mc.cores = 2)))
cat("phi fitted on the Hg export :", signif(fitted, 3), "(deposition not leached, leached)\n")
results <- rbind(results, run_all(list(
  list("D", leaching = 3, phi = fitted[1]),
  list("D, deposition leached", leaching = 3, phi = fitted[2], leach_deposition = TRUE))))

# --- 6. Tables -----------------------------------------------------------------------------
write.csv(format(results, digits = 6), paste0(test_dir, "results_by_cell.csv"), row.names = FALSE)
means <- aggregate(results[, c(numbers, "C_soil", "Hg_soil", "balance_error")],
                   results[, c("first_year", "phi", "test")], mean)
means <- means[order(means$first_year, means$test, means$phi), ]
write.csv(cbind(means[, 3:1], signif(means[, -(1:3)], 4)), paste0(test_dir, "results_mean.csv"), row.names = FALSE)
options(width = 220)
print(cbind(means[, 3:1], signif(means[, c("C_soil", "C_leached", "Hg_active", "Hg_slow", "Hg_passive", "Hg_soil",
                                           "Hg_leached", "Hg_air_litter", "Hg_air_soil", "balance_error")], 3)), row.names = FALSE)

# Cell by cell : fitted runs against ORCHIDEE-Hg, 0-18.6 cm
r <- reference
r$cell <- paste(r$maille_lat, r$maille_lon)
r$Hg <- r$Hg_actif_ug_m2_0_18.6cm + r$Hg_lent_ug_m2_0_18.6cm + r$Hg_passif_ug_m2_0_18.6cm
r$C  <- r$C_actif_gC_m2_0_18.6cm + r$C_lent_gC_m2_0_18.6cm + r$C_passif_gC_m2_0_18.6cm
r <- r[r$annee %in% 2010:2019, ]
ref_Hg <- tapply(r$Hg, r$cell, mean)[cells6]
ref_C  <- tapply(r$C,  r$cell, mean)[cells6]
for (t in c("leaching 1", "D", "D, deposition leached")) {
  x <- results[results$test == t & results$first_year == 2010, ]
  x <- x[match(cells6, x$cell), ]
  cat(sprintf("%-24s Hg : mean ratio %.2f, within a factor 2 : %d/13, rank correlation %.2f | C : mean ratio %.2f, rank correlation %.2f\n",
              t, mean(x$Hg_soil) / mean(ref_Hg), sum(abs(log2(x$Hg_soil / ref_Hg)) < 1), cor(x$Hg_soil, ref_Hg, method = "spearman"),
              mean(x$C_soil) / mean(ref_C), cor(x$C_soil, ref_C, method = "spearman")))
}
