# =============================================================================
# CENTURY-Hg on all the published ORCHIDEE-Hg cells of the eastern USA
# -----------------------------------------------------------------------------
# Question : does phi = 0.081, fitted on 13 cells, also work on cells that were
# not used for the fit ? CENTURY-Hg gets the litterfall (C and Hg), the Hg
# deposition, the soil water and the runoff + drainage of ORCHIDEE-Hg.
#
# century_hg.R is not changed : its text is read, and only the data folder is
# replaced in memory. Setting "ORCHIDEE" only (the day-night temperature range,
# used by the CENTURY setting, is not extracted for these cells).
#
# Input : ../donnees_orchidee_grille/     Usage : Rscript test_all_cells.R (about 3 minutes)
# =============================================================================
model_dir <- "/mnt/project-files/century_hg/"        # <- change this on your computer
test_dir  <- paste0(model_dir, "test_ecart_hg/")
grid_dir  <- paste0(model_dir, "donnees_orchidee_grille/")

# --- 1. Load the model with the other data folder ----------------------------------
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
keep_only <- c("simulate", "annual_table")            # functions used below

# --- 2. Cells used for the fit ---------------------------------------------------------
fit <- read.csv(paste0(test_dir, "orchidee_hg_budget_by_cell.csv"))
fit_cells <- unique(paste(fit$lat, fit$lon))

# --- 3. ORCHIDEE-Hg, two periods -----------------------------------------------------
periods <- list("1901-1920" = 1901:1920, "2010-2019" = 2010:2019)
b <- read_data("reference_bilan_hg_par_maille.csv")
b$cell <- paste(b$maille_lat, b$maille_lon)
r <- reference
r$cell <- paste(r$maille_lat, r$maille_lon)
r$Hg <- r$Hg_actif_ug_m2_0_18.6cm + r$Hg_lent_ug_m2_0_18.6cm + r$Hg_passif_ug_m2_0_18.6cm
r$C  <- r$C_actif_gC_m2_0_18.6cm + r$C_lent_gC_m2_0_18.6cm + r$C_passif_gC_m2_0_18.6cm
orchidee <- function(period) {
  y <- periods[[period]]
  x <- b[b$annee %in% y, ]
  m <- aggregate(x[, grep("_an$", names(x))], x["cell"], mean)
  change <- tapply(x$Hg_stock_total_ug_m2, x$cell, function(s) (s[length(s)] - s[1]) / (length(s) - 1))[m$cell]
  s <- r[r$annee %in% y, ]
  data.frame(cell = m$cell, period,
             orc_Hg_soil = as.vector(tapply(s$Hg, s$cell, mean)[m$cell]), orc_C_soil = as.vector(tapply(s$C, s$cell, mean)[m$cell]),
             orc_Hg_export = as.vector(m$Hg_litiere_ug_m2_an + m$Hg_depot_ug_m2_an - m$Hg_emis_litiere_ug_m2_an - m$Hg_emis_sol_ug_m2_an - change),
             orc_Hg_air_soil = m$Hg_emis_sol_ug_m2_an, Hg_input = m$Hg_litiere_ug_m2_an + m$Hg_depot_ug_m2_an,
             layer1_share = as.vector(tapply(s$Hg_couche1_ug_m2 / s$Hg, s$cell, mean)[m$cell]))
}

# --- 4. CENTURY-Hg -----------------------------------------------------------------------
numbers <- c("C_active", "C_slow", "C_passive", "Hg_active", "Hg_slow", "Hg_passive", "C_leached", "Hg_leached", "Hg_air_soil")
one_run <- function(o) {
  sim <- do.call(simulate, o$options)
  a <- annual_table(sim)
  a$cell <- paste(a$lat, a$lon)
  out <- NULL
  for (p in names(periods)) {
    s <- a[a$year %in% periods[[p]], ]
    x <- rowsum(s[, numbers] * s$fraction, s$cell) / length(periods[[p]])
    out <- rbind(out, data.frame(run = o$name, cell = rownames(x), period = p, Hg_soil = rowSums(x[, 4:6]),
                                 C_soil = rowSums(x[, 1:3]), Hg_export = x$Hg_leached, Hg_air = x$Hg_air_soil, worst = sim$worst))
  }
  out
}
jobs <- list(list(name = "phi 0.081", options = list(leaching = 3)),
             list(name = "phi 0.2",   options = list(leaching = 3, phi = 0.2)),
             list(name = "leaching 1", options = list(leaching = 1)))
if (default_options$phi != 0.081) stop("phi has changed in century_hg.R")
res <- parallel::mclapply(jobs, one_run, mc.cores = 3)
if (any(!sapply(res, is.data.frame))) stop(res[!sapply(res, is.data.frame)][[1]])
res <- do.call(rbind, res)

# --- 5. One table per cell, with what could explain the gap --------------------------------
main <- units[order(-units$fraction), ]
main <- main[!duplicated(main$cell), ]
info <- data.frame(cell = soil$cell, fitted = soil$cell %in% fit_cells, clay = soil$argile, sand = soil$sable, texture = soil$classe_texture,
                   main_pft = main$pft[match(soil$cell, main$cell)], covered = as.vector(tapply(units$fraction, units$cell, sum)[soil$cell]),
                   T_air = as.vector(tapply(air_temp$T_corrigee_degC, paste(air_temp$maille_lat, air_temp$maille_lon), mean)[soil$cell]),
                   outflow_mm_yr = 12 * as.vector(tapply(climate$ruissellement_plus_drainage_mm, paste(climate$maille_lat, climate$maille_lon), mean)[soil$cell]))
all <- merge(merge(res, do.call(rbind, lapply(names(periods), orchidee))), info)
write.csv(format(all, digits = 6), paste0(test_dir, "all_cells_by_cell.csv"), row.names = FALSE)

# --- 6. Scores -----------------------------------------------------------------------------------
score <- function(x) data.frame(n = nrow(x), Hg_century = mean(x$Hg_soil) / 1000, Hg_orchidee = mean(x$orc_Hg_soil) / 1000,
  Hg_ratio_median = median(x$Hg_soil / x$orc_Hg_soil), factor2 = sum(abs(log2(x$Hg_soil / x$orc_Hg_soil)) < 1),
  Hg_rank_cor = cor(x$Hg_soil, x$orc_Hg_soil, method = "spearman"),
  C_century = mean(x$C_soil) / 1000, C_orchidee = mean(x$orc_C_soil) / 1000, C_ratio_median = median(x$C_soil / x$orc_C_soil),
  C_rank_cor = cor(x$C_soil, x$orc_C_soil, method = "spearman"),
  export_century = mean(x$Hg_export), export_orchidee = mean(x$orc_Hg_export), export_rank_cor = cor(x$Hg_export, x$orc_Hg_export, method = "spearman"))
groups <- split(all, list(ifelse(all$fitted, "used for the fit", "new cells"), all$run, all$period))
scores <- do.call(rbind, lapply(names(groups), function(g) cbind(group = g, score(groups[[g]]))))
write.csv(cbind(scores[1], signif(scores[-1], 4)), paste0(test_dir, "all_cells_scores.csv"), row.names = FALSE)
options(width = 230)
print(cbind(scores[1], signif(scores[-1], 3)))
cat("Largest C or Hg balance error of a step :", max(all$worst), "\n")
