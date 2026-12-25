# =============================================================================
# Versions 1 and 2 of CENTURY-Hg with the CENTURY water instead of the ORCHIDEE-Hg water
# -----------------------------------------------------------------------------
# century_hg.R and v2/century_hg_v2.R are read, not changed : the water matrices are replaced in memory.
# 53 grid cells of the eastern USA. Same litter, Hg deposition and temperature in all the runs.
# Leaching 4 of version 1 is not tested : its beta comes from ORCHIDEE-Hg profiles, so it cannot run alone.
# Leaching 3 can run, but its phi was fitted on ORCHIDEE-Hg with the ORCHIDEE-Hg water.
# Usage : Rscript test_coupling.R (about 3 minutes, 4 cores)
# =============================================================================
main <- "/mnt/project-files/century_hg/"            # <- change this on your computer

load_model <- function(file, changes = list()) {
  code <- readLines(paste0(main, file))
  for (x in changes) {
    i <- grep(x[1], code)
    if (length(i) != 1) stop("Line found ", length(i), " times : ", x[1])
    code[i] <- x[2]
  }
  e <- new.env(parent = globalenv())
  e$commandArgs <- function(...) "none"
  eval(parse(text = code), envir = e)
  e
}
water_model <- load_model("water/century_water.R")
site <- water_model$read_us_cells()
# Version 1 reads the 53 cells, with the temperature range extracted for them
v1 <- load_model("century_hg.R", list(c("^data_dir <-", "data_dir <- paste0(main_dir, \"donnees_orchidee_grille/\")"),
  c("^amplitude <-", "amplitude <- read.csv(paste0(main_dir, \"water/data/temperature_range_by_cell.csv\"))")))
v2 <- load_model("v2/century_hg_v2.R")

# --- 1. Put a water budget in a model ------------------------------------------------------------------
# what : "all", "layers" (water content only) or "fluxes" (runoff and drainage only)
put_water <- function(e, w, what = "all", percolation = FALSE) {
  rows   <- match(e$units$cell, site$cells)
  layers <- lapply(water_model$to_orchidee_layers(w), function(x) x[rows, ])
  if (e$n_months != ncol(w$runoff) || anyNA(rows)) stop("Cells or months do not match")
  if (what %in% c("all", "layers")) {
    e$water <- layers
    if (identical(e, v1)) {                              # same formulas as section 1 of century_hg.R
      e$water <- layers[1:8]
      e$theta_surface <- Reduce(`+`, layers[1:4]) / sum(e$layer_mm[1:4])
      e$theta_soil    <- Reduce(`+`, layers[1:7]) / e$depth7
      e$water_0_20 <- Reduce(`+`, layers[1:7]) + layers[[8]] * (200 - e$depth7) / e$layer_mm[8]
      e$water_0_30 <- Reduce(`+`, layers[1:7]) + layers[[8]] * (300 - e$depth7) / e$layer_mm[8]
      e$water_0_4.5 <- Reduce(`+`, layers[1:5])
      e$wilting_point  <- w$wilting[rows, 1]             # used by the CENTURY climate function
      e$field_capacity <- w$field[rows, 1]
    }
  }
  if (what %in% c("all", "fluxes")) {
    e$water_out <- if (percolation) w$percolation_30cm[rows, ] else (w$runoff + w$drainage)[rows, ]
    if (identical(e, v1)) e$surface_out <- w$runoff[rows, ]
    if (identical(e, v2)) { e$runoff <- w$runoff[rows, ]; e$drainage <- w$drainage[rows, ] }
  }
}

# --- 2. Runs -------------------------------------------------------------------------------------------
gl  <- water_model$century_water(site)
orc <- water_model$century_water(site, soil = "orchidee")
jobs <- list()
add <- function(...) jobs[[length(jobs) + 1]] <<- list(...)
for (x in list(list("ORCHIDEE setting, leaching 1", list(leaching = 1)), list("ORCHIDEE setting, leaching 3", list(leaching = 3)),
               list("CENTURY setting, leaching 2", list(setting = "CENTURY", leaching = 2)))) {
  add(model = "Version 1", run = x[[1]], options = x[[2]], water = "ORCHIDEE-Hg")
  add(model = "Version 1", run = x[[1]], options = x[[2]], water = "CENTURY", w = gl)
  add(model = "Version 1", run = x[[1]], options = x[[2]], water = "CENTURY, ORCHIDEE field capacity", w = orc)
}
add(model = "Version 1", run = "CENTURY setting, leaching 2", options = list(setting = "CENTURY", leaching = 2),
    water = "CENTURY, leaching with the water that leaves 0-30 cm", w = gl, percolation = TRUE)
add(model = "Version 2", run = "default", options = list(), water = "ORCHIDEE-Hg")
add(model = "Version 2", run = "default", options = list(), water = "CENTURY", w = gl)
add(model = "Version 2", run = "default", options = list(), water = "CENTURY, ORCHIDEE field capacity", w = orc)
add(model = "Version 2", run = "default", options = list(), water = "CENTURY, water of the layers only", w = gl, what = "layers")
add(model = "Version 2", run = "default", options = list(), water = "CENTURY, runoff and drainage only", w = gl, what = "fluxes")

r <- v2$reference
r$cell <- paste(r$maille_lat, r$maille_lon)
r <- r[r$annee %in% 2010:2019, ]
mean_cell <- function(x) as.vector(tapply(x, r$cell, mean)[site$cells])
orc_Hg <- mean_cell(rowSums(r[, grep("^Hg_(actif|lent|passif)", names(r))]))
orc_C  <- mean_cell(rowSums(r[, grep("^C_", names(r))]))

one_job <- function(job) {
  e <- if (job$model == "Version 1") v1 else v2
  if (!is.null(job[["w"]])) put_water(e, job[["w"]], if (is.null(job$what)) "all" else job$what, isTRUE(job$percolation))
  sim <- do.call(e$simulate, job$options)
  a <- e$annual_table(sim)
  if (job$model == "Version 1") {
    a <- a[a$year %in% 2010:2019, ]
    s <- rowsum(cbind(C = a$C_active + a$C_slow + a$C_passive, Hg = a$Hg_active + a$Hg_slow + a$Hg_passive) * a$fraction,
                paste(a$lat, a$lon))[site$cells, ] / 10
  } else {
    a <- a[a$year %in% 2010:2019, ]
    s <- rowsum(cbind(C = a$C_soil_0_18cm, Hg = a$Hg_soil_0_18cm), a$cell)[site$cells, ] / 10
  }
  data.frame(model = job$model, run = job$run, water = job$water, cell = site$cells, C = s[, "C"], Hg = s[, "Hg"], worst = sim$worst)
}
results <- parallel::mclapply(jobs, one_job, mc.cores = 4, mc.preschedule = FALSE)
bad <- !sapply(results, is.data.frame)
if (any(bad)) stop(results[bad][[1]])

# --- 3. Table -------------------------------------------------------------------------------------------
table <- do.call(rbind, lapply(results, function(x) {
  same <- results[[which(sapply(results, function(y) y$model[1] == x$model[1] && y$run[1] == x$run[1] && y$water[1] == "ORCHIDEE-Hg"))]]
  data.frame(x[1, c("model", "run", "water")], C_kg_m2 = mean(x$C) / 1000, Hg_mg_m2 = mean(x$Hg) / 1000,
             C_change_pct = 100 * (mean(x$C) / mean(same$C) - 1), Hg_change_pct = 100 * (mean(x$Hg) / mean(same$Hg) - 1),
             Hg_ratio_to_orchidee = median(x$Hg / orc_Hg), Hg_within_25pct = sum(abs(x$Hg / orc_Hg - 1) <= 0.25),
             Hg_rank_cor = cor(x$Hg, orc_Hg, method = "spearman"), worst_balance = x$worst[1])
}))
table[-(1:3)] <- lapply(table[-(1:3)], signif, 3)
write.csv(table, paste0(main, "water/results/coupling.csv"), row.names = FALSE)
write.csv(do.call(rbind, results), paste0(main, "water/results/coupling_by_cell.csv"), row.names = FALSE)
cat("ORCHIDEE-Hg : C", mean(orc_C) / 1000, "kg m-2, Hg", mean(orc_Hg) / 1000, "mg m-2\n")
options(width = 220)
print(table[, -1], row.names = FALSE)
