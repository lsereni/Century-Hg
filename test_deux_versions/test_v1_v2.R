# =============================================================================
# From CENTURY-Hg version 2 to version 1, one hypothesis at a time
# -----------------------------------------------------------------------------
# The two models are loaded from their own files and are not changed. Some
# functions are replaced in memory only.
#
# Part A : version 2 is simplified step by step, towards version 1 (cumulative)
#   A0 version 2, default
#   A1 dissolved matter at equilibrium in each month (no dissolved stock)
#   A2 + no DOC from rain and throughfall
#   A3 + Hg deposition goes straight to the soil pools, without export
#   A4 + all the root litter stays in 0-18.6 cm (layers 1-7)
#   Then version 1, leaching 4 : one layer, one export share per cell
#   Alone : A0 without adsorption
# Part B : version 1 with an explicit dissolved stock (leaching 3 and 4)
#
# 53 grid cells of the eastern USA. Usage : Rscript test_v1_v2.R (about 5 minutes, 4 cores)
# =============================================================================
main <- "/mnt/project-files/century_hg/"            # <- change this on your computer
out  <- paste0(main, "test_deux_versions/")

# Read one line pattern of a program and replace it (stop if it is not found once)
swap <- function(code, pattern, new) {
  i <- grep(pattern, code, fixed = TRUE)
  if (length(i) != 1) stop("Line found ", length(i), " times : ", pattern)
  code[i] <- new
  code
}
load_model <- function(code) {
  e <- new.env(parent = globalenv())
  e$commandArgs <- function(...) "none"
  eval(parse(text = code), envir = e)
  e
}

# --- 1. Version 2 with switches -------------------------------------------------
code2 <- readLines(paste0(main, "v2/century_hg_v2.R"))
end <- grep("^# 4. SIMULATION", code2)[1] - 2
code2 <- code2[1:end]
code2 <- swap(code2, "  diss  <- decay(S$diss, to_diss, k_all)",
  "  diss  <- if (equilibrium) list(new = 0 * S$diss, lost = S$diss + to_diss) else decay(S$diss, to_diss, k_all)")
# Deposition without export : removed from the dissolved input, put in the flux that goes back to the soil pools
code2 <- swap(code2, "  to_diss[, 5:6] <- to_diss[, 5:6] + input$dissolved / 2",
  "  to_diss[, 5:6] <- to_diss[, 5:6] + (!direct_deposition) * input$dissolved / 2")
code2 <- swap(code2, "  decomposed <- part(k$diss)",
  "  decomposed <- part(k$diss); if (direct_deposition) decomposed[, 5:6] <- decomposed[, 5:6] + input$dissolved / 2")
code2 <- swap(code2, "  p$surface_share    <- spread(surface_layers)",
  "  p$surface_share    <- spread(surface_layers)
  if (shallow_roots) { p$root_share[row_layer > 7] <- 0; p$root_share <- p$root_share / as.vector(rowSums(by_layer(p$root_share)))[row_unit] }
  if (!adsorption) { Kd_Hg <- 0; Kd_doc <- function() 0 }")
v2 <- load_model(code2)

run_v2 <- function(equilibrium = FALSE, direct_deposition = FALSE, shallow_roots = FALSE, adsorption = TRUE, ...) {
  v2$equilibrium <- equilibrium
  v2$direct_deposition <- direct_deposition
  v2$shallow_roots <- shallow_roots
  v2$adsorption <- adsorption
  sim <- v2$simulate(...)
  a <- v2$annual_table(sim)
  t <- a[a$year %in% 1901:1920, ]
  x <- aggregate(t[, c("C_soil_0_18cm", "Hg_soil_0_18cm", "DOC_0_2m", "DOHg_0_2m", "DOHg_runoff", "DOHg_drainage", "DOC_runoff")], t["cell"], mean)
  names(x)[2:3] <- c("C", "Hg")
  x
}

# --- 2. Version 1 with an explicit dissolved stock ---------------------------------
code1 <- readLines(paste0(main, "century_hg.R"))
code1 <- code1[1:(grep("^# 4. SIMULATION", code1)[1] - 2)]
code1 <- swap(code1, "data_dir <- paste0(main_dir", "data_dir <- paste0(main_dir, \"donnees_orchidee_grille/\")")
code1 <- code1[-grep("^amplitude <-", code1)]
code1 <- swap(code1, "t_amplitude <- monthly_to_matrix(amplitude", "t_amplitude <- 0 * temperature   # not used by the ORCHIDEE setting")
v1  <- load_model(code1)

# Same program with 8 more stocks : dissolved matter, by source pool (columns 9 to 16)
codeD <- code1
codeD <- swap(codeD, "  list(dissolved = dissolved, transfer = transfer)",
  "  decay_rate <- matrix(labile, n_units, 8); decay_rate[, 6:7] <- stable
  list(dissolved = dissolved, transfer = transfer, k_diss = (decay_rate + as.vector(export)) / opt$steps_per_month)")
codeD <- swap(codeD, "      dissolved  <- d$lost[, j] * keep1[, p]",
  "      made       <- d$lost[, j] * keep1[, p]
      box        <- decay(S[, 8 + p], made, leach$k_diss[, p])
      S[, 8 + p] <- box$new
      dissolved  <- box$lost")
codeD <- swap(codeD, "      air1[, p]  <- d$lost[, j] - dissolved ", "      air1[, p]  <- d$lost[, j] - made")
codeD <- swap(codeD, "  S <- S + later", "  S[, 1:8] <- S[, 1:8] + later")
codeD <- swap(codeD, "    if (record) { out$C[, , i] <- C; out$Hg[, , i] <- Hg }",
  "    if (record) { out$C[, , i] <- C[, 1:8]; out$Hg[, , i] <- Hg[, 1:8]
      if (i == 1) out$diss <- matrix(0, length(months), 2); out$diss[i, ] <- c(sum(C[, 9:16] * units$fraction), sum(Hg[, 9:16] * units$fraction)) }")
# Spin-up with 16 stocks instead of 8
a <- grep("^spinup <- function", codeD); b <- grep("^# --- 3.12", codeD)
s <- codeD[a:b]
s <- gsub("matrix(0, n_units, 8)", "matrix(0, n_units, 16)", s, fixed = TRUE)
s <- gsub("c(n_units, 8, 8)", "c(n_units, 16, 16)", s, fixed = TRUE)
s <- gsub("for (p in 1:8)", "for (p in 1:16)", s, fixed = TRUE)
s <- gsub("diag(8)", "diag(16)", s, fixed = TRUE)
codeD[a:b] <- s
v1D <- load_model(codeD)

run_v1 <- function(model, ...) {
  sim <- model$simulate(...)
  keep <- model$month_year %in% 1901:1920
  u <- model$units
  mean_of <- function(x) tapply(rowSums(apply(x[, 5:7, keep], 1:2, mean)) * u$fraction, u$cell, sum)
  C <- mean_of(sim$C)
  data.frame(cell = names(C), C = as.vector(C), Hg = as.vector(mean_of(sim$Hg)),
             DOHg_runoff = as.vector(tapply(rowSums(apply(sim$Hg_leached[, , keep], 1:2, mean)) * 12 * u$fraction, u$cell, sum)),
             DOHg_0_2m = if (is.null(sim$diss)) 0 else mean(sim$diss[keep, 2]) / length(C))
}

# Replace the months of each year by their mean (each run has its own copy of the memory)
no_seasons <- function(e) {
  flat <- function(x) {
    year <- rep(1:(ncol(x) / 12), each = 12)
    (t(rowsum(t(x), year)) / 12)[, year]
  }
  for (x in c("temperature", "theta_surface", "theta_soil", "surface_out", "water_out", "water_0_4.5", "water_0_20"))
    e[[x]] <- flat(e[[x]])
  e$month_days[] <- 365 / 12
}

# Export share X = q / (q + k) and residence time 1 / (q + k) of the dissolved matter in version 1
share_table <- function() {
  e <- v1
  first <- which(e$month_year %in% 1901:1920)
  f <- pmin(exp(0.69 * (e$temperature[, first] - 30) / 10), 1)
  days <- matrix(e$month_days[first], nrow(f), length(first), byrow = TRUE)
  q <- list("leaching 3" = e$default_options$phi * e$water_out[, first] / e$water_0_20[, first],
            "leaching 4" = e$beta_cell * e$surface_out[, first] / e$water_0_4.5[, first])
  tau <- c("1.3 days" = e$tau_doc_labile, "60.4 days" = e$tau_doc_stable)
  month <- e$month_number[first]
  do.call(rbind, lapply(names(q), function(v) do.call(rbind, lapply(names(tau), function(t) {
    k <- f * days / tau[[t]]
    X <- q[[v]] / (q[[v]] + k); R <- days / (q[[v]] + k)
    data.frame(version = v, dissolved_pool = t, X_median = median(X), X_January = median(X[, month == 1]),
               X_July = median(X[, month == 7]), residence_days_median = median(R),
               residence_days_January = median(R[, month == 1]), residence_days_July = median(R[, month == 7]))
  }))))
}
shares <- share_table()
shares[-(1:2)] <- signif(shares[-(1:2)], 3)
write.csv(shares, paste0(out, "export_share_version1.csv"), row.names = FALSE)
print(shares, width = 200)

# --- 3. Runs ----------------------------------------------------------------------------
runs <- list(
  "A0 version 2, default"                    = function() run_v2(),
  "A1 dissolved matter at equilibrium"       = function() run_v2(TRUE),
  "A2 + no DOC from rain"                    = function() run_v2(TRUE, dissolved_input = FALSE),
  "A3 + Hg deposition straight to the soil"  = function() run_v2(TRUE, TRUE, dissolved_input = FALSE),
  "A4 + all root litter in 0-18.6 cm"        = function() run_v2(TRUE, TRUE, TRUE, dissolved_input = FALSE),
  "Version 1, leaching 4"                    = function() run_v1(v1, leaching = 4),
  "Version 1, leaching 4, dissolved stock"   = function() run_v1(v1D, leaching = 4),
  "Version 1, leaching 3"                    = function() run_v1(v1, leaching = 3),
  "Version 1, leaching 3, dissolved stock"   = function() run_v1(v1D, leaching = 3),
  "Version 2 without adsorption"             = function() run_v2(adsorption = FALSE),
  # One change alone in version 2, to see if the order of A1-A4 matters
  "Alone : no DOC from rain"                 = function() run_v2(dissolved_input = FALSE),
  "Alone : Hg deposition straight to the soil" = function() run_v2(direct_deposition = TRUE),
  "Alone : all root litter in 0-18.6 cm"     = function() run_v2(shallow_roots = TRUE),
  # Same months all year (annual means of temperature and water) : then the dissolved stock should not matter
  "Version 1, leaching 4, no seasons"        = function() { no_seasons(v1);  run_v1(v1,  leaching = 4) },
  "Version 1, leaching 4, dissolved stock, no seasons" = function() { no_seasons(v1D); run_v1(v1D, leaching = 4) })
res <- parallel::mclapply(names(runs), function(n) cbind(run = n, runs[[n]]()), mc.cores = 4, mc.preschedule = FALSE)
bad <- !sapply(res, is.data.frame)
if (any(bad)) stop(paste(names(runs)[bad], unlist(res[bad]), collapse = "\n"))

ref <- v2$reference
ref <- ref[ref$annee %in% 1901:1920, ]
ref$cell <- paste(ref$maille_lat, ref$maille_lon)
ref$C  <- rowSums(ref[grep("^C_(actif|lent|passif)", names(ref))])
ref$Hg <- rowSums(ref[grep("^Hg_(actif|lent|passif)", names(ref))])
ref <- aggregate(ref[c("C", "Hg")], ref["cell"], mean)

all_columns <- Reduce(union, lapply(res, names))
by_cell <- do.call(rbind, lapply(res, function(x) { x[setdiff(all_columns, names(x))] <- NA; x[all_columns] }))
write.csv(by_cell, paste0(out, "results_by_cell.csv"), row.names = FALSE)
score <- do.call(rbind, lapply(res, function(x) {
  r <- ref[match(x$cell, ref$cell), ]
  data.frame(run = x$run[1], cells = nrow(x), Hg_mg_m2 = mean(x$Hg) / 1000, Hg_median_ratio = median(x$Hg / r$Hg),
             C_kg_m2 = mean(x$C) / 1000, C_median_ratio = median(x$C / r$C),
             Hg_export_ug_m2_yr = mean(x$DOHg_runoff + if (is.null(x$DOHg_drainage)) 0 else x$DOHg_drainage),
             DOHg_ug_m2 = mean(x$DOHg_0_2m), DOC_g_m2 = if (is.null(x$DOC_0_2m)) NA else mean(x$DOC_0_2m))
}))
score[-1] <- signif(score[-1], 4)
write.csv(score, paste0(out, "results_mean.csv"), row.names = FALSE)
cat("ORCHIDEE-Hg, 1901-1920 : Hg", mean(ref$Hg) / 1000, "mg m-2, C", mean(ref$C) / 1000, "kg m-2\n")
print(score, width = 200)
