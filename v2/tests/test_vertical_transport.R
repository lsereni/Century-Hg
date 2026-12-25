# =============================================================================
# Test : did water carry DOC from layer to layer in the published ORCHIDEE-Hg run ?
# -----------------------------------------------------------------------------
# hydrol.f90 computes the water flux between layers only if CHECK_CWRR = TRUE. The run files say FALSE.
# This script looks for the trace of the transport in the published outputs. It runs version 2 three times :
#   "none"        no transport (version 2 as it is)
#   "DOC"         DOC moves down with the water
#   "DOC and Hg"  DOC and dissolved Hg move down with the water
# and compares the layers with ORCHIDEE-Hg. century_hg_v2.R is read, not changed.
#
# HYPOTHESIS : the water flux between layers is not published. We use the drainage at the bottom of the
# soil for every layer. It is a low value in the deep layers, which also feed the roots below them.
# Reduction factor of the transport : 0.2 (Fortran flux_red_sro; the Fortran uses more in "poor soils").
#
# Usage : Rscript test_vertical_transport.R
# =============================================================================
main_dir <- "/mnt/project-files/century_hg/"         # <- change this on your computer
commandArgs <- function(...) "none"                  # functions only, no simulation
source(paste0(main_dir, "v2/century_hg_v2.R"))
rm(commandArgs)
test_dir <- paste0(main_dir, "v2/tests/")

flux_reduction <- 0.2
transport <- "none"
receive   <- TRUE      # FALSE : what leaves a layer is not given to the next one (used by the spin-up)
month_now <- 1

# The month is noted when run_months() asks for the export rates
export_rates_v2 <- export_rates
export_rates <- function(opt, m) { month_now <<- m; export_rates_v2(opt, m) }

# Same as one_step() of version 2, with one more loss (to the layer below) and one more gain
one_step_v2 <- one_step
one_step <- function(S, input, k, keep, lignin_above, lignin_below, surface_share) {
  is_C <- keep$soil == CUE
  if (transport == "none" || (transport == "DOC" && !is_C)) return(one_step_v2(S, input, k, keep, lignin_above, lignin_below, surface_share))
  # Share of the dissolved matter carried away in one step : 0.2 x water flux / water of the layer
  free <- if (is_C) prepared$free_C else prepared$free_Hg
  W    <- sapply(1:n_layers, function(l) water[[l]][, month_now])                # mm
  down <- flux_reduction * drainage[, month_now] / W
  down[, n_layers] <- 0                                                         # the last layer has the drainage
  down <- as.vector(down) * free

  total <- function(S) rowSums(S$above) + rowSums(by_layer(rowSums(S$below) + rowSums(S$soil) + rowSums(S$diss)))
  start <- total(S) + rowSums(input$above) + rowSums(by_layer(rowSums(input$below) + input$dissolved))
  above <- decay(S$above, input$above, k$above)
  below <- decay(S$below, input$below, k$below)
  solid <- decay(S$soil, 0, k$soil)
  from_above <- (above$lost * keep$above)[row_unit, ] * surface_share
  from_below <- below$lost * keep$below
  to_diss <- cbind(from_above[, 2], from_below[, 2], from_above[, 1], from_below[, 1], solid$lost * keep$soil)
  to_diss[, 5:6] <- to_diss[, 5:6] + input$dissolved / 2
  k_all <- k$diss + k$runoff + k$drainage + down
  new_diss <- lost <- to_diss * 0
  arriving <- matrix(0, n_units, 7)
  for (l in 1:n_layers) {                                                       # from the surface to the bottom
    here <- row_layer == l
    if (receive) to_diss[here, ] <- to_diss[here, ] + arriving
    d <- decay(S$diss[here, ], to_diss[here, ], k_all[here, ])
    new_diss[here, ] <- d$new
    lost[here, ] <- d$lost
    arriving <- d$lost * down[here] / pmax(k_all[here, ], 1e-300)
  }
  part <- function(k_one) ifelse(k_all > 0, lost * k_one / k_all, 0)
  decomposed <- part(k$diss)
  back <- decomposed * keep$soil
  f_ap <- active_to_passive[row_unit]
  Ls_above <- lignin_above[row_unit]
  active  <- back[, 1] + back[, 2] + back[, 3] * (1 - Ls_above) + back[, 4] * (1 - lignin_below) +
             back[, 6] * (1 - slow_to_passive) + back[, 7]
  slow    <- back[, 3] * Ls_above + back[, 4] * lignin_below + back[, 5] * (1 - f_ap)
  passive <- back[, 5] * f_ap + back[, 6] * slow_to_passive
  new <- list(above = above$new, below = below$new, soil = solid$new + cbind(active, slow, passive), diss = new_diss)
  flux <- list(
    air_litter = rowSums(above$lost * (1 - keep$above)) + rowSums(by_layer(rowSums(below$lost * (1 - keep$below)))),
    air_soil   = rowSums(by_layer((rowSums(solid$lost) + rowSums(decomposed)) * (1 - keep$soil))),
    runoff     = rowSums(by_layer(rowSums(part(k$runoff)))),
    drainage   = rowSums(by_layer(rowSums(part(k$drainage)))) + (!receive) * rowSums(by_layer(rowSums(part(down)))))
  error <- max(abs(total(new) + Reduce(`+`, flux) - start) / pmax(start, 1e-6))
  if (error > max_imbalance) stop("Mass balance error : ", error)
  list(S = new, flux = flux, error = error)
}

# Equilibrium. Matter only goes down, so each pass gives the exact equilibrium of one more layer.
simulate_transport <- function(case) {
  transport <<- case
  prepared <<- p <- prepare(default_options)
  months <- which(month_year %in% spinup_years)
  receive <<- FALSE
  start <- spinup(p)                                       # each layer alone, losses included
  receive <<- TRUE
  if (case != "none") {
    # A of each layer, as in spinup()
    receive <<- FALSE
    zero <- empty_stocks()
    A <- list(C = array(0, c(10, 10, n_rows)), Hg = array(0, c(10, 10, n_rows)))
    for (j in 1:10) {
      s <- zero
      if (j <= 3) s$soil[, j] <- 1 else s$diss[, j - 3] <- 1
      r <- run_months(p, s, s, months, with_inputs = FALSE)
      for (x in c("C", "Hg")) A[[x]][, j, ] <- t(cbind(r[[x]]$soil, r[[x]]$diss))
    }
    receive <<- TRUE
    inverse <- lapply(A, function(a) lapply(1:n_rows, function(i) solve(diag(10) - a[, , i])))
    for (pass in 1:(n_layers + 1)) {
      r <- run_months(p, start$C, start$Hg, months)
      change <- 0
      for (x in c("C", "Hg")) {
        old <- cbind(start[[x]]$soil, start[[x]]$diss)
        gap <- cbind(r[[x]]$soil, r[[x]]$diss) - old        # zero at equilibrium
        correction <- t(sapply(1:n_rows, function(i) inverse[[x]][[i]] %*% gap[i, ]))
        start[[x]]$soil <- start[[x]]$soil + correction[, 1:3]
        start[[x]]$diss <- start[[x]]$diss + correction[, 4:10]
        change <- max(change, abs(correction) / max(old))
      }
    }
    if (change > 1e-8) stop("Spin-up is not at equilibrium : ", change)
  }
  r <- run_months(p, start$C, start$Hg, 1:n_months, record = TRUE)
  list(p = p, start = start, end = r, out = r$out, worst = r$worst)
}

cases <- c("none", "DOC", "DOC and Hg")
results <- parallel::mclapply(cases, function(case) {
  sim <- simulate_transport(case)
  list(table = cbind(run = case, profile_table(sim)), worst = sim$worst)
}, mc.cores = 3)
if (!all(sapply(results, is.list))) stop(results[!sapply(results, is.list)][[1]])
cat("Largest C or Hg balance error of a step :", max(sapply(results, `[[`, "worst")), "\n")
model <- do.call(rbind, lapply(results, `[[`, "table"))
profiles$cell <- paste(profiles$lat, profiles$lon)
both <- merge(model, profiles, by = c("cell", "period", "layer"), suffixes = c("", "_orc"))
both <- both[both$period == "2010-2019", ]
soil_sum <- function(x, element, end) rowSums(x[paste0(element, c("_active", "_slow", "_passive"), end)])
both$soil_C      <- soil_sum(both, "C", "") ;  both$soil_C_orc  <- soil_sum(both, "C", "_orc")
both$soil_Hg     <- soil_sum(both, "Hg", "") ; both$soil_Hg_orc <- soil_sum(both, "Hg", "_orc")

# Median over the 53 cells of the ratio CENTURY-Hg version 2 / ORCHIDEE-Hg, by layer
table <- do.call(rbind, lapply(cases, function(case) do.call(rbind, lapply(1:n_layers, function(l) {
  x <- both[both$run == case & both$layer == l, ]
  ratio <- function(name) signif(median(x[[name]] / x[[paste0(name, "_orc")]]), 3)
  data.frame(run = case, layer = l, free_DOC = ratio("DOC_free"), DOHg = ratio("DOHg"), soil_C = ratio("soil_C"), soil_Hg = ratio("soil_Hg"),
             free_DOC_within_25pct = sum(abs(x$DOC_free / x$DOC_free_orc - 1) <= 0.25))
}))))
write.csv(table, paste0(test_dir, "vertical_transport_by_layer.csv"), row.names = FALSE)
print(table, row.names = FALSE)
upper <- both[both$layer <= 7, ]
cat("Mean stocks 0-18.6 cm, 2010-2019 (ORCHIDEE-Hg : Hg", signif(sum(upper$soil_Hg_orc) / 3 / 53 / 1000, 3), "mg m-2, C", signif(sum(upper$soil_C_orc) / 3 / 53 / 1000, 3), "kg m-2)\n")
print(aggregate(cbind(Hg_mg_m2 = soil_Hg / 53000, C_kg_m2 = soil_C / 53000) ~ run, upper, sum), row.names = FALSE)
