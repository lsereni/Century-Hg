# =============================================================================
# Small steady-state model of ORCHIDEE-Hg soil Hg, 11 layers, 13 grid cells
# -----------------------------------------------------------------------------
# It repeats the Hg equations of stomate_Hg.f90 with the mean conditions of
# 1901-1920, then changes one equation at a time. It is an approximation :
# steady state, no bioturbation, no adsorption (0.7 % of dissolved Hg in ORCHIDEE-Hg).
# The surface runoff is deduced, cell by cell, from the missing Hg of the ORCHIDEE-Hg
# budget (column runoff_implied_mm_yr). It agrees with the published surface runoff of
# the forest soil (runoff_forest, found later) : correlation 0.98 on the 13 cells.
#
# Input : orchidee_hg_layers_1901_1920.csv          Usage : Rscript test_11_layers.R
# =============================================================================
test_dir <- "/mnt/project-files/century_hg/test_ecart_hg/"     # <- change this on your computer
x <- read.csv(paste0(test_dir, "orchidee_hg_layers_1901_1920.csv"))

# --- Parameters (run.def and Fortran of ORCHIDEE-Hg) -----------------------------
kept <- 1 - 0.04 * (1 - 0.55)        # -, share of Hg not emitted at each step (fd_min, CUE)
k_slow <- 1 / 5.48                   # yr-1
k_passive <- 1 / 241                 # yr-1
k_labile <- 365 / 1.3                # yr-1, dissolved matter from litter and active pool
k_stable <- 365 / 60.4               # yr-1, dissolved matter from slow and passive pools
slow_to_passive <- 0.07              # -
litter_to_slow <- 0.25               # -, share of litter Hg that goes to the slow pool; approximation
top_layers <- 1:5                    # layers drained by surface runoff (0-4.5 cm)

# --- One cell : 6 pools (3 solid, 3 dissolved) x 11 layers, solved at steady state ----
# law    : "code" = Fortran, with the factor (water of the layer / water of the 5 layers)
#          "paper" = equation 47 of Lauerwald et al. 2017, without this factor
# reduce : runoff reduction factor of equation 47
# mixing : dissolved Hg follows the vertical profile of DOC, as equation 4 of the preprint
solve_cell <- function(d, law = "code", reduce = 1, mixing = FALSE) {
  n <- 6 * 11
  M <- matrix(0, n, n); b <- rep(0, n)
  W5 <- sum(d$water_mm[top_layers])
  to_passive <- 0.004 / (0.15 + 0.68 * d$clay[1])
  kd <- c(k_labile, k_stable, k_stable) * d$f_temperature[1]
  for (l in 1:11) {
    i <- 6 * (l - 1)                 # solid : i+1 active, i+2 slow, i+3 passive ; dissolved : i+4 to i+6
    export <- 0                      # yr-1
    if (l %in% top_layers) export <- reduce * d$runoff_implied_mm_yr[1] / W5 * (if (law == "code") d$water_mm[l] / W5 else 1)
    k <- c(d$k_active_yr[1], k_slow, k_passive) * d$f_climate[l]
    for (p in 1:3) {
      M[i + p, i + p]         <- -k[p]
      M[i + 3 + p, i + p]     <- k[p] * kept
      M[i + 3 + p, i + 3 + p] <- -(kd[p] + export)
    }
    M[i + 2, i + 4] <- kd[1] * kept * (1 - to_passive)      # from active  : slow, passive
    M[i + 3, i + 4] <- kd[1] * kept * to_passive
    M[i + 1, i + 5] <- kd[2] * kept * (1 - slow_to_passive) # from slow    : active, passive
    M[i + 3, i + 5] <- kd[2] * kept * slow_to_passive
    M[i + 1, i + 6] <- kd[3] * kept                         # from passive : active
    litter <- d$Hg_litter_in_ug_m2_yr[l] * kd[1] / (kd[1] + export) * kept
    b[i + 1] <- litter * (1 - litter_to_slow)
    b[i + 2] <- litter * litter_to_slow
    if (l == 1) b[i + 4:5] <- d$Hg_deposition_ug_m2_yr[1] / 2   # deposition enters layer 1
  }
  if (mixing) {                      # fast exchange that keeps the profile of DOC
    share <- d$DOC_free_gC_m2 / sum(d$DOC_free_gC_m2)
    for (q in 4:6) {
      rows <- 6 * (0:10) + q
      M[rows, rows] <- M[rows, rows] + 2000 * (matrix(share, 11, 11) - diag(11))
    }
  }
  s <- matrix(solve(M, -b), 6, 11)
  # check : inputs = emissions + export
  emitted <- (1 - kept) * (sum(c(d$k_active_yr[1], k_slow, k_passive) * s[1:3, ] * rep(d$f_climate, each = 3)) + sum(kd * s[4:6, ]))
  rate <- if (law == "code") d$water_mm / W5 else rep(1, 11)
  rate[-top_layers] <- 0
  rate <- rate * reduce * d$runoff_implied_mm_yr[1] / W5
  litter_in <- d$Hg_litter_in_ug_m2_yr
  direct <- litter_in * rate / (kd[1] + rate)               # litter Hg exported while dissolved
  emitted <- emitted + (1 - kept) * sum(litter_in - direct)
  export  <- sum(rate * colSums(s[4:6, ])) + sum(direct)
  inputs  <- sum(litter_in) + d$Hg_deposition_ug_m2_yr[1]
  if (abs(inputs - emitted - export) > 1e-6 * inputs) stop("Hg balance not closed")
  c(stock = sum(s[1:3, 1:7]) / 1000, layer1 = 100 * sum(s[1:3, 1]) / sum(s[1:3, ]), export = export)
}

# --- Tests, mean of the 13 cells -----------------------------------------------------
cells <- split(x, paste(x$lat, x$lon))
run <- function(...) rowMeans(sapply(cells, solve_cell, ...))
seven <- x$layer <= 7
solid <- x$Hg_active + x$Hg_slow + x$Hg_passive
out <- rbind(
  "ORCHIDEE-Hg output"                           = c(sum(solid[seven]) / 13000, 100 * mean(tapply(1:nrow(x), paste(x$lat, x$lon), function(i) solid[i][1] / sum(solid[i]))), NA),
  "small model, equations of the code"           = run(),
  "without runoff export"                        = run(reduce = 0),
  "runoff as eq. 47, reduction 1"                = run(law = "paper"),
  "runoff as eq. 47, reduction 0.2"              = run(law = "paper", reduce = 0.2),
  "dissolved Hg moved with DOC"                  = run(mixing = TRUE),
  "both corrections, reduction 1"                = run(law = "paper", mixing = TRUE),
  "both corrections, reduction 0.2"              = run(law = "paper", reduce = 0.2, mixing = TRUE))
colnames(out) <- c("Hg_0_18.6cm_mg_m2", "layer1_share_pct", "Hg_export_ug_m2_yr")
print(round(out, 2))
write.csv(data.frame(test = rownames(out), signif(out, 4)), paste0(test_dir, "results_11_layers.csv"), row.names = FALSE)
