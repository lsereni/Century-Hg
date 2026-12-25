# =============================================================================
# Figure of the tests of test_hg_gap.R (base R only)
# (a) what remains in the soil when leaching increases, for C and for Hg
# (b) soil Hg of each grid cell, CENTURY-Hg against ORCHIDEE-Hg, 2010-2019
# =============================================================================
main_dir <- "/mnt/project-files/century_hg/"       # <- change this on your computer
test_dir <- paste0(main_dir, "test_ecart_hg/")
results  <- read.csv(paste0(test_dir, "results_by_cell.csv"), strip.white = TRUE)
r        <- read.csv(paste0(main_dir, "donnees_orchidee/reference_stocks_0_18cm_par_maille.csv"))

# ORCHIDEE-Hg stock, 0-18.6 cm, mg per m2
r <- r[r$annee %in% 2010:2019, ]
hg <- (r$Hg_actif_ug_m2_0_18.6cm + r$Hg_lent_ug_m2_0_18.6cm + r$Hg_passif_ug_m2_0_18.6cm) / 1000
ref <- tapply(hg, paste(r$maille_lat, r$maille_lon), mean)

now <- results[results$first_year == 2010, ]
now$phi <- round(now$phi, 4)
stock <- function(test, column) {                  # mean of the 13 cells, one value per phi
  x <- now[now$test == test, ]
  tapply(x[[column]], x$phi, mean)
}
remaining <- function(x) 100 * x / x[1]            # % of the stock without leaching

png(paste0(test_dir, "fig_hg_gap.png"), width = 7.2, height = 3.5, units = "in", res = 400, pointsize = 9)
par(mfrow = c(1, 2), mar = c(4, 4, 2.6, 0.8), mgp = c(2.4, 0.6, 0), tcl = -0.25, las = 1, bty = "l")
blue <- "#0072B2"; orange <- "#C04A00"; grey <- "#6B6B6B"

# --- (a) -----------------------------------------------------------------------
C  <- remaining(stock("A", "C_soil"))
Hg <- remaining(stock("A", "Hg_soil"))
Hg_like_C <- remaining(stock("B", "Hg_soil"))
phi <- as.numeric(names(C))
i <- phi > 0                                       # phi = 0 cannot be drawn on a log axis
plot(phi[i], C[i], log = "x", type = "o", pch = 16, col = grey, lwd = 2, ylim = c(0, 108), xlim = c(0.009, 1.1), xaxt = "n",
     xlab = expression("Share of outflow carrying dissolved matter, " * phi), ylab = "Soil stock (% of stock without leaching)")
axis(1, at = c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1), labels = c("0.01", "0.02", "0.05", "0.1", "0.2", "0.5", "1"))
lines(phi[i], Hg[i], type = "o", pch = 15, col = orange, lwd = 2.5)
lines(phi[i], Hg_like_C[i], type = "o", pch = 1, col = orange, lwd = 1.5, lty = 2)
text(0.011, 53, "Hg", col = orange, adj = 0)
text(0.17, 73, "C", col = "black", adj = 1)
text(1.1, 103, "Hg, if lost to the air like C (test)", col = orange, adj = 1)
title("a  Leaching removes far more Hg than C", adj = 0, font.main = 2, cex.main = 1)

# --- (b) -----------------------------------------------------------------------
fitted <- unique(now$phi[now$test == "D"])
draw <- function(test, value, pch, col) {
  x <- now[now$test == test & (is.na(value) | now$phi == value), ]
  points(ref[x$cell], x$Hg_soil / 1000, pch = pch, col = col, lwd = 1.3)
}
plot(1, type = "n", log = "xy", xlim = c(2.5, 50), ylim = c(0.35, 60), xaxt = "n", yaxt = "n",
     xlab = expression("ORCHIDEE-Hg soil Hg (mg " * m^-2 * ")"), ylab = expression("CENTURY-Hg soil Hg (mg " * m^-2 * ")"))
at <- c(0.5, 1, 2, 5, 10, 20, 50)
axis(1, at = at, labels = as.character(at)); axis(2, at = at, labels = as.character(at))
abline(0, 1, col = grey); abline(log10(2), 1, col = grey, lty = 3); abline(-log10(2), 1, col = grey, lty = 3)
draw("leaching 1", NA, 2, grey); draw("A", 0.2, 1, blue); draw("D", fitted, 16, orange)
legend("bottomright", bty = "n", cex = 0.85, pch = c(2, 1, 16, NA, NA), lty = c(NA, NA, NA, 1, 3), col = c(grey, blue, orange, grey, grey),
       legend = c("Leaching 1 (Parton 1993)", expression("Leaching 3, " * phi * " = 0.2"),
                  bquote("Leaching 3, " * phi == .(round(fitted, 3))), "1:1", "factor 2"))
title("b  Soil Hg of the 13 grid cells", adj = 0, font.main = 2, cex.main = 1)
invisible(dev.off())
print(round(rbind(C, Hg, Hg_like_C), 1)); print(range(ref))
