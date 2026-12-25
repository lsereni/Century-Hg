# =============================================================================
# Figure : soil Hg of CENTURY-Hg against ORCHIDEE-Hg, two ways to export dissolved Hg
# Input  : surface_runoff_by_cell.csv (test_surface_runoff.R), and two tables of
#          ../donnees_orchidee_grille/          Usage : Rscript figure_all_cells.R
# =============================================================================
test_dir <- "/mnt/project-files/century_hg/test_ecart_hg/"     # <- change this on your computer
grid_dir <- "/mnt/project-files/century_hg/donnees_orchidee_grille/"
d <- read.csv(paste0(test_dir, "surface_runoff_by_cell.csv"))
text <- sapply(d, is.character)
d[text] <- lapply(d[text], trimws)
d$fitted <- as.logical(d$fitted)

# --- Hg export of ORCHIDEE-Hg : budget against the law of the code, 1901-1920 -------------------
y <- 1901:1920
s <- read.csv(paste0(grid_dir, "ruissellement_surface_et_dohg_annuel.csv")); s <- s[s$annee %in% y, ]
w <- read.csv(paste0(grid_dir, "climat_mensuel_par_maille.csv"));            w <- w[w$annee %in% y, ]
mean_by_cell <- function(x, cols) sapply(cols, function(n) tapply(x[[n]], paste(x$maille_lat, x$maille_lon), mean))
DOHg  <- mean_by_cell(s, sprintf("DOHg_couche%02d_ug_m2", 1:5))
water <- mean_by_cell(w, sprintf("eau_couche%02d_kg_m2", 1:5))[rownames(DOHg), ]
runoff <- mean_by_cell(s, "ruissellement_surface_foret_mm_an")[rownames(DOHg), 1]
law <- runoff / rowSums(water) * rowSums(DOHg * water) / rowSums(water)          # ug m-2 yr-1

# --- Drawing ------------------------------------------------------------------------------------
colour <- c("4" = "#B5651D", "6" = "#1F6F8B")          # needleleaf, broadleaf
shape  <- c("4" = 24, "6" = 21)
points_by <- function(x, y, pft, fitted) {
  p <- as.character(pft)
  points(x, y, pch = shape[p], col = colour[p], bg = ifelse(fitted, "white", colour[p]), cex = 0.95, lwd = 1.3)
}
panel <- function(x, y, pft, fitted, lim, ticks, xlab, ylab, letter, title, two = TRUE) {
  plot(NA, xlim = lim, ylim = lim, log = "xy", axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  if (two) polygon(c(lim, rev(lim)), c(lim * 2, rev(lim) / 2), col = "#EEEEEE", border = NA)
  lines(lim, lim, col = "#6B6B6B")
  points_by(x, y, pft, fitted)
  axis(1, ticks, labels = as.character(ticks), lwd = 0, lwd.ticks = 0.8, cex.axis = 0.8); axis(2, ticks, labels = as.character(ticks), lwd = 0, lwd.ticks = 0.8, las = 1, cex.axis = 0.8)
  box(bty = "l", lwd = 0.8)
  mtext(xlab, 1, 2.1, cex = 0.72); mtext(ylab, 2, 2.2, cex = 0.72)
  mtext(title, 3, 0.4, adj = 0, cex = 0.72); mtext(letter, 3, 0.4, at = lim[1] / 1.6, font = 2, cex = 0.9)
}
png(paste0(test_dir, "fig_all_cells.png"), width = 7.2, height = 3.15, units = "in", res = 400, pointsize = 10)
par(mfrow = c(1, 3), mar = c(3.4, 3.5, 2, 0.6), oma = c(1.8, 0, 0, 0), mgp = c(2, 0.45, 0), tcl = -0.25, cex = 0.83)
for (k in 1:2) {
  run <- c("total outflow, phi fitted", "surface runoff, beta profile")[k]
  x <- d[d$run == run & d$period == "2010-2019", ]
  panel(x$orc_Hg_soil / 1000, x$Hg_soil / 1000, x$main_pft, x$fitted, c(1.5, 45), c(2, 5, 10, 20, 40),
        expression("ORCHIDEE-Hg soil Hg (mg m"^-2 * ")"), expression("CENTURY-Hg soil Hg (mg m"^-2 * ")"), c("a", "b")[k],
        c("Export by runoff + drainage", "Export by surface runoff")[k])
}
x <- d[d$run == "total outflow, phi fitted" & d$period == "1901-1920", ]
panel(x$orc_Hg_export, law[x$cell], x$main_pft, x$fitted, c(0.3, 45), c(0.5, 1, 2, 5, 10, 30),
      expression("Export from the Hg budget (" * mu * "g m"^-2 * " yr"^-1 * ")"),
      expression("Export from surface runoff (" * mu * "g m"^-2 * " yr"^-1 * ")"), "c", "ORCHIDEE-Hg Hg export")
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("bottom", c("needleleaf cells", "broadleaf cells", "used for the fit", "1:1", "within a factor 2"), horiz = TRUE, bty = "n", cex = 0.85,
       pch = c(24, 21, 21, NA, 22), col = c(colour, colour["6"], "#6B6B6B", "#CCCCCC"), pt.bg = c(colour, "white", NA, "#EEEEEE"),
       lty = c(NA, NA, NA, 1, NA), pt.cex = c(1, 1, 1, 1, 1.8), x.intersp = 0.8)
invisible(dev.off())
