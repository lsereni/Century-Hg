# Equivalent phi of leaching 4 written in the form of leaching 3 (53 cells, 1901-1920)
#   phi = beta x (surface runoff / (runoff + drainage)) x (water 0-20 cm / water 0-4.5 cm)
# century_hg.R is loaded in memory and not changed (sections 1 to 3 only).
# Run: Rscript phi_equivalent.R        Output: phi_equivalent.csv

main_dir <- "/mnt/project-files/century_hg/"

# Load the functions and data of version 1 with the 53-cell forcing
code <- readLines(paste0(main_dir, "century_hg.R"))
code <- code[1:(grep("^# 4. SIMULATION", code)[1] - 2)]
code[grep("^data_dir", code)] <- 'data_dir <- paste0(main_dir, "donnees_orchidee_grille/")'
code <- code[-grep("^amplitude <-", code)]
code[grep("^t_amplitude", code)] <- "t_amplitude <- 0 * temperature"
model <- new.env(parent = globalenv())
model$commandArgs <- function(...) "none"
eval(parse(text = code), envir = model)

# One row per cell, months of 1901-1920
months <- model$month_year %in% 1901:1920
rows   <- !duplicated(model$units$cell)
runoff      <- rowSums(model$surface_out[rows, months])   # surface runoff
outflow     <- rowSums(model$water_out[rows, months])     # runoff + drainage
water_0_4.5 <- rowMeans(model$water_0_4.5[rows, months])
water_0_20  <- rowMeans(model$water_0_20[rows, months])
beta        <- model$beta_cell[rows]

result <- data.frame(cell = model$units$cell[rows],
                     beta = beta,
                     runoff_share = runoff / outflow,
                     water_ratio = water_0_20 / water_0_4.5)
result$phi_equivalent <- result$beta * result$runoff_share * result$water_ratio
print(summary(result[, -1]))
write.csv(result, paste0(main_dir, "test_deux_versions/phi_equivalent.csv"), row.names = FALSE)
