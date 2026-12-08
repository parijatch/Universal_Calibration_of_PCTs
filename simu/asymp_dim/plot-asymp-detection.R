# ===============================================
# Plot empirical power curves from the Great Lakes run of
# asymp_detection-cluster.R.  Reads the pulled CSV; no simulation here.
# Panels: distribution (rows) x gamma (columns).
# The simulation calls the sparsity parameter `beta`; it is renamed `gamma`
# for plotting.
# ===============================================
library(lattice)
library(latticeExtra)

datadir <- file.path(getwd(), "asymp_detect_data")
source("signal_power_and_ratio_plots.R")


# newest full-grid CSV (smoke files are excluded)
csvs <- list.files(datadir,
                   pattern = "^asymp_detection_([0-9]|local)",
                   full.names = TRUE)
stopifnot(length(csvs) > 0)
infile <- csvs[which.max(file.mtime(csvs))]
cat("Reading", infile, "\n")

results <- read.csv(infile, stringsAsFactors = FALSE)
names(results)[names(results) == "beta"] <- "gamma"

figures <- plot_signal_power(results)