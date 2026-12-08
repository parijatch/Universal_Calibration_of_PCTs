# Plot existing simulation results; this file does not run simulations or write data.
# Each call prints a raw-power figure and a Max/Pareto power-ratio figure.
# It returns both trellis objects and the data used in the ratio plot.

plot_signal_power <- function(results, case_label = NULL) {
  if (!requireNamespace("lattice", quietly = TRUE) ||
      !requireNamespace("latticeExtra", quietly = TRUE)) {
    stop("Install lattice and latticeExtra before using this plotting function.")
  }

  dat <- as.data.frame(results)
  needed <- c("type", "r", "Power_Max", "Power_Sum")
  if (!all(needed %in% names(dat))) {
    stop("results must contain: type, r, Power_Max, and Power_Sum.")
  }
  if (!("gamma" %in% names(dat))) {
    if (!("beta" %in% names(dat))) {
      stop("results must contain either beta or gamma.")
    }
    dat$gamma <- dat$beta
  }

  # Working with one simulation case at a time.
  if ("nu" %in% names(dat) && length(unique(dat$nu)) > 1L) {
    stop("Subset results to one nu per call.")
  }

  type_map <- c(I = "Laplace", II = "Cauchy",
                Laplace = "Laplace", Cauchy = "Cauchy")
  distribution <- unname(type_map[as.character(dat$type)])
  if (anyNA(distribution)) {
    stop("type must contain I/II or Laplace/Cauchy.")
  }
  dat$distF <- factor(distribution, levels = c("Laplace", "Cauchy"))

  gammas <- c(0.1, 0.3, 0.5, 0.7, 0.9)
  dat$gammaF <- factor(round(dat$gamma, 10), levels = gammas)
  dat <- dat[!is.na(dat$gammaF), , drop = FALSE]
  if (nrow(dat) == 0L) {
    stop("No observations are available for the selected gamma values.")
  }
  dat <- dat[order(dat$gammaF, dat$distF, dat$r), , drop = FALSE]

  gamma_expr <- as.expression(
    lapply(gammas, function(g) bquote(gamma == .(g)))
  )

  # One common x scale for the two rows within each gamma column.
  # Scales can still differ between gamma columns.
  x_limits <- lapply(seq_along(gammas), function(j) {
    values <- dat$r[as.integer(dat$gammaF) == j]
    values <- values[is.finite(values)]
    if (!length(values)) return(c(0, 1))
    limits <- range(values)
    padding <- if (diff(limits) > 0) {
      0.04 * diff(limits)
    } else {
      0.04 * max(1, abs(limits[1L]))
    }
    limits + c(-padding, padding)
  })

  # gamma 0.1, 0.5, 0.9 -> bottom row x-axis tick values;
  # gamma 0.3, 0.7      -> top row x-xis tick values
  alternating_axis <- function(side, ...) {
    if (side == "bottom") {
      packet <- lattice::which.packet()
      column_index <- packet[1L]
      row_index <- packet[2L]
      label_row <- if (column_index %% 2L == 1L) 2L else 1L
      lattice::axis.default(
        side = side, ...,
        ticks = "yes",
        labels = if (row_index == label_row) "yes" else "no"
      )
    } else if (side == "top") {
      lattice::axis.default(side = side, ..., labels = "no")
    } else {
      lattice::axis.default(side = side, ...)
    }
  }

  # Okabe-Ito colors to make plots colorblind friendly; 
  # line styles also distinguish the tests.
  method_colors <- c("Pareto combination test" = "#E69F00",
                     "Max test" = "#0072B2")

  long_data <- rbind(
    transform(dat, Power = Power_Sum, Test = "Pareto combination test"),
    transform(dat, Power = Power_Max, Test = "Max test")
  )
  long_data$Test <- factor(long_data$Test, levels = names(method_colors))

  # Calculate the ratio from matched rows in the original wide data.
  dat$power_ratio <- dat$Power_Max / dat$Power_Sum
  not_finite <- !is.finite(dat$power_ratio)
  if (any(not_finite)) {
    zero_over_zero <- sum(dat$Power_Max == 0 & dat$Power_Sum == 0,
                          na.rm = TRUE)
    positive_over_zero <- sum(dat$Power_Max > 0 & dat$Power_Sum == 0,
                              na.rm = TRUE)
    message(sprintf(
      "%s: %d non-finite ratio points left unplotted (%d are 0/0; %d are positive/0).",
      if (is.null(case_label)) "Ratio plot" else case_label,
      sum(not_finite), zero_over_zero, positive_over_zero
    ))
  }
  dat$ratio_to_plot <- dat$power_ratio
  dat$ratio_to_plot[not_finite] <- NA_real_

  ratio_range <- range(c(0, 1, dat$ratio_to_plot), na.rm = TRUE)
  ratio_limits <- ratio_range + c(-1, 1) * 0.04 * diff(ratio_range)

  plot_title <- function(label) {
    if (is.null(case_label)) label else paste(label, case_label, sep = " | ")
  }

  common_args <- list(
    layout = c(length(gammas), 2L),
    as.table = TRUE,
    drop.unused.levels = FALSE,
    na.action = stats::na.pass,
    xlim = rep(x_limits, times = 2L),
    axis = alternating_axis,
    scales = list(
      x = list(relation = "free", tick.number = 3, cex = 0.7),
      y = list(cex = 0.7),
      alternating = 1
    ),
    xlab = "Signal strength r"
  )

  power_plot <- do.call(lattice::xyplot, c(list(
    x = Power ~ r | gammaF + distF,
    data = long_data,
    groups = long_data$Test,
    type = "l",
    panel = function(...) {
      lattice::panel.grid(h = 3, v = 3, lty = 3, col = "grey85")
      lattice::panel.xyplot(...)
      lattice::panel.abline(h = c(0, 1), lty = 2, col = "grey40", lwd = 2)
    },
    par.settings = list(superpose.line = list(
      col = unname(method_colors), lty = c(1, 2), lwd = 3
    )),
    auto.key = list(columns = 2, space = "top", lines = TRUE, points = FALSE),
    #main = plot_title("Empirical power"),
    ylab = "Empirical power",
    ylim = c(-0.05, 1.05)
  ), common_args))

  ratio_plot <- do.call(lattice::xyplot, c(list(
    x = ratio_to_plot ~ r | gammaF + distF,
    data = dat,
    type = "l",
    panel = function(x, y, ...) {
      lattice::panel.grid(h = 3, v = 3, lty = 3, col = "grey85")
      if (any(is.finite(y))) {
        ord <- order(x)
        lattice::panel.lines(x[ord], y[ord],
                             col = "#0072B2", lty = 1, lwd = 3)
      } else {
        limits <- lattice::current.panel.limits()
        lattice::panel.text(mean(limits$xlim), mean(limits$ylim),
                            "No finite ratio", cex = 0.7, col = "grey40")
      }
      lattice::panel.abline(h = c(0, 1), lty = 2, col = "grey40", lwd = 2)
    },
    #main = plot_title("Max / Pareto power ratio"),
    ylab = "Max test power relative to Pareto",
    ylim = ratio_limits
  ), common_args))

  add_outer_strips <- function(p) {
    latticeExtra::useOuterStrips(
      p,
      strip = lattice::strip.custom(factor.levels = gamma_expr),
      strip.left = lattice::strip.custom(horizontal = FALSE)
    )
  }
  power_plot <- add_outer_strips(power_plot)
  ratio_plot <- add_outer_strips(ratio_plot)

  print(power_plot)
  print(ratio_plot)
  invisible(list(power = power_plot, ratio = ratio_plot, ratio_data = dat))
}
