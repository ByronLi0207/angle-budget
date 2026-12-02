# Render publication-style figures using only the runtime's graphics packages.
ink <- "#2a2a2a"
muted <- "#565656"
note_color <- "#666666"
grid_color <- "#dedede"
blue <- "#006699"
neutral <- "#666666"
credit <- "ByronLi0207/angle-budget"

widths <- read.csv("validation/widths.csv")
focal <- read.csv("validation/focal.csv")
repeated <- read.csv("validation/repeated-designs.csv")
stopifnot(nrow(focal) == 1L)

begin_figure <- function(path, title, subtitle, note, source, tall = FALSE) {
  height <- if (tall) 1200L else 870L
  width <- if (tall) 1600L else 1440L
  png(path, width = width, height = height, res = 144, bg = "white", pointsize = 12)
  par(mar = rep(0, 4), family = "sans", xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  segments(.07, .955, .93, .955, col = ink, lwd = .85)
  segments(.07, .040, .93, .040, col = ink, lwd = .85)
  lines <- strsplit(title, "\n", fixed = TRUE)[[1L]]
  title_steps <- if (tall) .052 else .056
  for (i in seq_along(lines)) {
    text(.07, .918 - (i - 1) * title_steps, lines[i], adj = c(0, 1),
         col = ink, font = 2, cex = if (tall) 1.9 else 1.66)
  }
  text(.07, .903 - length(lines) * title_steps, subtitle, adj = c(0, 1),
       col = muted, font = 3, cex = if (tall) 1.12 else 1.04)
  text(.07, .132, note, adj = c(0, .5), cex = .72, col = note_color)
  text(.07, .104, paste("Source", source, sep = "  "), adj = c(0, .5),
       cex = .72, col = note_color)
  text(.07, .064, credit, adj = c(0, .5), cex = .72, col = ink, font = 2)
  plot_top <- if (length(lines) > 1L) .745 else .802
  par(fig = c(.132, .93, .234, plot_top), mar = rep(0, 4), new = TRUE,
      xaxs = "i", yaxs = "i", family = "sans")
  plot.new()
}

draw_axes <- function(x_ticks, y_ticks, x_labels = x_ticks, y_labels = y_ticks,
                      x_title, y_title = NULL) {
  abline(h = y_ticks, col = grid_color, lty = 3)
  axis(1, x_ticks, x_labels, col = NA, col.axis = muted, cex.axis = .88, line = -.5)
  axis(2, y_ticks, y_labels, col = NA, col.axis = muted, las = 1, cex.axis = .88, line = -.6)
  mtext(x_title, side = 1, line = 1.30, col = ink, cex = .87)
  if (!is.null(y_title)) mtext(y_title, side = 2, line = 2.78, col = ink, cex = .84)
}

x <- widths$p / widths$n
x_ticks <- seq(.5, 2, by = .25)
y_ticks <- 10^(-1:3)
y_labels <- c("0.1", "1", "10", "100", "1,000")

begin_figure("validation/width-risk.png",
  sprintf("About %.2f° of tilt can double noise risk in this design.", focal$doubling_deg),
  sprintf("Conditional prediction-noise risk at a 5° cap, Gaussian design with n = %d", focal$n),
  "The vertical axis is logarithmic. At each width the test spectrum is fixed. The isotropic reference has a different spectrum.",
  "validation/widths.csv and validation/focal.csv")
plot.window(range(x), c(.12, 3300), log = "y")
draw_axes(x_ticks, y_ticks, y_labels = y_labels, x_title = "Features / observations (p/n)")
abline(v = 1, col = "#969696", lty = 3)
lines(x, widths$isotropic, col = neutral, lty = 3, lwd = 1.75)
lines(x, widths$risk_5, col = blue, lwd = 2.6)
lines(x, widths$aligned, col = ink, lty = 2, lwd = 1.75)
focal_y <- c(focal$isotropic, focal$risk_5, focal$aligned)
focal_labels <- c("Isotropic reference", sprintf("Worst at 5° · %.2f", focal$risk_5),
                  sprintf("Aligned · %.2f", focal$aligned))
focal_colors <- c(neutral, blue, ink)
points(rep(1, length(focal_y)), focal_y, pch = 19, col = focal_colors, cex = 1.1)
text(rep(1.033, 2), focal_y[1:2], focal_labels[1:2], adj = c(0, .5),
     col = focal_colors[1:2], cex = .93, font = c(1, 2))
segments(1.008, focal_y[3L] * .88, 1.056, .53, col = neutral, lwd = .85)
text(1.065, .53, focal_labels[3L], adj = c(0, .5), col = ink, cex = .93)
invisible(dev.off())

begin_figure("validation/cover.png",
  sprintf("A tilt of about %.2f° can double noise risk\nat the interpolation threshold.", focal$doubling_deg),
  sprintf("Exact worst-case risk, one Gaussian design with p = n = %d", focal$n),
  "The high-variance test subspace rotates with its spectrum fixed. The curve is conditional on this design.",
  "validation/focal.csv", tall = TRUE)
cap <- max(1.2, 2.2 * focal$doubling_deg)
angles <- seq(0, cap, length.out = 241)
risk <- focal$aligned + (focal$risk_90 - focal$aligned) * sin(angles * pi / 180)^2
twice <- 2 * focal$aligned
plot.window(c(0, cap), c(0, max(risk) * 1.06))
draw_axes(pretty(c(0, cap), 6), pretty(c(0, max(risk)), 5),
  x_title = "Maximum principal angle (degrees)", y_title = "Prediction-noise risk")
lines(angles, risk, col = blue, lwd = 3.1)
segments(0, twice, focal$doubling_deg, twice, col = neutral, lty = 2, lwd = 1.4)
segments(focal$doubling_deg, 0, focal$doubling_deg, twice, col = neutral, lty = 2, lwd = 1.4)
points(c(0, focal$doubling_deg), c(focal$aligned, twice),
       col = c(ink, blue), pch = 19, cex = 1.25, xpd = NA)
text(.03 * cap, focal$aligned * .86, sprintf("Aligned · %.2f", focal$aligned),
     adj = c(0, 1), cex = 1, col = ink)
text(focal$doubling_deg + .022 * cap, twice * .88,
     sprintf("Double risk · %.2f", twice), adj = c(0, 1), cex = 1, font = 2, col = blue)
invisible(dev.off())

anchor <- widths[widths$p == widths$n, ]
begin_figure("validation/direction-risk.png",
  sprintf("At 5°, worst-case risk was %.2f\nand the random median was %.2f.",
          anchor$risk_5, anchor$random_5_p50),
  sprintf("Conditional prediction-noise risk on a log scale, Gaussian design with n = %d", focal$n),
  "Random complements use orthonormalized Gaussian draws. Both principal angles are 5° in every rotation.",
  "validation/widths.csv")
plot.window(range(x), c(.12, 700), log = "y")
draw_axes(x_ticks, y_ticks, y_labels = y_labels, x_title = "Features / observations (p/n)")
abline(v = 1, col = "#969696", lty = 3)
lines(x, widths$risk_5, col = blue, lwd = 2.55)
lines(x, widths$random_5_p90, col = neutral, lwd = 1.55, lty = 2)
lines(x, widths$random_5_p50, col = neutral, lwd = 1.85)
focal_y <- c(anchor$risk_5, anchor$random_5_p90, anchor$random_5_p50)
focal_labels <- c("Exact worst", "Random p90", "Random median")
focal_colors <- c(blue, neutral, neutral)
points(rep(1, length(focal_y)), focal_y, pch = 19, col = focal_colors, cex = 1)
text(rep(1.037, length(focal_y)), focal_y, focal_labels, adj = c(0, .5),
     col = focal_colors, cex = .95)
invisible(dev.off())

focus <- repeated[repeated$n == focal$n & repeated$low %in% c(.002, .02, .1), ]
focus <- focus[order(focus$low), ]
begin_figure("validation/repeated-thresholds.png",
  sprintf("The median doubling angle rose from %.2f° to %.2f°.",
          focus$median_deg[1L], tail(focus$median_deg, 1L)),
  sprintf("Median and 10th–90th percentiles across %d square Gaussian designs (n = %d)",
          focus$designs[1L], focal$n),
  "Quantiles use reachable designs. See the source table for every size and the unreachable counts.",
  "validation/repeated-designs.csv")
floor_x <- seq_len(nrow(focus))
plot.window(c(.5, nrow(focus) + .72), c(0, max(focus$p90_deg) * 1.15))
draw_axes(floor_x, pretty(c(0, max(focus$p90_deg)), 5), x_labels = focus$low,
          x_title = "Test eigenvalue floor", y_title = "Doubling angle (degrees)")
segments(floor_x, focus$p10_deg, floor_x, focus$p90_deg, col = neutral, lwd = 2)
points(floor_x, focus$median_deg, pch = 19, cex = 1.5, col = blue)
text(floor_x + .10, focus$median_deg, sprintf("%.2f°", focus$median_deg),
     cex = 1.02, col = blue, adj = c(0, .5), font = 2)
invisible(dev.off())
