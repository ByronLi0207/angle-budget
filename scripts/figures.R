# Draw the validation figures from the generated tables.
output_dir <- commandArgs(trailingOnly = TRUE)
if (length(output_dir) != 1L || !dir.exists(output_dir)) {
  stop("Supply an existing output directory. Run make reproduce to create it.", call. = FALSE)
}

# Use a common layout and axes for the three figures.
ink <- "#2a2a2a"
muted <- "#565656"
note_color <- "#666666"
grid_color <- "#dedede"
blue <- "#006699"
neutral <- "#666666"
credit <- "ByronLi0207/angle-budget"

begin_figure <- function(path, title, subtitle, note, source) {
  png(path, width = 1440L, height = 870L, res = 144, bg = "white", pointsize = 12)
  par(mar = rep(0, 4), family = "sans", xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  lines <- strsplit(title, "\n", fixed = TRUE)[[1L]]
  title_steps <- .056
  for (i in seq_along(lines)) {
    text(.07, .918 - (i - 1) * title_steps, lines[i], adj = c(0, 1),
         col = ink, font = 2, cex = 1.66)
  }
  text(.07, .903 - length(lines) * title_steps, subtitle, adj = c(0, 1),
       col = muted, font = 3, cex = 1.04)
  note_lines <- strwrap(paste("Note:", note), width = 116)
  line_step <- .031
  first_y <- .126 + (length(note_lines) - 1L) * line_step
  text(rep(.07, length(note_lines)), first_y - seq_along(note_lines) * line_step + line_step,
       note_lines, adj = c(0, .5), cex = .96, col = note_color)
  text(.07, .093, paste("Source:", source), adj = c(0, .5),
       cex = .96, col = note_color)
  text(.07, .058, credit, adj = c(0, .5), cex = .93, col = ink, font = 2)
  plot_top <- if (length(lines) > 1L) .745 else .802
  par(fig = c(.132, .93, .285, plot_top), mar = rep(0, 4), new = TRUE,
      xaxs = "i", yaxs = "i", family = "sans")
  plot.new()
}

draw_axes <- function(x_ticks, y_ticks, x_labels = x_ticks, y_labels = y_ticks,
                      x_title, y_title = NULL, tick_size = .99) {
  abline(h = y_ticks, col = grid_color, lty = 3)
  axis(1, x_ticks, x_labels, col = NA, col.axis = muted, cex.axis = tick_size, line = -.5)
  axis(2, y_ticks, y_labels, col = NA, col.axis = muted, las = 1, cex.axis = tick_size, line = -.6)
  mtext(x_title, side = 1, line = 1.30, col = ink, cex = 1.01)
  if (!is.null(y_title)) mtext(y_title, side = 2, line = 2.78, col = ink, cex = .84)
}

widths <- read.csv(file.path(output_dir, "widths.csv"))
focal <- read.csv(file.path(output_dir, "focal.csv"))
repeated <- read.csv(file.path(output_dir, "repeated-designs.csv"))
stopifnot(nrow(focal) == 1L)

# Compute the local curve used in the width plot inset.
inset_end <- max(.8, 1.47 * focal$doubling_deg)
angles <- seq(0, inset_end, length.out = 161L)
risk <- focal$aligned + (focal$risk_90 - focal$aligned) * sin(angles * pi / 180)^2
twice <- 2 * focal$aligned

x <- widths$p / widths$n
x_ticks <- seq(.5, 2, by = .25)
y_ticks <- 10^(-1:3)
y_labels <- c("0.1", "1", "10", "100", "1,000")

begin_figure(file.path(output_dir, "width-risk.png"),
  sprintf("About %.2f° of tilt can double noise risk in this design.", focal$doubling_deg),
  sprintf("Risk across widths at a 5° cap, with the local doubling curve at p = n = %d", focal$n),
  "Main axis uses log risk. The inset uses linear risk. The isotropic reference has a separate test spectrum.",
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
     col = focal_colors[1:2], cex = 1.10, font = c(1, 2))
segments(1.008, focal_y[3L] * .88, 1.056, .53, col = neutral, lwd = .85)
text(1.065, .53, focal_labels[3L], adj = c(0, .5), col = ink, cex = 1.06)

# The inset occupies the upper-right area above the width curves.
par(fig = c(.654, .918, .574, .785), mar = rep(0, 4), new = TRUE)
plot.new()
inset_limit <- focal$aligned + (focal$risk_90 - focal$aligned) * sin(inset_end * pi / 180)^2
plot.window(c(0, inset_end), c(0, inset_limit * 1.06))
rect(-.16 * inset_end, -.28 * inset_limit, 1.09 * inset_end, 1.19 * inset_limit,
     col = "white", border = NA, xpd = NA)
abline(h = c(focal$aligned, twice), col = grid_color, lty = 3)
segments(focal$doubling_deg, 0, focal$doubling_deg, twice, col = neutral, lty = 3)
lines(angles, risk, col = blue, lwd = 1.9)
points(c(0, focal$doubling_deg), c(focal$aligned, twice), pch = 19, cex = .91,
       col = c(ink, blue), xpd = NA)
axis(1L, at = c(0, focal$doubling_deg),
     labels = c("0°", sprintf("%.3f°", focal$doubling_deg)),
     col = NA, cex.axis = .94, col.axis = muted, line = -.6)
axis(2L, at = c(focal$aligned, twice), labels = sprintf("%.2f", c(focal$aligned, twice)),
     col = NA, cex.axis = .94, col.axis = muted, las = 1, line = -.6)
mtext("Doubling at p = n", side = 3, line = .12, adj = 0, cex = 1.04,
      font = 2, col = ink)
invisible(dev.off())

anchor <- widths[widths$p == widths$n, ]
begin_figure(file.path(output_dir, "direction-risk.png"),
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
     col = focal_colors, cex = 1.04)
invisible(dev.off())

focus <- repeated[repeated$n == focal$n & repeated$low %in% c(.002, .02, .1), ]
focus <- focus[order(focus$low), ]
begin_figure(file.path(output_dir, "repeated-thresholds.png"),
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
