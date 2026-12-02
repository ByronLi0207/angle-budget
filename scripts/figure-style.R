# Shared base-R implementation of the editorial chart style.
# The layout uses a white page, one conclusion, directly labeled marks,
# and a source and credit block below the axes.
ink <- "#2a2a2a"
muted <- "#565656"
note_color <- "#666666"
grid_color <- "#dedede"
blue <- "#006699"
neutral <- "#666666"
credit <- "ByronLi0207/angle-budget"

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
  note_lines <- strwrap(note, width = if (tall) 92 else 100)
  line_step <- if (tall) .027 else .031
  first_y <- .126 + (length(note_lines) - 1L) * line_step
  text(rep(.07, length(note_lines)), first_y - seq_along(note_lines) * line_step + line_step,
       note_lines, adj = c(0, .5), cex = 1.02, col = note_color)
  text(.07, .093, paste("Source", source, sep = "  "), adj = c(0, .5),
       cex = 1.02, col = note_color)
  text(.07, .058, credit, adj = c(0, .5), cex = .93, col = ink, font = 2)
  plot_top <- if (length(lines) > 1L) .745 else .802
  par(fig = c(.132, .93, .253, plot_top), mar = rep(0, 4), new = TRUE,
      xaxs = "i", yaxs = "i", family = "sans")
  plot.new()
}

draw_axes <- function(x_ticks, y_ticks, x_labels = x_ticks, y_labels = y_ticks,
                      x_title, y_title = NULL) {
  abline(h = y_ticks, col = grid_color, lty = 3)
  axis(1, x_ticks, x_labels, col = NA, col.axis = muted, cex.axis = .99, line = -.5)
  axis(2, y_ticks, y_labels, col = NA, col.axis = muted, las = 1, cex.axis = .99, line = -.6)
  mtext(x_title, side = 1, line = 1.30, col = ink, cex = 1.01)
  if (!is.null(y_title)) mtext(y_title, side = 2, line = 2.78, col = ink, cex = .84)
}
