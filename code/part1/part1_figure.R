# Part 1 - Export individual panels and a combined figure
# Run from the project root

load("results/part1/panel_a.rda")
load("results/part1/panel_b.rda")


# Draw Panel A

draw_panel_a <- function() {
  
  par(
    mar = c(4.2, 4.8, 5.6, 1),
    mgp = c(2.9, 0.8, 0),
    pty = "m",
    bty = "l",
    las = 1,
    cex.axis = 1,
    cex.lab = 1.08
  )
  
  plot(
    time, det_100,
    type = "l",
    col = "red",
    lwd = 2,
    log = "y",
    xlim = range(time),
    ylim = range(positive_results),
    xlab = "Time step",
    ylab = "Total population size (log scale)",
    xaxt = "n"
  )
  
  axis(1, at = seq(0, max(time), 4))
  
  lines(
    time, det_10,
    col = "blue",
    lwd = 2
  )
  
  for (i in seq_along(stoch_100)) {
    
    y <- stoch_100[[i]]
    y[y == 0] <- NA
    
    lines(
      time, y,
      col = "red",
      lty = 2,
      lwd = 1
    )
    
  }
  
  for (i in seq_along(stoch_10)) {
    
    y <- stoch_10[[i]]
    y[y == 0] <- NA
    
    lines(
      time, y,
      col = "blue",
      lty = 2,
      lwd = 1
    )
    
  }
  
  mtext(
    "A   Deterministic and stochastic population dynamics",
    side = 3,
    adj = 0,
    line = 4,
    font = 2,
    cex = 1.02
  )
  
  # Place the legend above the plotting area
  legend(
    "topleft",
    inset = c(0, -0.35),
    xpd = NA,
    ncol = 2,
    legend = c(
      "N0 = 100: deterministic",
      "N0 = 100: stochastic",
      "N0 = 10: deterministic",
      "N0 = 10: stochastic"
    ),
    col = c("red", "red", "blue", "blue"),
    lty = c(1, 2, 1, 2),
    lwd = c(2, 1, 2, 1),
    bty = "n",
    cex = 0.9
  )
  
}


# Draw Panel B

draw_panel_b <- function() {
  
  par(
    mar = c(4.2, 4.8, 2.8, 1),
    mgp = c(2.9, 0.8, 0),
    pty = "m",
    bty = "l",
    las = 1,
    cex.axis = 1,
    cex.lab = 1.08
  )
  
  plot(
    initial_sizes, extinction_prob,
    type = "n",
    xlim = c(0, max(initial_sizes) * 1.1),
    ylim = c(0, 0.5),
    xlab = "Initial population size (adults)",
    ylab = "Extinction probability",
    xaxt = "n",
    yaxt = "n"
  )
  
  axis(1, at = seq(0, max(initial_sizes), 20))
  
  axis(
    2,
    at = seq(0, 0.5, 0.1),
    labels = sprintf("%.1f", seq(0, 0.5, 0.1))
  )
  
  abline(
    h = seq(0, 0.5, 0.1),
    col = "grey90",
    lty = 3
  )
  
  lines(
    initial_sizes, extinction_prob,
    type = "b",
    pch = 16,
    col = "#B44B4B",
    lwd = 1.7,
    cex = 1.1
  )
  
  # Move the label for N0 = 10 upwards
  label_y <- extinction_prob
  
  label_y[initial_sizes == 10] <-
    label_y[initial_sizes == 10] + 0.025
  
  # Use black percentage labels
  text(
    initial_sizes,
    label_y,
    labels = paste0(
      round(extinction_prob * 100, 3),
      "%"
    ),
    pos = c(4, 4, 3, 3),
    offset = 0.8,
    cex = 0.95,
    col = "black"
  )
  
  mtext(
    "B   Extinction probability after 120 time steps",
    side = 3,
    adj = 0,
    line = 0.9,
    font = 2,
    cex = 1.02
  )
  
}


# Create the output directory if needed

output_dir <- file.path("results", "part1")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Save Panel A separately

pdf(
  file.path(output_dir, "panel_a.pdf"),
  width = 7,
  height = 4.2,
  pointsize = 12
)

par(mfrow = c(1, 1))
draw_panel_a()

dev.off()


# Save Panel B separately

pdf(
  file.path(output_dir, "panel_b.pdf"),
  width = 7,
  height = 3.8,
  pointsize = 12
)

par(mfrow = c(1, 1))
draw_panel_b()

dev.off()


# Save the combined figure: A above B

pdf(
  file.path(output_dir, "part1_figure.pdf"),
  width = 7,
  height = 8,
  pointsize = 12
)

layout(
  matrix(c(1, 2), ncol = 1),
  heights = c(4.2, 3.8)
)

draw_panel_a()
draw_panel_b()

dev.off()


# Save a matching high-resolution image for the report

png(
  file.path(output_dir, "part1_figure.png"),
  width = 7,
  height = 8,
  units = "in",
  res = 600,
  pointsize = 12
)

layout(
  matrix(c(1, 2), ncol = 1),
  heights = c(4.2, 3.8)
)

draw_panel_a()
draw_panel_b()

dev.off()


