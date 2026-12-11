# Part 1 stretch goal
# Run from the project root

# Environmental simulation settings

environment_strength <- 0.5
stretch_seed <- 2026
n_environment_examples <- 2


# Load functions and existing results

source("code/part1/demographic.R")
source("code/part1/part1_environment.R")

load("results/part1/panel_a.rda")
load("results/part1/panel_b.rda")

simulation_length <- length(time) - 1L


# Original demographic parameters

growth_matrix <- matrix(
  c(
    0.1, 0, 0, 0,
    0.5, 0.4, 0, 0,
    0, 0.4, 0.7, 0,
    0, 0, 0.25, 0.4
  ),
  nrow = 4,
  byrow = TRUE
)

reproduction_matrix <- matrix(0, 4, 4)
reproduction_matrix[1, 4] <- 2.6

clutch_distribution <- c(
  0.06, 0.08, 0.13,
  0.15, 0.16, 0.18,
  0.15, 0.06, 0.03
)


# Run the environmental examples

set.seed(stretch_seed)

environment_100 <- vector(
  "list",
  n_environment_examples
)

environment_10 <- vector(
  "list",
  n_environment_examples
)

for (i in seq_len(n_environment_examples)) {
  
  environment_100[[i]] <- environmental_simulation(
    initial_state = c(0, 0, 0, 100),
    growth_matrix = growth_matrix,
    reproduction_matrix = reproduction_matrix,
    clutch_distribution = clutch_distribution,
    simulation_length = simulation_length,
    environment_strength = environment_strength
  )
  
  environment_10[[i]] <- environmental_simulation(
    initial_state = c(0, 0, 0, 10),
    growth_matrix = growth_matrix,
    reproduction_matrix = reproduction_matrix,
    clutch_distribution = clutch_distribution,
    simulation_length = simulation_length,
    environment_strength = environment_strength
  )
  
}


# Include the new results in the logarithmic axis range

extra_values <- unlist(
  lapply(
    c(environment_100, environment_10),
    function(run) run$population_size
  )
)

positive_results <- c(
  positive_results,
  extra_values[extra_values > 0]
)


# Draw Panel A

draw_panel_a <- function() {
  
  par(
    mar = c(4.2, 4.8, 6, 1),
    mgp = c(2.9, 0.8, 0),
    pty = "m",
    bty = "l",
    las = 1,
    cex.axis = 1,
    cex.lab = 1.08
  )
  
  plot(
    time,
    det_100,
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
  
  axis(
    side = 1,
    at = seq(0, max(time), 4)
  )
  
  lines(
    time,
    det_10,
    col = "blue",
    lwd = 2
  )
  
  # Original demographic stochasticity
  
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
  
  # Demographic plus environmental stochasticity
  
  for (i in seq_along(environment_100)) {
    
    y <- environment_100[[i]]$population_size
    y[y == 0] <- NA
    
    lines(
      time, y,
      col = "red",
      lty = 3,
      lwd = 1.8
    )
    
  }
  
  for (i in seq_along(environment_10)) {
    
    y <- environment_10[[i]]$population_size
    y[y == 0] <- NA
    
    lines(
      time, y,
      col = "blue",
      lty = 3,
      lwd = 1.8
    )
    
  }
  
  mtext(
    "A   Demographic and environmental stochasticity",
    side = 3,
    adj = 0,
    line = 4.8,
    font = 2,
    cex = 1.02
  )
  
  legend(
    "topleft",
    inset = c(0, -0.25),
    xpd = NA,
    ncol = 2,
    legend = c(
      "N0 = 100: deterministic",
      "N0 = 100: demographic",
      "N0 = 100: environmental",
      "N0 = 10: deterministic",
      "N0 = 10: demographic",
      "N0 = 10: environmental"
    ),
    col = c(
      "red", "red", "red",
      "blue", "blue", "blue"
    ),
    lty = c(1, 2, 3, 1, 2, 3),
    lwd = c(2, 1, 1.8, 2, 1, 1.8),
    bty = "n",
    cex = 0.9
  )
  
}


# Draw Panel B using the original HPC results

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
    initial_sizes,
    extinction_prob,
    type = "n",
    xlim = c(0, max(initial_sizes) * 1.1),
    ylim = c(0, 0.5),
    xlab = "Initial population size (adults)",
    ylab = "Extinction probability (%)",
    xaxt = "n",
    yaxt = "n"
  )
  
  axis(
    side = 1,
    at = seq(0, max(initial_sizes), 20)
  )
  
  axis(
    side = 2,
    at = seq(0, 0.5, 0.1),
    labels = seq(0, 50, 10)
  )
  
  abline(
    h = seq(0, 0.5, 0.1),
    col = "grey90",
    lty = 3
  )
  
  lines(
    initial_sizes,
    extinction_prob,
    type = "b",
    pch = 16,
    col = "#B44B4B",
    lwd = 1.7,
    cex = 1.1
  )
  
  label_y <- extinction_prob
  
  label_y[initial_sizes == 10] <-
    label_y[initial_sizes == 10] + 0.025
  
  # Format percentages with appropriate precision
  format_percent <- function(p) {
    
    if (p == 0) {
      return("0%")
    }
    
    digits <- if (p >= 0.1) {
      0
    } else if (p >= 0.01) {
      1
    } else {
      2
    }
    
    scale <- 10^digits
    value <- floor(100 * p * scale + 0.5) / scale
    
    return(
      paste0(
        formatC(value, format = "f", digits = digits),
        "%"
      )
    )
    
  }
  
  
  text(
    initial_sizes,
    label_y,
    labels = vapply(
      extinction_prob,
      format_percent,
      character(1)
    ),
    pos = c(4, 4, 3, 3),
    offset = 0.8,
    cex = 0.95,
    col = "black"
  )
  
  mtext(
    "B   Demographic-only extinction after 120 time steps",
    side = 3,
    adj = 0,
    line = 0.9,
    font = 2,
    cex = 1.02
  )
  
}


# Export the combined figure

output_dir <- file.path("results", "part1")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

save_stretch_figure <- function(filename, type) {
  
  if (type == "pdf") {
    
    pdf(
      filename,
      width = 7,
      height = 8.6,
      pointsize = 12,
      useDingbats = FALSE
    )
    
  } else {
    
    png(
      filename,
      width = 7,
      height = 8.6,
      units = "in",
      res = 600,
      pointsize = 12
    )
    
  }
  
  on.exit(dev.off())
  
  layout(
    matrix(c(1, 2), ncol = 1),
    heights = c(4.8, 3.8)
  )
  
  draw_panel_a()
  draw_panel_b()
  
}

save_stretch_figure(
  file.path(output_dir, "part1_figure_stretch.pdf"),
  "pdf"
)

save_stretch_figure(
  file.path(output_dir, "part1_figure_stretch.png"),
  "png"
)


# Save the environmental simulation records

save(
  environment_100,
  environment_10,
  environment_strength,
  stretch_seed,
  n_environment_examples,
  file = file.path(
    output_dir,
    "part1_environment_examples.rda"
  )
)

cat(
  "Saved Part 1 stretch figure.\n",
  "Panel B uses the original demographic-only HPC results.\n"
)


