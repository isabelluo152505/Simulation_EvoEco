# Part 2 - Neutral community model

J <- 100
n_generations <- 200
nu <- 0.1
seed <- 123
burn_in <- floor(n_generations / 2)
# Settings for the Panel B coalescence samples
n_coalescent_samples <- 1000
coalescent_seed <- 456

# Check that the sampling period is valid

stopifnot(
  length(J) == 1,
  is.finite(J),
  J >= 2,
  J == floor(J),
  
  length(nu) == 1,
  is.finite(nu),
  nu >= 0,
  nu <= 1,
  
  length(n_generations) == 1,
  is.finite(n_generations),
  n_generations >= 1,
  n_generations == floor(n_generations),
  
  length(burn_in) == 1,
  is.finite(burn_in),
  burn_in >= 0,
  burn_in == floor(burn_in),
  burn_in < n_generations
)



neutral_step <- function(community, nu, next_species_id) {
  
  # Choose different individuals for death and parenthood
  chosen <- sample(
    1:length(community),
    size = 2,
    replace = FALSE
  )
  
  death_index <- chosen[1]
  parent_index <- chosen[2]
  
  draw <- runif(1)
  
  # New species with probability nu; otherwise inherit the parent's species
  if (draw < nu) {
    
    community[death_index] <- next_species_id
    next_species_id <- next_species_id + 1
    
  } else {
    
    community[death_index] <- community[parent_index]
    
  }
  
  return(list(
    community = community,
    next_species_id = next_species_id
  ))
}


neutral_generation <- function(community, nu, next_species_id) {
  
  # One generation contains J / 2 updates
  n_steps <- length(community) / 2
  
  for (i in 1:n_steps) {
    
    step_result <- neutral_step(
      community,
      nu,
      next_species_id
    )
    
    community <- step_result$community
    next_species_id <- step_result$next_species_id
    
  }
  
  return(list(
    community = community,
    next_species_id = next_species_id
  ))
}


species_richness <- function(community) {
  
  species_ids <- unique(community)
  
  return(length(species_ids))
  
}


species_octaves <- function(community) {
  
  abundances <- as.numeric(table(community))
  
  octaves <- numeric(0)
  lower <- 1
  
  while (lower <= length(community)) {
    
    upper <- lower * 2
    
    n_species <- sum(
      abundances >= lower & abundances < upper
    )
    
    octaves <- c(octaves, n_species)
    
    lower <- upper
    
  }
  
  return(octaves)
  
}


# Start with maximum species richness

set.seed(seed)

community <- 1:J
next_species_id <- max(community) + 1

richness_high <- numeric(n_generations + 1)
richness_high[1] <- species_richness(community)

octaves_total_high <- numeric(length(species_octaves(community)))
n_samples_high <- 0

for (g in 1:n_generations) {
  
  generation_result <- neutral_generation(
    community,
    nu,
    next_species_id
  )
  
  community <- generation_result$community
  next_species_id <- generation_result$next_species_id
  
  richness_high[g + 1] <- species_richness(community)
  
  # Collect abundance groups after burn-in
  if (g > burn_in) {
    
    octaves_total_high <- octaves_total_high +
      species_octaves(community)
    
    n_samples_high <- n_samples_high + 1
    
  }
  
}

mean_octaves_high <- octaves_total_high / n_samples_high


# Repeat from minimum species richness

community <- rep(1, J)
next_species_id <- max(community) + 1

richness_low <- numeric(n_generations + 1)
richness_low[1] <- species_richness(community)

octaves_total_low <- numeric(length(species_octaves(community)))
n_samples_low <- 0

for (g in 1:n_generations) {
  
  generation_result <- neutral_generation(
    community,
    nu,
    next_species_id
  )
  
  community <- generation_result$community
  next_species_id <- generation_result$next_species_id
  
  richness_low[g + 1] <- species_richness(community)
  
  if (g > burn_in) {
    
    octaves_total_low <- octaves_total_low +
      species_octaves(community)
    
    n_samples_low <- n_samples_low + 1
    
  }
  
}

mean_octaves_low <- octaves_total_low / n_samples_low

# Prepare octave labels and mean counts

n_octaves <- length(mean_octaves_high)

lower_bounds <- 2^(0:(n_octaves - 1))
upper_bounds <- lower_bounds * 2 - 1

octave_labels <- paste0(lower_bounds, "-", upper_bounds)
octave_labels[1] <- "1"

octave_means <- rbind(
  mean_octaves_high,
  mean_octaves_low
)


# Load the backward-lineage function and calculate Panel A expectations

source("code/part2/part2_coalescence.R")

stretch_a <- coalescent_richness_expectation(
  J = J,
  nu = nu,
  n_generations = n_generations
)

# Calculate Panel B using independent equilibrium samples
set.seed(coalescent_seed)

stretch_b <- coalescent_octave_mean(
  J = J,
  nu = nu,
  n_samples = n_coalescent_samples
)



# Panel A: forward simulations and expected richness

draw_panel_a <- function() {
  
  par(
    mar = c(4.2, 4.8, 2.8, 1),
    mgp = c(2.9, 0.8, 0),
    las = 1,
    bty = "l",
    pty = "m",
    cex.axis = 1,
    cex.lab = 1.08
  )
  
  # Original forward simulation: maximum initial richness
  plot(
    0:n_generations,
    richness_high,
    type = "l",
    col = "blue",
    lwd = 1.7,
    xlim = c(0, n_generations),
    ylim = c(0, J),
    xlab = "Generation",
    ylab = "Species richness"
  )
  
  # Original forward simulation: minimum initial richness
  lines(
    0:n_generations,
    richness_low,
    col = "red",
    lwd = 1.7
  )
  
  # Expected richness: maximum initial richness
  lines(
    stretch_a$generation,
    stretch_a$richness_high,
    col = "blue",
    lty = 2,
    lwd = 2
  )
  
  # Expected richness: minimum initial richness
  lines(
    stretch_a$generation,
    stretch_a$richness_low,
    col = "red",
    lty = 2,
    lwd = 2
  )
  
  mtext(
    "A   Species richness through time",
    side = 3,
    adj = 0,
    line = 0.9,
    font = 2,
    cex = 1.05
  )
  
  legend(
    "topright",
    legend = c(
      "Maximum initial richness (simulation)",
      "Minimum initial richness (simulation)",
      "Maximum initial richness (expected)",
      "Minimum initial richness (expected)"
    ),
    col = c("blue", "red", "blue", "red"),
    lty = c(1, 1, 2, 2),
    lwd = c(1.7, 1.7, 2, 2),
    bty = "n",
    cex = 0.92
  )
  
}


# Draw Panel B

draw_panel_b <- function() {
  
  par(
    mar = c(4.2, 4.8, 2.8, 1),
    mgp = c(2.9, 0.8, 0),
    las = 1,
    bty = "l",
    pty = "m",
    cex.axis = 1,
    cex.lab = 1.08
  )
  
  plot_means <- rbind(
    octave_means,
    stretch_b$mean_octaves
  )
  
  bar_colours <- c(
    "blue",
    "red",
    "grey60"
  )
  
  barplot(
    plot_means,
    beside = TRUE,
    names.arg = octave_labels,
    col = bar_colours,
    border = NA,
    space = c(0.2, 1.1),
    ylim = c(0, max(plot_means) * 1.55),
    xlab = "Species abundance (octaves)",
    ylab = "Mean number of species",
    las = 1,
    cex.names = 0.92
  )
  
  mtext(
    "B   Mean species abundance distribution",
    side = 3,
    adj = 0,
    line = 0.9,
    font = 2,
    cex = 1.05
  )
  
  legend(
    "topright",
    legend = c(
      "Maximum initial richness",
      "Minimum initial richness",
      paste0(
        "Coalescence mean (",
        n_coalescent_samples,
        " samples)"
      )
    ),
    fill = bar_colours,
    border = NA,
    bty = "n",
    cex = 0.92
  )
  
}





# Create the output directory if needed

output_dir <- file.path("results", "part2")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Save Panel A separately

pdf(
  file.path(output_dir, "panel_a.pdf"),
  width = 7,
  height = 3.8,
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


# Save one combined figure: Panel A above Panel B

pdf(
  file.path(output_dir, "part2_figure.pdf"),
  width = 7,
  height = 7.6,
  pointsize = 12
)

par(mfrow = c(2, 1))
draw_panel_a()
draw_panel_b()

dev.off()


# Save a matching high-resolution image for the report

png(
  file.path(output_dir, "part2_figure.png"),
  width = 7,
  height = 7.6,
  units = "in",
  res = 600,
  pointsize = 12
)

par(mfrow = c(2, 1))
draw_panel_a()
draw_panel_b()

dev.off()

