# Part 2 - Neutral community model

J <- 100
n_generations <- 200
nu <- 0.1
seed <- 123
burn_in <- 100


# Check that the sampling period is valid

stopifnot(
  n_generations >= 1,
  n_generations == floor(n_generations),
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


par(
  mfrow = c(1, 1),
  mar = c(5, 5, 4, 2),
  pty = "m"
)

plot(
  0:n_generations,
  richness_high,
  type = "l",
  col = "blue",
  lwd = 2,
  xlim = c(0, n_generations),
  ylim = c(0, J),
  xlab = "Generation",
  ylab = "Species richness",
  main = "Species richness through time",
  bty = "l",
  las = 1
)

lines(
  0:n_generations,
  richness_low,
  col = "red",
  lwd = 2
)

legend(
  "topright",
  legend = c(
    "Maximum initial richness",
    "Minimum initial richness"
  ),
  col = c("blue", "red"),
  lty = c(1, 1),
  lwd = c(2, 2),
  bty = "n",
  cex = 0.85
)


community_example <- c(1, 1, 2, 3, 3, 3)
table(community_example)

abundances <- as.numeric(table(community_example))
abundances

octave_1 <- sum(abundances == 1)

octave_2 <- sum(abundances >= 2 & abundances < 4)

octave_3 <- sum(abundances >= 4 & abundances < 8)

c(octave_1, octave_2, octave_3)

species_octaves(community_example)



# Prepare the abundance-group labels

n_octaves <- length(mean_octaves_high)

lower_bounds <- 2^(0:(n_octaves - 1))
upper_bounds <- lower_bounds * 2 - 1

octave_labels <- paste0(lower_bounds, "-", upper_bounds)
octave_labels[1] <- "1"


# Combine the mean counts for the two initial conditions

octave_means <- rbind(
  mean_octaves_high,
  mean_octaves_low
)


# Panel B - Mean species abundance distribution

# Panel B - Mean species abundance distribution

par(
  mfrow = c(1, 1),
  mar = c(5, 5, 4, 2),
  pty = "m"
)

bar_positions <- barplot(
  octave_means,
  beside = TRUE,
  names.arg = octave_labels,
  col = c("blue", "red"),
  border = NA,
  ylim = c(0, max(octave_means) * 1.25),
  xlab = "Species abundance (octaves)",
  ylab = "Mean number of species",
  main = "Mean species abundance distribution",
  las = 1,
  cex.names = 0.85
)

text(
  x = as.vector(bar_positions),
  y = as.vector(octave_means),
  labels = formatC(
    as.vector(octave_means),
    format = "f",
    digits = 2
  ),
  pos = 3,
  offset = 0.5,
  cex = 0.75
)

legend(
  "topright",
  legend = c(
    "Maximum initial richness",
    "Minimum initial richness"
  ),
  fill = c("blue", "red"),
  bty = "n",
  cex = 0.85
)

