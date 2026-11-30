# Part 2 - Neutral community model

J <- 100
n_generations <- 200
nu <- 0.1
seed <- 123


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


# Start with maximum species richness

set.seed(seed)

community <- 1:J
next_species_id <- max(community) + 1

richness_high <- numeric(n_generations + 1)
richness_high[1] <- species_richness(community)

for (g in 1:n_generations) {
  
  generation_result <- neutral_generation(
    community,
    nu,
    next_species_id
  )
  
  community <- generation_result$community
  next_species_id <- generation_result$next_species_id
  
  richness_high[g + 1] <- species_richness(community)
  
}


# Repeat from minimum species richness

community <- rep(1, J)
next_species_id <- max(community) + 1

richness_low <- numeric(n_generations + 1)
richness_low[1] <- species_richness(community)

for (g in 1:n_generations) {
  
  generation_result <- neutral_generation(
    community,
    nu,
    next_species_id
  )
  
  community <- generation_result$community
  next_species_id <- generation_result$next_species_id
  
  richness_low[g + 1] <- species_richness(community)
  
}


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
