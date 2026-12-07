# 1. Parameters
# These are exploratory settings for the first local simulation.

# Number of cells along each side: 20 x 20 = 400 cells
grid_size <- 20

# Total number of species
n_species <- 10

# Initial number of plants per species
individuals_per_species <- 40

# Number of simulation periods
n_periods <- 500


seed <- 123

# Dispersal distance scale for the shorter-dispersal group
short_dispersal <- 1.5

# Dispersal distance scale for the longer-dispersal group
long_dispersal <- 2.5

# Number of seeds produced by each surviving plant per period
seeds_per_plant <- 2

# Probability that each plant dies from background mortality per period
death_probability <- 0.1

# Mean number of disturbance events per period
shock_rate <- 0.005

# Fraction of all grid cells cleared by each disturbance
loss_fraction <- 0.4


# Check the parameter values.
# Stop the code if any condition below is FALSE.

stopifnot(
  
  # Grid size must be an integer of at least 2
  grid_size >= 2,
  grid_size == floor(grid_size),
  
  # Species number must be an integer of at least 2
  n_species >= 2,
  n_species == floor(n_species),
  
  # An even species number allows two equally sized dispersal groups
  n_species %% 2 == 0,
  
  # Initial abundance per species must be a positive integer
  individuals_per_species >= 1,
  individuals_per_species == floor(individuals_per_species),
  
  # The initial plants must exactly fill the grid
  n_species * individuals_per_species == grid_size^2,
  
  # Simulation duration must be a positive integer
  n_periods >= 1,
  n_periods == floor(n_periods),
  
  
  short_dispersal > 0,
  long_dispersal > 0,
  
  
  seeds_per_plant >= 1,
  seeds_per_plant == floor(seeds_per_plant),
  
  
  death_probability >= 0,
  death_probability <= 1,
  
  
  shock_rate >= 0,
  
  
  loss_fraction >= 0,
  loss_fraction <= 1
)


# 2. Calculate distances between grid cells

make_distances <- function(grid_size) {
  
  # Create the row and column coordinates of each cell
  coordinates <- expand.grid(
    row = seq_len(grid_size),
    col = seq_len(grid_size)
  )
  
  distances <- matrix(
    0,
    nrow(coordinates),
    nrow(coordinates)
  )
  
  for (i in seq_len(nrow(coordinates))) {
    
    # Calculate row and column distances from cell i
    dr <- abs(coordinates$row - coordinates$row[i])
    dc <- abs(coordinates$col - coordinates$col[i])
    
    # Use the shorter distance across the connected boundaries
    dr <- pmin(dr, grid_size - dr)
    dc <- pmin(dc, grid_size - dc)
    
    # Calculate straight line distance
    distances[i, ] <- sqrt(dr^2 + dc^2)
    
  }
  
  return(distances)
  
}

# 3. Convert distances into seed landing probabilities

make_probabilities <- function(distances, dispersal_scale) {
  
  # Give closer cells higher weights
  weights <- exp(-distances / dispersal_scale)
  
  # Make the probabilities from each starting cell add up to 1
  probabilities <- weights / rowSums(weights)
  
  return(probabilities)
  
}


# 4. Simulate one major disturbance

apply_shock <- function(community, distances, loss_fraction) {
  
  # Randomly choose the disturbance centre
  centre <- sample.int(length(community), 1)
  
  # Rank cells by distance, breaking equal-distance ties randomly
  ordered_cells <- order(
    distances[centre, ],
    runif(length(community))
  )
  
  n_clear <- round(length(community) * loss_fraction)
  cleared_cells <- ordered_cells[seq_len(n_clear)]
  
  # Count removed plants and clear the selected cells
  n_removed <- sum(community[cleared_cells] > 0)
  community[cleared_cells] <- 0L
  
  return(list(
    community = community,
    cleared_cells = cleared_cells,
    centre = centre,
    n_removed = n_removed
  ))
  
}


# 5. Simulate plant death, seed dispersal and establishment

update_plants <- function(
    community,
    probabilities,
    species_group,
    death_probability,
    seeds_per_plant
) {
  
  # Apply the same death probability to all plants
  die <- community > 0 &
    runif(length(community)) < death_probability
  
  community[die] <- 0L
  surviving_cells <- which(community > 0)
  
  if (length(surviving_cells) == 0) {
    return(community)
  }
  
  # Record each seed's parent location and species
  parent_cells <- rep(
    surviving_cells,
    each = seeds_per_plant
  )
  
  parent_species <- community[parent_cells]
  destinations <- integer(length(parent_cells))
  
  # Randomly choose a landing cell for each seed
  for (k in seq_along(parent_cells)) {
    
    group <- species_group[parent_species[k]]
    
    destinations[k] <- sample.int(
      length(community),
      size = 1,
      prob = probabilities[[group]][parent_cells[k], ]
    )
    
  }
  
  # Randomly select one winning seed per landing cell
  arrival_order <- sample.int(length(destinations))
  
  winners <- arrival_order[
    !duplicated(destinations[arrival_order])
  ]
  
  # Allow new plants to establish only in empty cells
  winners <- winners[
    community[destinations[winners]] == 0
  ]
  
  community[destinations[winners]] <-
    parent_species[winners]
  
  return(community)
  
}



