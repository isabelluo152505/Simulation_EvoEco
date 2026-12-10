# 1. Parameters
# These are exploratory settings for the local simulation.
# One period represents one model generation.

# Number of cells along each side: 20 x 20 = 400 cells
grid_size <- 20

# Total number of species
n_species <- 100

# Initial number of plants per species
individuals_per_species <- grid_size^2 / n_species

# Number of model generations
n_periods <- 500

# Random number seed
seed <- 2026

# Dispersal scales for the two groups
short_dispersal <- 1.5
long_dispersal <- 2.5

# Seeds produced by each surviving plant per generation
seeds_per_plant <- 2

# Background mortality probability per generation
death_probability <- 0.1

# Mean number of disturbances per generation for the whole map
shock_rate <- 0.005

# Fraction of all cells cleared by each disturbance
loss_fraction <- 0.4

# Waiting time for seeds arriving in restricted cells
L <- 2

# Success probability after the waiting time
p_g <- 0.15

# Recovery target relative to the same area's pre-disturbance plant count
recovery_threshold <- 0.8


# Check the parameter values

stopifnot(
  
  grid_size >= 2,
  grid_size == floor(grid_size),
  
  n_species >= 2,
  n_species == floor(n_species),
  n_species %% 2 == 0,
  
  individuals_per_species >= 1,
  individuals_per_species == floor(individuals_per_species),
  
  n_species * individuals_per_species == grid_size^2,
  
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
  loss_fraction <= 1,
  
  L >= 0,
  L == floor(L),
  
  p_g >= 0,
  p_g <= 1,
  
  recovery_threshold > 0,
  recovery_threshold <= 1
  
)


# 2. Store distances for relative positions
# Avoid storing a distance matrix for every pair of cells.

make_distances <- function(grid_size) {
  
  offsets <- expand.grid(
    row = 0:(grid_size - 1),
    col = 0:(grid_size - 1)
  )
  
  dr <- pmin(
    offsets$row,
    grid_size - offsets$row
  )
  
  dc <- pmin(
    offsets$col,
    grid_size - offsets$col
  )
  
  return(list(
    grid_size = grid_size,
    row_shift = offsets$row,
    col_shift = offsets$col,
    distance = sqrt(dr^2 + dc^2)
  ))
  
}


# 3. Convert relative distances into seed landing probabilities

make_probabilities <- function(distances, dispersal_scale) {
  
  weights <- exp(
    -distances$distance / dispersal_scale
  )
  
  return(list(
    grid_size = distances$grid_size,
    row_shift = distances$row_shift,
    col_shift = distances$col_shift,
    probability = weights / sum(weights)
  ))
  
}


# Draw relative movements and translate them from each parent

draw_destinations <- function(
    parent_cells,
    parent_species,
    probabilities,
    species_group
) {
  
  destinations <- integer(length(parent_cells))
  
  for (group in seq_along(probabilities)) {
    
    selected <- which(
      species_group[parent_species] == group
    )
    
    if (length(selected) == 0) {
      next
    }
    
    kernel <- probabilities[[group]]
    
    # Existing small tests use ordinary probability matrices.
    if (is.matrix(kernel)) {
      
      for (k in selected) {
        
        destinations[k] <- sample.int(
          ncol(kernel),
          size = 1,
          prob = kernel[parent_cells[k], ]
        )
        
      }
      
    } else {
      
      # Sample a movement for every seed in this dispersal group.
      movements <- sample.int(
        length(kernel$probability),
        size = length(selected),
        replace = TRUE,
        prob = kernel$probability
      )
      
      side <- kernel$grid_size
      
      # Convert parent cell numbers to coordinates starting at zero.
      parent_row <- (parent_cells[selected] - 1) %% side
      parent_col <- (parent_cells[selected] - 1) %/% side
      
      # Move from each parent, wrapping across the connected boundaries.
      landing_row <- (
        parent_row + kernel$row_shift[movements]
      ) %% side
      
      landing_col <- (
        parent_col + kernel$col_shift[movements]
      ) %% side
      
      # Convert landing coordinates back to cell numbers.
      destinations[selected] <- 1 +
        landing_row +
        landing_col * side
      
    }
    
  }
  
  return(destinations)
  
}


# 4. Simulate one major disturbance

apply_shock <- function(community, distances, loss_fraction) {
  
  centre <- sample.int(
    length(community),
    size = 1
  )
  
  side <- distances$grid_size
  
  centre_row <- (centre - 1) %% side
  centre_col <- (centre - 1) %/% side
  
  # Translate relative positions from the disturbance centre.
  cells <- 1 +
    (centre_row + distances$row_shift) %% side +
    ((centre_col + distances$col_shift) %% side) * side
  
  # Arrange the distances in actual cell order.
  distance_from_centre <- numeric(length(community))
  
  distance_from_centre[cells] <- distances$distance
  
  ordered_cells <- order(
    distance_from_centre,
    runif(length(community))
  )
  
  n_clear <- round(
    length(community) * loss_fraction
  )
  
  cleared_cells <- ordered_cells[
    seq_len(n_clear)
  ]
  
  n_removed <- sum(
    community[cleared_cells] > 0
  )
  
  community[cleared_cells] <- 0L
  
  return(list(
    community = community,
    cleared_cells = cleared_cells,
    centre = centre,
    n_removed = n_removed
  ))
  
}


# 5. Ordinary plant death, seed dispersal and establishment
# Used when there are no active restrictions or waiting seeds

update_plants <- function(
    community,
    probabilities,
    species_group,
    death_probability,
    seeds_per_plant
) {
  
  # Background mortality applies to all plants
  die <- community > 0 &
    runif(length(community)) < death_probability
  
  community[die] <- 0L
  surviving_cells <- which(community > 0)
  
  if (length(surviving_cells) == 0) {
    return(community)
  }
  
  # Select all parents before any new plants establish
  parent_cells <- rep(
    surviving_cells,
    each = seeds_per_plant
  )
  
  parent_species <- community[parent_cells]
  
  # Draw seed destinations using relative movements
  destinations <- draw_destinations(
    parent_cells,
    parent_species,
    probabilities,
    species_group
  )
  
  # Randomly choose one winning seed per landing cell
  arrival_order <- sample.int(length(destinations))
  
  winners <- arrival_order[
    !duplicated(destinations[arrival_order])
  ]
  
  # Seeds can establish only in empty cells
  winners <- winners[
    community[destinations[winners]] == 0
  ]
  
  community[destinations[winners]] <-
    parent_species[winners]
  
  return(community)
  
}


# 6. Waiting seeds and establishment in disturbed areas

# Create an empty table for waiting seeds
empty_seeds <- function() {
  
  return(data.frame(
    cell = integer(0),
    species = integer(0),
    landed = integer(0),
    due = integer(0)
  ))
  
}


update_plants_recovery <- function(
    community,
    pending_seeds,
    generation,
    probabilities,
    species_group,
    death_probability,
    seeds_per_plant,
    disturbed,
    L,
    p_g
) {
  
  # Apply background mortality everywhere
  die <- community > 0 &
    runif(length(community)) < death_probability
  
  community[die] <- 0L
  
  # Waiting seeds are retained only in empty cells
  pending_seeds <- pending_seeds[
    community[pending_seeds$cell] == 0,
    ,
    drop = FALSE
  ]
  
  # Select all parents before any new plants establish
  parent_cells <- rep(
    which(community > 0),
    each = seeds_per_plant
  )
  
  parent_species <- community[parent_cells]
  
  # Draw seed destinations using relative movements
  destinations <- draw_destinations(
    parent_cells,
    parent_species,
    probabilities,
    species_group
  )
  
  # Only seeds landing in empty cells can proceed
  on_empty <- community[destinations] == 0
  
  # New arrivals in restricted cells must wait
  delayed <- on_empty & disturbed[destinations]
  
  pending_seeds <- rbind(
    pending_seeds,
    data.frame(
      cell = destinations[delayed],
      species = parent_species[delayed],
      landed = rep(generation, sum(delayed)),
      due = rep(generation + L, sum(delayed))
    )
  )
  
  # A seed landing in generation 10 attempts establishment in generation 12
  ready <- pending_seeds$due == generation
  
  candidates <- pending_seeds[
    ready,
    ,
    drop = FALSE
  ]
  
  # Each ready seed gets one Bernoulli attempt
  success <- runif(nrow(candidates)) < p_g
  
  candidates <- candidates[
    success,
    ,
    drop = FALSE
  ]
  
  # New arrivals outside restricted cells establish using the ordinary rule
  immediate <- which(
    on_empty & !disturbed[destinations]
  )
  
  # Immediate arrivals and successful waiting seeds compete together
  lottery <- data.frame(
    cell = c(
      destinations[immediate],
      candidates$cell
    ),
    species = c(
      parent_species[immediate],
      candidates$species
    ),
    delayed = c(
      rep(FALSE, length(immediate)),
      rep(TRUE, nrow(candidates))
    )
  )
  
  # Add at most one plant per empty cell
  n_established <- 0L
  
  if (nrow(lottery) > 0) {
    
    arrival_order <- sample.int(nrow(lottery))
    
    winners <- arrival_order[
      !duplicated(lottery$cell[arrival_order])
    ]
    
    community[lottery$cell[winners]] <-
      lottery$species[winners]
    
    n_established <- sum(
      lottery$delayed[winners]
    )
    
  }
  
  # Remove all seeds that have made their attempt
  # Failed seeds do not get another attempt
  pending_seeds <- pending_seeds[
    !ready,
    ,
    drop = FALSE
  ]
  
  # Remove waiting seeds in cells that have become occupied
  pending_seeds <- pending_seeds[
    community[pending_seeds$cell] == 0,
    ,
    drop = FALSE
  ]
  
  # Seeds already waiting keep their original due date and success probability
  # even if the area's restrictions are subsequently removed
  
  return(list(
    community = community,
    pending_seeds = pending_seeds,
    n_attempted = sum(ready),
    n_successful = nrow(candidates),
    n_established = n_established
  ))
  
}


# 7. Track disturbed areas and check recovery

active_disturbance_cells <- function(events, n_cells) {
  
  disturbed <- rep(FALSE, n_cells)
  
  for (event in events) {
    
    # A cell remains restricted if any active event includes it
    if (event$active) {
      disturbed[event$cells] <- TRUE
    }
    
  }
  
  return(disturbed)
  
}


check_recovery <- function(
    events,
    community,
    generation,
    recovery_threshold
) {
  
  for (i in seq_along(events)) {
    
    event <- events[[i]]
    
    n_occupied <- sum(
      community[event$cells] > 0
    )
    
    event$generation_history <- c(
      event$generation_history,
      generation
    )
    
    event$occupancy_history <- c(
      event$occupancy_history,
      n_occupied
    )
    
    # The target uses the same area's plant count immediately before clearing
    target <- ceiling(
      recovery_threshold * event$baseline_occupied
    )
    
    if (event$active && n_occupied >= target) {
      
      event$active <- FALSE
      event$recovery_generation <- generation
      event$recovery_occupied <- n_occupied
      
    }
    
    # Once recovered, ordinary fluctuations do not reactivate this event
    events[[i]] <- event
    
  }
  
  return(events)
  
}


# 8. Run the complete local simulation

simulate_community <- function(seed) {
  
  set.seed(seed)
  
  n_cells <- grid_size^2
  
  # Species 1-50 are shorter dispersers; species 51-100 are longer dispersers
  species_group <- rep(
    1:2,
    each = n_species / 2
  )
  
  short_species <- which(species_group == 1)
  long_species <- which(species_group == 2)
  
  distances <- make_distances(grid_size)
  
  probabilities <- list(
    make_probabilities(distances, short_dispersal),
    make_probabilities(distances, long_dispersal)
  )
  
  # Randomly place the initial plants
  community <- sample(
    rep(
      seq_len(n_species),
      each = individuals_per_species
    )
  )
  
  initial_community <- community
  
  pending_seeds <- empty_seeds()
  events <- list()
  
  # Save the cell-level state at generation 0 and after every generation
  community_history <- matrix(
    0L,
    n_periods + 1L,
    n_cells
  )
  
  community_history[1, ] <- community
  
  # Save each species' plant count
  species_counts <- matrix(
    0L,
    n_periods + 1L,
    n_species
  )
  
  species_counts[1, ] <- tabulate(
    community,
    nbins = n_species
  )
  
  colnames(species_counts) <- paste0(
    "species_",
    seq_len(n_species)
  )
  
  shock_counts <- integer(n_periods)
  restricted_cells <- integer(n_periods)
  
  seed_history <- matrix(
    0L,
    n_periods,
    4,
    dimnames = list(
      NULL,
      c("attempted", "successful", "established", "pending")
    )
  )
  
  for (t in seq_len(n_periods)) {
    
    # Restrictions removed at the previous generation's end
    # no longer apply to new arrivals in this generation
    disturbed <- active_disturbance_cells(
      events,
      n_cells
    )
    
    # Draw the number of disturbances for the whole map
    n_shocks <- rpois(
      1,
      lambda = shock_rate
    )
    
    shock_counts[t] <- n_shocks
    
    # Apply all disturbances before the ordinary plant update
    for (event in seq_len(n_shocks)) {
      
      community_before <- community
      
      shock <- apply_shock(
        community,
        distances,
        loss_fraction
      )
      
      community <- shock$community
      
      events[[length(events) + 1L]] <- list(
        
        # Start of update t corresponds to time t - 1
        shock_time = t - 1L,
        update = t,
        
        centre = shock$centre,
        cells = shock$cleared_cells,
        
        baseline_occupied = shock$n_removed,
        
        target_occupied = ceiling(
          recovery_threshold * shock$n_removed
        ),
        
        # An already empty area has no pre-disturbance plants to recover
        active = shock$n_removed > 0,
        
        recovery_generation = NA_integer_,
        recovery_occupied = NA_integer_,
        
        generation_history = integer(0),
        occupancy_history = integer(0),
        
        community_before = community_before,
        community_after = community
        
      )
      
      # A new disturbance destroys waiting seeds inside its footprint
      pending_seeds <- pending_seeds[
        !pending_seeds$cell %in% shock$cleared_cells,
        ,
        drop = FALSE
      ]
      
      # Older active events still restrict overlapping cells
      disturbed <- active_disturbance_cells(
        events,
        n_cells
      )
      
    }
    
    restricted_cells[t] <- sum(disturbed)
    
    if (!any(disturbed) && nrow(pending_seeds) == 0) {
      
      # Use the original update when no restrictions or waiting seeds remain
      community <- update_plants(
        community,
        probabilities,
        species_group,
        death_probability,
        seeds_per_plant
      )
      
    } else {
      
      updated <- update_plants_recovery(
        community,
        pending_seeds,
        t,
        probabilities,
        species_group,
        death_probability,
        seeds_per_plant,
        disturbed,
        L,
        p_g
      )
      
      community <- updated$community
      pending_seeds <- updated$pending_seeds
      
      seed_history[t, ] <- c(
        updated$n_attempted,
        updated$n_successful,
        updated$n_established,
        nrow(pending_seeds)
      )
      
    }
    
    # Check recovery at the end of this generation
    # Release affects NEW arrivals from the next generation
    events <- check_recovery(
      events,
      community,
      t,
      recovery_threshold
    )
    
    community_history[t + 1L, ] <- community
    
    species_counts[t + 1L, ] <- tabulate(
      community,
      nbins = n_species
    )
    
  }
  
  
  # Summarise plant numbers and species numbers
  
  total_plants <- rowSums(species_counts)
  
  short_plants <- rowSums(
    species_counts[, short_species, drop = FALSE]
  )
  
  long_plants <- rowSums(
    species_counts[, long_species, drop = FALSE]
  )
  
  time_series <- data.frame(
    
    generation = 0:n_periods,
    
    total_plants = total_plants,
    short_plants = short_plants,
    long_plants = long_plants,
    
    occupancy_percent =
      100 * total_plants / n_cells,
    
    short_occupancy_percent =
      100 * short_plants / n_cells,
    
    long_occupancy_percent =
      100 * long_plants / n_cells,
    
    total_species =
      rowSums(species_counts > 0),
    
    short_species = rowSums(
      species_counts[, short_species, drop = FALSE] > 0
    ),
    
    long_species = rowSums(
      species_counts[, long_species, drop = FALSE] > 0
    )
    
  )
  
  
  # Record the parameters used in this run
  
  parameters <- list(
    grid_size = grid_size,
    n_species = n_species,
    individuals_per_species = individuals_per_species,
    n_periods = n_periods,
    seed = seed,
    short_dispersal = short_dispersal,
    long_dispersal = long_dispersal,
    seeds_per_plant = seeds_per_plant,
    death_probability = death_probability,
    shock_rate = shock_rate,
    loss_fraction = loss_fraction,
    L = L,
    p_g = p_g,
    recovery_threshold = recovery_threshold
  )
  
  
  return(list(
    parameters = parameters,
    initial_community = initial_community,
    final_community = community,
    community_history = community_history,
    species_counts = species_counts,
    time_series = time_series,
    shock_counts = shock_counts,
    events = events,
    restricted_cells = restricted_cells,
    seed_history = seed_history,
    pending_seeds = pending_seeds,
    disturbed = active_disturbance_cells(events, n_cells)
  ))
  
}

if (Sys.getenv("PART3_HPC") != "1") {

# 9. Run once locally and save the results
# Final plotting will be decided later

result <- simulate_community(seed)

output_dir <- file.path(
  "results",
  "part3"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

output_file <- file.path(
  output_dir,
  paste0("part3_local_seed", seed, ".rda")
)

save(
  result,
  file = output_file
)

cat("Local simulation completed.\n")

cat(
  "Disturbance events:",
  sum(result$shock_counts),
  "\n"
)

cat(
  "Saved to:",
  output_file,
  "\n"
)



# 10. Preview Panel A and Panel B in RStudio's Plots pane

# Close external plotting windows
graphics.off()


# Use the parameters stored with this simulation
n_species_plot <- result$parameters$n_species
n_cells_plot <- result$parameters$grid_size^2
n_periods_plot <- result$parameters$n_periods

short_species <- seq_len(n_species_plot / 2)

long_species <- seq.int(
  n_species_plot / 2 + 1,
  n_species_plot
)


# Include the state immediately after each disturbance
# This makes the sudden drops visible at the correct time

plot_time <- 0

plot_counts <- result$species_counts[
  1,
  ,
  drop = FALSE
]

for (t in seq_len(n_periods_plot)) {
  
  for (event in result$events) {
    
    if (event$update == t) {
      
      plot_time <- c(
        plot_time,
        event$shock_time
      )
      
      plot_counts <- rbind(
        plot_counts,
        tabulate(
          event$community_after,
          nbins = n_species_plot
        )
      )
      
    }
    
  }
  
  # Add the state at the end of the generation
  plot_time <- c(plot_time, t)
  
  plot_counts <- rbind(
    plot_counts,
    result$species_counts[t + 1, ]
  )
  
}


# Calculate plant cover as a percentage of the whole map

total_cover <- 100 *
  rowSums(plot_counts) / n_cells_plot

short_cover <- 100 *
  rowSums(
    plot_counts[, short_species, drop = FALSE]
  ) / n_cells_plot

long_cover <- 100 *
  rowSums(
    plot_counts[, long_species, drop = FALSE]
  ) / n_cells_plot


# Count species represented by at least one living plant
# Waiting seeds are not included

total_richness <- rowSums(plot_counts > 0)

short_richness <- rowSums(
  plot_counts[, short_species, drop = FALSE] > 0
)

long_richness <- rowSums(
  plot_counts[, long_species, drop = FALSE] > 0
)


# Extract disturbance times

shock_times <- vapply(
  result$events,
  function(event) event$shock_time,
  numeric(1)
)


# Show one figure at a time in the Plots pane

par(
  mfrow = c(1, 1),
  mar = c(5, 5, 3.5, 1.5),
  mgp = c(3, 0.8, 0),
  las = 1,
  cex = 1.1
)


# Panel A: plant cover

par(
  mfrow = c(1, 1),
  mar = c(5, 5, 7, 1.5),
  mgp = c(3, 0.8, 0),
  las = 1,
  cex = 1.1
)

plot(
  plot_time,
  total_cover,
  type = "n",
  xlim = c(0, n_periods_plot),
  ylim = c(0, 100),
  xlab = "Generation",
  ylab = "Occupied cells (%)",
  main = "",
  bty = "l"
)

if (length(shock_times) > 0) {
  
  abline(
    v = unique(shock_times),
    col = "grey65",
    lty = 3,
    lwd = 1
  )
  
}

lines(
  plot_time,
  total_cover,
  col = "black",
  lwd = 2.2
)

lines(
  plot_time,
  short_cover,
  col = "blue",
  lwd = 2
)

lines(
  plot_time,
  long_cover,
  col = "red",
  lwd = 2
)

# Place the legend above the plotting area
legend(
  x = mean(par("usr")[1:2]),
  y = par("usr")[4] + 0.04 * diff(par("usr")[3:4]),
  xjust = 0.5,
  yjust = 0,
  legend = c(
    "All plants",
    "Shorter dispersal",
    "Longer dispersal",
    "Disturbance"
  ),
  col = c("black", "blue", "red", "grey65"),
  lty = c(1, 1, 1, 3),
  lwd = c(2.2, 2, 2, 1),
  ncol = 2,
  bty = "n",
  cex = 0.85,
  xpd = NA
)

mtext(
  "Panel A: Plant cover",
  side = 3,
  line = 5,
  font = 2,
  cex = 1.2
)


# Panel B: living species

par(
  mfrow = c(1, 1),
  mar = c(5, 5, 7, 1.5),
  mgp = c(3, 0.8, 0),
  las = 1,
  cex = 1.1
)

plot(
  plot_time,
  total_richness,
  type = "n",
  xlim = c(0, n_periods_plot),
  ylim = c(0, n_species_plot),
  xlab = "Generation",
  ylab = "Number of species",
  main = "",
  bty = "l",
  yaxt = "n"
)

axis(
  side = 2,
  at = pretty(c(0, n_species_plot)),
  las = 1
)

if (length(shock_times) > 0) {
  
  abline(
    v = unique(shock_times),
    col = "grey65",
    lty = 3,
    lwd = 1
  )
  
}

lines(
  plot_time,
  total_richness,
  type = "s",
  col = "black",
  lwd = 2.2
)

lines(
  plot_time,
  short_richness,
  type = "s",
  col = "blue",
  lwd = 2
)

lines(
  plot_time,
  long_richness,
  type = "s",
  col = "red",
  lwd = 2,
  lty = 2
)

# Place the legend above the plotting area
legend(
  x = mean(par("usr")[1:2]),
  y = par("usr")[4] + 0.04 * diff(par("usr")[3:4]),
  xjust = 0.5,
  yjust = 0,
  legend = c(
    "All species",
    "Shorter dispersal",
    "Longer dispersal",
    "Disturbance"
  ),
  col = c("black", "blue", "red", "grey65"),
  lty = c(1, 1, 2, 3),
  lwd = c(2.2, 2, 2, 1),
  ncol = 2,
  bty = "n",
  cex = 0.85,
  xpd = NA
)

mtext(
  "Panel B: Living species",
  side = 3,
  line = 5,
  font = 2,
  cex = 1.2
)

}


