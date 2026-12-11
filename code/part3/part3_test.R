# Part 3 - Tests of disturbance and recovery rules
# Run part3_disturbance.R before running this file.
# Load the model and generate a fresh local result for testing
Sys.unsetenv("PART3_HPC")
source("code/part3/part3_disturbance.R")

stopifnot(
  exists("make_distances"),
  exists("apply_shock"),
  exists("update_plants_recovery"),
  exists("active_disturbance_cells"),
  exists("check_recovery"),
  exists("simulate_community"),
  exists("result")
)


# Check the initial conditions of the actual local simulation

stopifnot(
  is.list(result$parameters),
  length(result$parameters$n_species) == 1,
  result$parameters$n_species == 100
)

test_initial_cells <- result$parameters$grid_size^2

test_initial_per_species <- test_initial_cells / 100

test_initial_counts <- tabulate(
  result$initial_community,
  nbins = 100
)

stopifnot(
  
  # The initial plants fill the grid
  length(result$initial_community) == test_initial_cells,
  all(result$initial_community %in% 1:100),
  
  # Every species starts with the same number of plants
  result$parameters$individuals_per_species ==
    test_initial_per_species,
  
  all(test_initial_counts == test_initial_per_species),
  
  # The two dispersal groups start with equal numbers of plants
  sum(test_initial_counts[1:50]) == test_initial_cells / 2,
  sum(test_initial_counts[51:100]) == test_initial_cells / 2,
  
  # The saved counts include all 100 species
  ncol(result$species_counts) == 100
  
)

cat("Passed: the local simulation starts with 100 equally abundant species and two equally sized dispersal groups.\n")


# 1. Check the disturbance footprint and removed plants

test_distances <- make_distances(20)

# A full 400-cell map with 100 species and four plants per species
test_full_map <- rep(1:100, each = 4)

set.seed(123)

test_shock <- apply_shock(
  test_full_map,
  test_distances,
  loss_fraction = 0.4
)

test_outside <- setdiff(
  1:400,
  test_shock$cleared_cells
)

stopifnot(
  
  # Exactly 40% of the 400 cells are cleared
  length(test_shock$cleared_cells) == 160,
  
  # No cell is selected more than once
  anyDuplicated(test_shock$cleared_cells) == 0,
  
  # The centre belongs to the cleared area
  test_shock$centre %in% test_shock$cleared_cells,
  
  # Selected cells are empty afterwards
  all(test_shock$community[test_shock$cleared_cells] == 0),
  
  # Plants outside the footprint remain unchanged
  identical(
    test_shock$community[test_outside],
    test_full_map[test_outside]
  ),
  
  test_shock$n_removed == 160
  
)

# Independently calculate distances from the selected centre.

test_coordinates <- expand.grid(
  row = 1:20,
  col = 1:20
)

test_dr <- abs(
  test_coordinates$row -
    test_coordinates$row[test_shock$centre]
)

test_dc <- abs(
  test_coordinates$col -
    test_coordinates$col[test_shock$centre]
)

test_distance_from_centre <- sqrt(
  pmin(test_dr, 20 - test_dr)^2 +
    pmin(test_dc, 20 - test_dc)^2
)

stopifnot(
  max(
    test_distance_from_centre[
      test_shock$cleared_cells
    ]
  ) <=
    min(
      test_distance_from_centre[
        test_outside
      ]
    )
)


cat("Passed: a disturbance clears the nearest 40% and preserves plants outside.\n")


# 2. Count only plants that existed before clearing

test_partly_empty <- test_full_map

test_partly_empty[
  seq(1, 400, by = 2)
] <- 0L

test_partial_shock <- apply_shock(
  test_partly_empty,
  test_distances,
  loss_fraction = 0.4
)

stopifnot(
  
  test_partial_shock$n_removed ==
    sum(
      test_partly_empty[
        test_partial_shock$cleared_cells
      ] > 0
    ),
  
  sum(test_partly_empty > 0) -
    sum(test_partial_shock$community > 0) ==
    test_partial_shock$n_removed
  
)

cat("Passed: the recorded baseline excludes cells that were already empty.\n")


# 3. Check the clearing endpoints

test_no_clearing <- apply_shock(
  test_full_map,
  test_distances,
  0
)

test_full_clearing <- apply_shock(
  test_full_map,
  test_distances,
  1
)

stopifnot(
  
  identical(
    test_no_clearing$community,
    test_full_map
  ),
  
  length(test_no_clearing$cleared_cells) == 0,
  test_no_clearing$n_removed == 0,
  
  all(test_full_clearing$community == 0),
  length(test_full_clearing$cleared_cells) == 400,
  test_full_clearing$n_removed == 400
  
)

cat("Passed: clearing fractions of 0 and 1 work correctly.\n")


# 4. Prepare a small test map for seed establishment
# All 16 cells are initially empty.

test_community <- integer(16)

test_probabilities <- list(
  matrix(1 / 16, 16, 16),
  matrix(1 / 16, 16, 16)
)

test_species_group <- c(1, 2)
test_disturbed <- rep(TRUE, 16)

# One seed landed in cell 5 in generation 10.
# With a two-generation wait, it is due in generation 12.
test_seed <- data.frame(
  cell = 5L,
  species = 1L,
  landed = 10L,
  due = 12L
)


# 5. The seed must not establish before its waiting time ends

test_before_due <- update_plants_recovery(
  community = test_community,
  pending_seeds = test_seed,
  generation = 11,
  probabilities = test_probabilities,
  species_group = test_species_group,
  death_probability = 0,
  seeds_per_plant = 2,
  disturbed = test_disturbed,
  L = 2,
  p_g = 0.15
)

stopifnot(
  all(test_before_due$community == 0),
  test_before_due$n_attempted == 0,
  nrow(test_before_due$pending_seeds) == 1
)

cat("Passed: seeds cannot establish before the waiting time ends.\n")


# 6. With p_g = 0, a ready seed must fail
# The failed seed must leave the waiting list.

test_failure <- update_plants_recovery(
  community = test_community,
  pending_seeds = test_seed,
  generation = 12,
  probabilities = test_probabilities,
  species_group = test_species_group,
  death_probability = 0,
  seeds_per_plant = 2,
  disturbed = test_disturbed,
  L = 2,
  p_g = 0
)

stopifnot(
  test_failure$n_attempted == 1,
  test_failure$n_successful == 0,
  all(test_failure$community == 0),
  nrow(test_failure$pending_seeds) == 0
)

cat("Passed: p_g = 0 prevents establishment and removes failed seeds.\n")


# 7. With p_g = 1, a ready seed must pass
# There is no competing seed in this test.

test_success <- update_plants_recovery(
  community = test_community,
  pending_seeds = test_seed,
  generation = 12,
  probabilities = test_probabilities,
  species_group = test_species_group,
  death_probability = 0,
  seeds_per_plant = 2,
  disturbed = test_disturbed,
  L = 2,
  p_g = 1
)

stopifnot(
  test_success$n_attempted == 1,
  test_success$n_successful == 1,
  test_success$n_established == 1,
  test_success$community[5] == 1,
  sum(test_success$community > 0) == 1,
  nrow(test_success$pending_seeds) == 0
)

cat("Passed: p_g = 1 allows a ready seed to establish.\n")


# 8. Seeds already waiting must keep their waiting time
# even when the area is no longer restricted.

test_after_release <- update_plants_recovery(
  community = test_community,
  pending_seeds = test_seed,
  generation = 11,
  probabilities = test_probabilities,
  species_group = test_species_group,
  death_probability = 0,
  seeds_per_plant = 2,
  disturbed = rep(FALSE, 16),
  L = 2,
  p_g = 1
)

stopifnot(
  all(test_after_release$community == 0),
  test_after_release$n_attempted == 0,
  nrow(test_after_release$pending_seeds) == 1,
  test_after_release$pending_seeds$due == 12
)

cat("Passed: existing waiting seeds retain their original due date.\n")


# 9. Two successful seeds in one cell can produce only one plant

test_competing_seeds <- rbind(
  test_seed,
  data.frame(
    cell = 5L,
    species = 2L,
    landed = 10L,
    due = 12L
  )
)

set.seed(123)

test_competition <- update_plants_recovery(
  community = test_community,
  pending_seeds = test_competing_seeds,
  generation = 12,
  probabilities = test_probabilities,
  species_group = test_species_group,
  death_probability = 0,
  seeds_per_plant = 2,
  disturbed = test_disturbed,
  L = 2,
  p_g = 1
)

stopifnot(
  test_competition$n_successful == 2,
  test_competition$n_established == 1,
  sum(test_competition$community > 0) == 1,
  test_competition$community[5] %in% c(1, 2)
)

cat("Passed: only one plant establishes per cell.\n")


# 10. Prepare a disturbance with 10 plants before clearing
# Its footprint contains 16 cells, but its recovery target is 8 plants.

test_event <- list(
  cells = 1:16,
  baseline_occupied = 10,
  active = TRUE,
  recovery_generation = NA_integer_,
  recovery_occupied = NA_integer_,
  generation_history = integer(0),
  occupancy_history = integer(0)
)


# 11. Seven plants are below the recovery target

test_seven_plants <- c(
  rep(1L, 7),
  integer(9)
)

test_below_target <- check_recovery(
  events = list(test_event),
  community = test_seven_plants,
  generation = 20,
  recovery_threshold = 0.8
)

stopifnot(
  test_below_target[[1]]$active,
  is.na(test_below_target[[1]]$recovery_generation)
)

cat("Passed: restrictions remain below 80% recovery.\n")


# 12. Eight plants meet the recovery target

test_eight_plants <- c(
  rep(1L, 8),
  integer(8)
)

test_at_target <- check_recovery(
  events = test_below_target,
  community = test_eight_plants,
  generation = 21,
  recovery_threshold = 0.8
)

stopifnot(
  !test_at_target[[1]]$active,
  test_at_target[[1]]$recovery_generation == 21,
  test_at_target[[1]]$recovery_occupied == 8
)

cat("Passed: reaching 80% marks the disturbance as recovered.\n")


# 13. Ordinary later losses must not reactivate a recovered event

test_later_loss <- check_recovery(
  events = test_at_target,
  community = integer(16),
  generation = 22,
  recovery_threshold = 0.8
)

stopifnot(
  !test_later_loss[[1]]$active,
  test_later_loss[[1]]$recovery_generation == 21
)

cat("Passed: recovered events do not reactivate after ordinary losses.\n")


# 14. An overlapping active event keeps its cells restricted

test_event_one <- test_event
test_event_one$cells <- 1:5
test_event_one$active <- FALSE

test_event_two <- test_event
test_event_two$cells <- 4:9
test_event_two$active <- TRUE

test_active_cells <- active_disturbance_cells(
  events = list(test_event_one, test_event_two),
  n_cells = 16
)

stopifnot(
  identical(which(test_active_cells), 4:9)
)

cat("Passed: overlapping active disturbances retain their restrictions.\n")


# 15. Prepare an isolated environment for short simulation tests
# Changes here do not change the real model parameters.

test_environment <- new.env(
  parent = environment(simulate_community)
)

test_environment$grid_size <- 4
test_environment$n_species <- 2
test_environment$individuals_per_species <- 8
test_environment$n_periods <- 5

test_environment$short_dispersal <- 1.5
test_environment$long_dispersal <- 2.5

test_environment$seeds_per_plant <- 2
test_environment$death_probability <- 0
test_environment$shock_rate <- 0
test_environment$loss_fraction <- 0.4

test_environment$L <- 2
test_environment$p_g <- 1
test_environment$recovery_threshold <- 0.8

# Copy the simulation function and give the copy the test settings
test_simulate <- simulate_community

environment(test_simulate) <- test_environment


# 16. Check the Poisson calls in the simulation loop
# Record the arguments and call R's actual Poisson generator.

test_environment$rates_used <- numeric(0)
test_environment$draw_sizes <- numeric(0)

test_environment$rpois <- function(n, lambda) {
  
  test_environment$rates_used <- c(
    test_environment$rates_used,
    lambda
  )
  
  test_environment$draw_sizes <- c(
    test_environment$draw_sizes,
    n
  )
  
  return(stats::rpois(n, lambda = lambda))
  
}


# A zero rate must produce no disturbances

test_zero_rate <- test_simulate(123)

stopifnot(
  all(test_zero_rate$shock_counts == 0),
  length(test_zero_rate$events) == 0,
  length(test_environment$rates_used) == 5,
  all(test_environment$rates_used == 0),
  all(test_environment$draw_sizes == 1)
)


# Check the normal rate of 0.005

test_environment$shock_rate <- 0.005
test_environment$rates_used <- numeric(0)
test_environment$draw_sizes <- numeric(0)

test_random_events <- test_simulate(2026)

stopifnot(
  
  # One draw per generation, rather than one draw per cell
  length(test_environment$rates_used) == 5,
  all(test_environment$rates_used == 0.005),
  all(test_environment$draw_sizes == 1),
  
  # Every drawn disturbance is recorded
  sum(test_random_events$shock_counts) ==
    length(test_random_events$events)
  
)

cat("Passed: the loop uses one whole-map Poisson draw per generation.\n")


# 17. Check disturbance and recovery together
# Controlled events below are ONLY for testing.
# Formal simulations still use random Poisson events.

# Clear the same six cells in the small test map
test_environment$apply_shock <- function(
    community,
    distances,
    loss_fraction
) {
  
  cells <- 1:6
  
  removed <- sum(
    community[cells] > 0
  )
  
  community[cells] <- 0L
  
  return(list(
    community = community,
    cleared_cells = cells,
    centre = 1L,
    n_removed = removed
  ))
  
}

# Use many seeds and uniform landing probabilities in this test only
test_environment$seeds_per_plant <- 50

test_environment$make_probabilities <- function(
    distances,
    dispersal_scale
) {
  
  test_n_cells <- distances$grid_size^2
  
  return(matrix(
    1 / test_n_cells,
    test_n_cells,
    test_n_cells
  ))
  
}


# Use specified event counts to check the simulation's response
test_environment$rpois <- function(n, lambda) {
  
  test_environment$call_number <-
    test_environment$call_number + 1L
  
  return(
    test_environment$schedule[
      test_environment$call_number
    ]
  )
  
}


# One disturbance at the start of generation 1

test_environment$schedule <- c(
  1L, 0L, 0L, 0L, 0L
)

test_environment$call_number <- 0L

test_single_event <- test_simulate(123)

stopifnot(
  
  length(test_single_event$events) == 1,
  
  test_single_event$events[[1]]$baseline_occupied == 6,
  
  # 80% of 6 is 4.8, so at least 5 plants are required
  test_single_event$events[[1]]$target_occupied == 5,
  
  # Seeds cannot establish during the first two generations
  all(
    test_single_event$time_series$total_plants[2:3] == 10
  ),
  
  # In this controlled example, recovery occurs in generation 3
  test_single_event$events[[1]]$recovery_generation == 3,
  
  # Restrictions still applied during generation 3
  all(
    test_single_event$restricted_cells[1:3] == 6
  ),
  
  # Restrictions are removed from generation 4
  test_single_event$restricted_cells[4] == 0
  
)

cat("Passed: waiting occurs after clearing and release starts next generation.\n")


# 18. A second disturbance destroys waiting seeds in its footprint

test_environment$schedule <- c(
  1L, 1L, 0L, 0L, 0L
)

test_environment$call_number <- 0L

test_repeated_event <- test_simulate(123)

stopifnot(
  
  length(test_repeated_event$events) == 2,
  
  # Seeds arrived after the first disturbance
  test_repeated_event$seed_history[1, "pending"] > 0,
  
  # Those seeds were cleared by the second disturbance
  # They therefore cannot attempt establishment in generation 3
  test_repeated_event$seed_history[3, "attempted"] == 0,
  
  # Seeds arriving after the second disturbance can attempt in generation 4
  test_repeated_event$seed_history[4, "attempted"] > 0,
  
  # The footprint was still empty before the second clearing
  test_repeated_event$events[[2]]$baseline_occupied == 0,
  
  # A zero-baseline event does not start a new recovery restriction
  !test_repeated_event$events[[2]]$active,
  
  # The first event still keeps these cells restricted
  all(
    test_repeated_event$restricted_cells[1:3] == 6
  )
  
)

cat("Passed: repeated clearing removes waiting seeds and preserves older restrictions.\n")


# 19. Handle multiple disturbances in the same generation

test_environment$schedule <- c(
  2L, 0L, 0L, 0L, 0L
)

test_environment$call_number <- 0L

test_two_events <- test_simulate(123)

stopifnot(
  
  test_two_events$shock_counts[1] == 2,
  length(test_two_events$events) == 2,
  
  test_two_events$events[[1]]$update == 1,
  test_two_events$events[[2]]$update == 1,
  
  sum(test_two_events$shock_counts) ==
    length(test_two_events$events)
  
)

cat("Passed: multiple events in one generation are processed.\n")


cat("\nAll Part 3 disturbance and recovery checks passed.\n")





