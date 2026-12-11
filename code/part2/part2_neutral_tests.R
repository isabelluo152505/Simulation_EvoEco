# Part 2 - Neutral model basic tests

source("code/part2/part2_neutral.R")


# Check species richness using a known example

community_example <- c(1, 1, 2, 3, 3, 3)

stopifnot(
  species_richness(community_example) == 3
)


# Check octave counts against the hand-calculated answer

example_octaves <- species_octaves(community_example)

stopifnot(
  length(example_octaves) == 3,
  all(example_octaves == c(1, 2, 0))
)


# Without speciation, copy a different individual's species

initial_community <- 1:6

set.seed(123)

test_no_speciation <- neutral_step(
  community = initial_community,
  nu = 0,
  next_species_id = 7
)

stopifnot(
  length(test_no_speciation$community) == 6,
  all(test_no_speciation$community %in% initial_community),
  sum(test_no_speciation$community != initial_community) == 1,
  test_no_speciation$next_species_id == 7
)


# With certain speciation, introduce one new species

set.seed(123)

test_speciation <- neutral_step(
  community = initial_community,
  nu = 1,
  next_species_id = 7
)

stopifnot(
  length(test_speciation$community) == 6,
  sum(test_speciation$community == 7) == 1,
  sum(test_speciation$community != initial_community) == 1,
  test_speciation$next_species_id == 8
)


# Six individuals require three updates per generation

set.seed(123)

test_generation <- neutral_generation(
  community = initial_community,
  nu = 1,
  next_species_id = 7
)

stopifnot(
  length(test_generation$community) == 6,
  test_generation$next_species_id == 10,
  all(test_generation$community > 0),
  all(test_generation$community ==
        floor(test_generation$community))
)


# The same seed should reproduce the same generation

set.seed(123)

test_repeat_1 <- neutral_generation(
  community = initial_community,
  nu = 0.1,
  next_species_id = 7
)

set.seed(123)

test_repeat_2 <- neutral_generation(
  community = initial_community,
  nu = 0.1,
  next_species_id = 7
)

stopifnot(
  identical(test_repeat_1, test_repeat_2)
)

cat("Part 2 basic function tests passed.\n")


# Check the number of samples after burn-in

expected_samples <- n_generations - burn_in

stopifnot(
  expected_samples > 0,
  n_samples_high == expected_samples,
  n_samples_low == expected_samples
)


# Recalculate Panel B averages using a table of all generations

check_initial_communities <- list(
  1:J,
  rep(1, J)
)

check_original_means <- list(
  mean_octaves_high,
  mean_octaves_low
)

check_n_octaves <- length(
  species_octaves(rep(1, J))
)

check_sample_generations <- (burn_in + 1):n_generations

# Restart the same random sequence used in the original simulation
set.seed(seed)

for (group in 1:2) {
  
  check_community <- check_initial_communities[[group]]
  check_next_id <- max(check_community) + 1
  
  # Each row stores the octave counts from one generation
  check_octaves <- matrix(
    0,
    nrow = n_generations,
    ncol = check_n_octaves
  )
  
  for (g in 1:n_generations) {
    
    check_result <- neutral_generation(
      community = check_community,
      nu = nu,
      next_species_id = check_next_id
    )
    
    check_community <- check_result$community
    check_next_id <- check_result$next_species_id
    
    # Count abundances and classify them directly
    check_abundances <- as.numeric(table(check_community))
    
    for (k in 1:check_n_octaves) {
      
      check_octaves[g, k] <- sum(
        check_abundances >= 2^(k - 1) &
          check_abundances < 2^k
      )
      
    }
    
  }
  
  # Select only generations after burn-in
  check_selected <- check_octaves[
    check_sample_generations,
    ,
    drop = FALSE
  ]
  
  # Calculate the mean of each octave column
  check_average <- colMeans(check_selected)
  
  stopifnot(
    nrow(check_selected) == expected_samples,
    length(check_original_means[[group]]) == check_n_octaves,
    all(abs(check_average -
              check_original_means[[group]]) < 1e-10)
  )
  
}

cat("Part 2 Panel B sampling and average tests passed.\n")


# Check Panel A record lengths

stopifnot(
  length(richness_high) == n_generations + 1,
  length(richness_low) == n_generations + 1
)


# Check initial species richness

stopifnot(
  richness_high[1] == J,
  richness_low[1] == 1
)


# Check that species richness stays within valid limits

stopifnot(
  all(richness_high >= 1 & richness_high <= J),
  all(richness_low >= 1 & richness_low <= J)
)


# Check that species richness contains only integers

stopifnot(
  all(richness_high == floor(richness_high)),
  all(richness_low == floor(richness_low))
)

cat("Part 2 Panel A record tests passed.\n")


# Recalculate Panel A richness for every generation

a_check_initial <- list(
  1:J,
  rep(1, J)
)

a_check_original <- list(
  richness_high,
  richness_low
)

# Use the same random sequence as the original simulation
set.seed(seed)

for (a_group in 1:2) {
  
  a_check_community <- a_check_initial[[a_group]]
  a_check_next_id <- max(a_check_community) + 1
  
  a_check_richness <- numeric(n_generations + 1)
  
  # Count species in the initial community directly
  a_check_richness[1] <- length(unique(a_check_community))
  
  for (g in 1:n_generations) {
    
    a_check_result <- neutral_generation(
      community = a_check_community,
      nu = nu,
      next_species_id = a_check_next_id
    )
    
    a_check_community <- a_check_result$community
    a_check_next_id <- a_check_result$next_species_id
    
    # Count species directly instead of using species_richness()
    a_check_richness[g + 1] <- length(
      unique(a_check_community)
    )
    
  }
  
  # Compare every recorded value with the original time series
  stopifnot(
    length(a_check_richness) ==
      length(a_check_original[[a_group]]),
    all(a_check_richness == a_check_original[[a_group]])
  )
  
}

cat("Part 2 Panel A time-series comparison tests passed.\n")

# Check several generations without speciation

multi_initial <- list(
  rep(1, 6),
  1:6
)

set.seed(123)

for (multi_group in 1:2) {
  
  multi_start <- multi_initial[[multi_group]]
  multi_community <- multi_start
  multi_next_id <- max(multi_start) + 1
  
  for (g in 1:10) {
    
    multi_previous_richness <- length(
      unique(multi_community)
    )
    
    multi_result <- neutral_generation(
      community = multi_community,
      nu = 0,
      next_species_id = multi_next_id
    )
    
    stopifnot(
      length(multi_result$community) == length(multi_start),
      all(multi_result$community %in% multi_start),
      length(unique(multi_result$community)) <=
        multi_previous_richness,
      multi_result$next_species_id == multi_next_id
    )
    
    if (multi_group == 1) {
      
      stopifnot(
        all(multi_result$community == 1)
      )
      
    }
    
    multi_community <- multi_result$community
    multi_next_id <- multi_result$next_species_id
    
  }
  
}

cat("Part 2 multiple-generation no-speciation tests passed.\n")


# Check new species IDs across repeated speciation events

id_community <- 1:6
id_next <- max(id_community) + 1
id_used <- id_community

set.seed(123)

for (step in 1:12) {
  
  # The next ID must never have been used before
  stopifnot(
    !(id_next %in% id_used)
  )
  
  id_result <- neutral_step(
    community = id_community,
    nu = 1,
    next_species_id = id_next
  )
  
  stopifnot(
    length(id_result$community) == length(id_community),
    sum(id_result$community == id_next) == 1,
    sum(id_result$community != id_community) == 1,
    all(id_result$community %in% c(id_used, id_next)),
    id_result$next_species_id == id_next + 1
  )
  
  # Keep a record of every ID used, including extinct species
  id_used <- c(id_used, id_next)
  
  id_community <- id_result$community
  id_next <- id_result$next_species_id
  
}

cat("Part 2 repeated species ID tests passed.\n")


# Check octave boundaries using single-species communities

octave_check_sizes <- c(3, 4, 7, 8)

octave_check_expected <- list(
  c(0, 1),
  c(0, 0, 1),
  c(0, 0, 1),
  c(0, 0, 0, 1)
)

for (i in 1:length(octave_check_sizes)) {
  
  octave_check_community <- rep(
    1,
    octave_check_sizes[i]
  )
  
  octave_check_result <- species_octaves(
    octave_check_community
  )
  
  stopifnot(
    length(octave_check_result) ==
      length(octave_check_expected[[i]]),
    all(octave_check_result == octave_check_expected[[i]]),
    sum(octave_check_result) == 1
  )
  
}


# Check a mixed community with abundances 3, 4, 7 and 8

octave_mixed_community <- c(
  rep(2, 3),
  rep(5, 4),
  rep(8, 7),
  rep(12, 8)
)

octave_mixed_result <- species_octaves(
  octave_mixed_community
)

stopifnot(
  length(octave_mixed_result) == 5,
  all(octave_mixed_result == c(0, 1, 2, 1, 0)),
  sum(octave_mixed_result) ==
    length(unique(octave_mixed_community))
)

cat("Part 2 octave boundary tests passed.\n")



# Check model functions with different parameter values

# Add J = 500 to check a larger community.
# Keep generations = 200 and nu = 0.1 at their default values.

parameter_sizes <- c(2, 9, 60, 180, 500)
parameter_generations <- c(5, 12, 35, 60, 200)
parameter_rates <- c(0, 1, 0.03, 0.25, 0.1)

set.seed(123)

for (case in 1:length(parameter_sizes)) {
  
  parameter_J <- parameter_sizes[case]
  parameter_T <- parameter_generations[case]
  parameter_nu <- parameter_rates[case]
  
  parameter_initial <- list(
    1:parameter_J,
    rep(1, parameter_J)
  )
  
  for (condition in 1:2) {
    
    parameter_community <- parameter_initial[[condition]]
    parameter_next_id <- max(parameter_community) + 1
    
    for (g in 1:parameter_T) {
      
      parameter_previous_id <- parameter_next_id
      
      parameter_result <- neutral_generation(
        community = parameter_community,
        nu = parameter_nu,
        next_species_id = parameter_next_id
      )
      
      parameter_community <- parameter_result$community
      parameter_next_id <- parameter_result$next_species_id
      
      parameter_richness <- species_richness(
        parameter_community
      )
      
      parameter_octaves <- species_octaves(
        parameter_community
      )
      
      stopifnot(
        length(parameter_community) == parameter_J,
        all(is.finite(parameter_community)),
        all(parameter_community > 0),
        all(parameter_community == floor(parameter_community)),
        parameter_richness == length(unique(parameter_community)),
        parameter_richness >= 1,
        parameter_richness <= parameter_J,
        sum(parameter_octaves) == parameter_richness,
        parameter_next_id > max(parameter_community)
      )
      
      if (parameter_nu == 0) {
        
        stopifnot(
          parameter_next_id == parameter_previous_id
        )
        
      }
      
      if (parameter_nu == 1) {
        
        stopifnot(
          parameter_next_id ==
            parameter_previous_id + floor(parameter_J / 2)
        )
        
      }
      
    }
    
  }
  
  cat(
    "Model function parameter checks passed:",
    "J =", parameter_J,
    "generations =", parameter_T,
    "nu =", parameter_nu,
    "\n"
  )
  
}


# Coalescence: conserve the total number of individuals
set.seed(456)

test_abundances <- coalescent_abundances(
  J = 50,
  nu = 0.2
)

stopifnot(
  sum(test_abundances) == 50,
  all(test_abundances >= 1),
  all(test_abundances == floor(test_abundances))
)

# No speciation: one species at equilibrium
stopifnot(
  identical(
    coalescent_abundances(J = 50, nu = 0),
    50L
  )
)

# Certain speciation: 50 singleton species
stopifnot(
  identical(
    coalescent_abundances(J = 50, nu = 1),
    rep(1L, 50)
  )
)

cat("Part 2 coalescence abundance tests passed.\n")




