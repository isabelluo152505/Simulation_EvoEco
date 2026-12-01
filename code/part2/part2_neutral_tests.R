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





