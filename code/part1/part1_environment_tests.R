# Part 1 stretch goal tests
# Run from the project root

source("code/part1/part1_stretch.R")


# Zero environmental variation recovers the original model

set.seed(123)

original_check <- stochastic_simulation(
  c(0, 0, 0, 10),
  growth_matrix,
  reproduction_matrix,
  clutch_distribution,
  24
)

set.seed(123)

environment_check <- environmental_simulation(
  c(0, 0, 0, 10),
  growth_matrix,
  reproduction_matrix,
  clutch_distribution,
  24,
  environment_strength = 0
)

stopifnot(
  identical(
    original_check,
    environment_check$population_size
  )
)

cat("Passed: zero environmental variation recovers the original model.\n")


# Environmental variation preserves mean reproduction

p_original <- stochastic_recruitment(
  reproduction_matrix,
  clutch_distribution
)

p_bad <- p_original * (1 - environment_strength)
p_good <- p_original * (1 + environment_strength)

mean_clutch <- sum(
  clutch_distribution * seq_along(clutch_distribution)
)

stopifnot(
  p_bad >= 0,
  p_good <= 1,
  
  isTRUE(all.equal(
    mean(c(p_bad, p_good)),
    p_original
  )),
  
  isTRUE(all.equal(
    mean(c(p_bad, p_good)) * mean_clutch,
    reproduction_matrix[1, ncol(reproduction_matrix)]
  ))
)

cat("Passed: valid probabilities and unchanged mean reproduction.\n")

cat("All Part 1 stretch goal checks passed.\n")

