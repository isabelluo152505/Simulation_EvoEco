# Part 1 - HPC Stochastic Simulations
# Panel B: Extinction Probability

rm(list = ls())
graphics.off()

source("code/part1/demographic.R")

# Check the PBS array index before setting the random seed
iter <- suppressWarnings(
  as.numeric(
    Sys.getenv("PBS_ARRAY_INDEX", unset = NA_character_)
  )
)

if (
  !is.finite(iter) ||
  iter != floor(iter) ||
  iter < 1 ||
  iter > 20
) {
  stop(
    "PBS_ARRAY_INDEX must be an integer from 1 to 20. ",
    "Submit this script using run_part1.sh.",
    call. = FALSE
  )
}



set.seed(iter)

# 5. Simulation parameters

simulation_length <- 120

initial_sizes <- c(3, 10, 30, 100)

n_simulations <- 40


# 6. Growth matrix

growth_matrix <- matrix(c(
  0.1, 0.0, 0.0, 0.0,
  0.5, 0.4, 0.0, 0.0,
  0.0, 0.4, 0.7, 0.0,
  0.0, 0.0, 0.25, 0.4
), nrow = 4, ncol = 4, byrow = TRUE)


# 7. Reproduction matrix

reproduction_matrix <- matrix(c(
  0.0, 0.0, 0.0, 2.6,
  0.0, 0.0, 0.0, 0.0,
  0.0, 0.0, 0.0, 0.0,
  0.0, 0.0, 0.0, 0.0
), nrow = 4, ncol = 4, byrow = TRUE)


# 8. Clutch distribution

clutch_distribution <- c(
  0.06, 0.08, 0.13,
  0.15, 0.16, 0.18,
  0.15, 0.06, 0.03
)


# 9. Store simulation results

results <- list()

# 10. Run stochastic simulations

for (N in initial_sizes) {
  
  initial_state <- c(0, 0, 0, N)
  
  simulations <- list()
  
  for (i in 1:n_simulations) {
    
    simulations[[i]] <- stochastic_simulation(
      initial_state,
      growth_matrix,
      reproduction_matrix,
      clutch_distribution,
      simulation_length
    )
    
  }
  
  results[[as.character(N)]] <- simulations
  
}

# Save this job's results with its array index
save(
  results,
  file = paste0("results/part1/results_", iter, ".rda")
)


