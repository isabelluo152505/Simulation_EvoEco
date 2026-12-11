# Part 1 stretch goal
# Environmental variation in breeding success
# Load demographic.R before using this function

environmental_simulation <- function(
    initial_state,
    growth_matrix,
    reproduction_matrix,
    clutch_distribution,
    simulation_length,
    environment_strength = 0.5
) {
  
  # Check the inputs
  stopifnot(
    all(is.finite(initial_state)),
    all(initial_state >= 0),
    all(initial_state == floor(initial_state)),
    
    length(simulation_length) == 1,
    is.finite(simulation_length),
    simulation_length >= 0,
    simulation_length == floor(simulation_length),
    
    length(environment_strength) == 1,
    is.finite(environment_strength),
    environment_strength >= 0,
    environment_strength <= 1
  )
  
  # Calculate the original breeding success probability
  base_probability <- stochastic_recruitment(
    reproduction_matrix,
    clutch_distribution
  )
  
  # Both environmental probabilities must remain valid
  stopifnot(
    base_probability >= 0,
    base_probability * (1 + environment_strength) <= 1
  )
  
  # Store population size and environmental conditions
  population_size <- numeric(simulation_length + 1)
  population_size[1] <- sum(initial_state)
  
  environment <- rep(NA_character_, simulation_length)
  breeding_probability <- rep(NA_real_, simulation_length)
  
  state <- initial_state
  
  for (t in seq_len(simulation_length)) {
    
    # An extinct population cannot recover
    if (sum(state) == 0) {
      break
    }
    
    # Choose one environmental condition for this time step
    if (environment_strength == 0) {
      
      multiplier <- 1
      environment[t] <- "constant"
      
    } else if (runif(1) < 0.5) {
      
      multiplier <- 1 - environment_strength
      environment[t] <- "bad"
      
    } else {
      
      multiplier <- 1 + environment_strength
      environment[t] <- "good"
      
    }
    
    breeding_probability[t] <-
      base_probability * multiplier
    
    # Reuse the original demographic update
    state <- stochastic_step(
      state,
      growth_matrix,
      reproduction_matrix,
      clutch_distribution,
      breeding_probability[t]
    )
    
    population_size[t + 1] <- sum(state)
    
  }
  
  return(list(
    population_size = population_size,
    environment = environment,
    breeding_probability = breeding_probability,
    base_probability = base_probability
  ))
  
}

