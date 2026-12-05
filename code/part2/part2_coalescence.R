# Part 2 stretch - Expected richness from backward lineage probabilities

coalescent_richness_expectation <- function(J, nu, n_generations) {
  
  # Check the input parameters
  stopifnot(
    length(J) == 1, is.finite(J), J >= 2, J == floor(J),
    length(nu) == 1, is.finite(nu), nu >= 0, nu <= 1,
    length(n_generations) == 1, is.finite(n_generations),
    n_generations >= 0,
    n_generations == floor(n_generations)
  )
  
  # Possible numbers of ancestral lineages
  lineage_counts <- 0:J
  
  # Entry n + 1 stores the probability of having n active lineages
  probability <- numeric(J + 1)
  probability[J + 1] <- 1
  
  # Event probabilities in one neutral update
  speciation_probability <- nu * lineage_counts / J
  
  coalescence_probability <- (1 - nu) * lineage_counts *
    (lineage_counts - 1) / (J * (J - 1))
  
  decrease_probability <- speciation_probability +
    coalescence_probability
  
  # Expected number of species already identified through speciation
  expected_completed <- 0
  
  richness_high <- numeric(n_generations + 1)
  richness_low <- numeric(n_generations + 1)
  
  richness_high[1] <- J
  richness_low[1] <- 1
  
  # Use the same number of updates per generation as the forward model
  n_steps <- floor(J / 2)
  
  for (g in seq_len(n_generations)) {
    
    for (step in seq_len(n_steps)) {
      
      # A speciation event identifies one distinct species
      expected_completed <- expected_completed +
        sum(probability * speciation_probability)
      
      # Probability of remaining at the same lineage count
      next_probability <- probability *
        (1 - decrease_probability)
      
      # Probability arriving from one additional lineage
      next_probability[1:J] <- next_probability[1:J] +
        probability[2:(J + 1)] *
        decrease_probability[2:(J + 1)]
      
      probability <- next_probability
      
    }
    
    # Maximum initial richness:
    # remaining ancestral lineages have different initial species
    richness_high[g + 1] <- expected_completed +
      sum(lineage_counts * probability)
    
    # Minimum initial richness:
    # remaining ancestral lineages share one initial species
    richness_low[g + 1] <- expected_completed +
      1 - probability[1]
    
  }
  
  return(list(
    generation = 0:n_generations,
    richness_high = richness_high,
    richness_low = richness_low
  ))
  
}



