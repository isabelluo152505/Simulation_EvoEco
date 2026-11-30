rm(list = ls())
graphics.off()

source("code/part1/demographic.R")


# Model parameters

growth_matrix <- matrix(c(
  0.1, 0.0, 0.0, 0.0,
  0.5, 0.4, 0.0, 0.0,
  0.0, 0.4, 0.7, 0.0,
  0.0, 0.0, 0.25, 0.4
), nrow = 4, ncol = 4, byrow = TRUE)

reproduction_matrix <- matrix(c(
  0.0, 0.0, 0.0, 2.6,
  0.0, 0.0, 0.0, 0.0,
  0.0, 0.0, 0.0, 0.0,
  0.0, 0.0, 0.0, 0.0
), nrow = 4, ncol = 4, byrow = TRUE)

projection_matrix <- growth_matrix + reproduction_matrix

clutch_distribution <- c(
  0.06, 0.08, 0.13,
  0.15, 0.16, 0.18,
  0.15, 0.06, 0.03
)

simulation_length <- 24

initial_100 <- c(0, 0, 0, 100)
initial_10 <- c(0, 0, 0, 10)


# Deterministic simulations

det_100 <- deterministic_simulation(
  initial_100,
  projection_matrix,
  simulation_length
)

det_10 <- deterministic_simulation(
  initial_10,
  projection_matrix,
  simulation_length
)


# Stochastic simulations

set.seed(123)

stoch_100 <- list()
stoch_10 <- list()

for (i in 1:5) {
  
  stoch_100[[i]] <- stochastic_simulation(
    initial_100,
    growth_matrix,
    reproduction_matrix,
    clutch_distribution,
    simulation_length
  )
  
  stoch_10[[i]] <- stochastic_simulation(
    initial_10,
    growth_matrix,
    reproduction_matrix,
    clutch_distribution,
    simulation_length
  )
}


# Prepare plotting data

time <- 0:simulation_length

all_results <- c(
  det_100,
  det_10,
  unlist(stoch_100),
  unlist(stoch_10)
)

positive_results <- all_results[all_results > 0]


# Panel A - Population dynamics

par(
  mfrow = c(1, 1),
  mar = c(5, 5, 4, 2),
  pty = "m"
)

plot(
  time, det_100,
  type = "l",
  col = "red",
  lwd = 2,
  log = "y",
  xlim = c(0, 24),
  ylim = range(positive_results),
  xlab = "Time step",
  ylab = "Total population size (log scale)",
  main = "Deterministic and Stochastic Population Dynamics",
  cex.main = 0.85,
  xaxt = "n",
  bty = "l",
  las = 1
)

axis(1, at = seq(0, 24, 4))

lines(
  time, det_10,
  col = "blue",
  lwd = 2
)

for (i in 1:5) {
  
  y <- stoch_100[[i]]
  y[y == 0] <- NA
  
  lines(
    time, y,
    col = "red",
    lty = 2
  )
}

for (i in 1:5) {
  
  y <- stoch_10[[i]]
  y[y == 0] <- NA
  
  lines(
    time, y,
    col = "blue",
    lty = 2
  )
}

legend(
  "topleft",
  legend = c(
    "N0 = 100 Deterministic",
    "N0 = 100 Stochastic",
    "N0 = 10 Deterministic",
    "N0 = 10 Stochastic"
  ),
  col = c("red", "red", "blue", "blue"),
  lty = c(1, 2, 1, 2),
  lwd = c(2, 1, 2, 1),
  bty = "n",
  cex = 0.8
)


# Save Panel A simulation results

save(
  det_100,
  det_10,
  stoch_100,
  stoch_10,
  time,
  positive_results,
  file = "results/part1/panel_a.rda"
)
