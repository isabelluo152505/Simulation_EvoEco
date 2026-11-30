# Part 1 - Analysis of HPC results

# Find HPC result files
files <- list.files(
  path = "results/part1",
  pattern = "^results_[0-9]+\\.rda$",
  full.names = TRUE
)

# Check the number of files
length(files)


# Load and combine results from 20 HPC jobs

all_results <- list(
  "3" = list(),
  "10" = list(),
  "30" = list(),
  "100" = list()
)

for (f in files) {
  
  load(f)
  
  for (N in c(3, 10, 30, 100)) {
    
    all_results[[as.character(N)]] <- c(
      all_results[[as.character(N)]],
      results[[as.character(N)]]
    )
    
  }
}


# Calculate extinction probability

initial_sizes <- c(3, 10, 30, 100)

extinction_prob <- numeric(length(initial_sizes))

for (i in 1:length(initial_sizes)) {
  
  N <- initial_sizes[i]
  
  simulations <- all_results[[as.character(N)]]
  
  extinct <- 0
  
  for (j in 1:length(simulations)) {
    
    if (simulations[[j]][121] == 0) {
      extinct <- extinct + 1
    }
    
  }
  
  extinction_prob[i] <- extinct / length(simulations)
  
}

print(extinction_prob)


# Put results into a data frame

extinction_df <- data.frame(
  initial_size = initial_sizes,
  extinction_probability = extinction_prob
)

extinction_df


# Panel B - Extinction probability

# Reset to a single plot
par(
  mfrow = c(1, 1),
  mar = c(5, 5, 4, 2),
  pty = "m"
)

# Draw the axes
plot(
  initial_sizes, extinction_prob,
  type = "n",
  xlim = c(0, 110),
  ylim = c(0, 0.5),
  xlab = "Initial population size (adults)",
  ylab = "Extinction probability",
  main = "Extinction probability after 120 time steps",
  cex.main = 0.9,
  xaxt = "n",
  bty = "l",
  las = 1
)

axis(1, at = seq(0, 100, 20))

# Add reference lines before drawing the data
abline(
  h = seq(0, 0.5, 0.1),
  col = "grey90",
  lty = 3
)

# Draw the data points and connecting lines
lines(
  initial_sizes, extinction_prob,
  type = "b",
  pch = 16,
  col = "#B44B4B",
  lwd = 2,
  cex = 1.2
)

# Place labels above and to the right of the points
text(
  initial_sizes,
  extinction_prob + c(0.01, 0.01, 0.03, 0.01),
  labels = paste0(round(extinction_prob * 100, 3), "%"),
  pos = 4,
  cex = 0.85,
  col = "#B44B4B",
  offset = 0.8,
  xpd = NA
)


# Save Panel B summary data

save(
  initial_sizes,
  extinction_prob,
  file = "results/part1/panel_b.rda"
)

