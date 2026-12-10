# Part 3 - Read and check the HPC summary results
# Run this script from the project root.

# 1. Settings

summary_dir <- file.path(
  "results",
  "part3",
  "hpc_summary"
)

grid_sizes <- c(20, 50, 100)

n_batches <- 10
runs_per_batch <- 50

expected_species <- 100
expected_generations <- 500
first_seed <- 2026


# 2. Check one simulation

check_simulation <- function(run, grid_size, expected_seed) {
  
  parameters <- run$parameters
  counts <- run$species_counts
  time_series <- run$time_series
  
  n_cells <- grid_size^2
  
  stopifnot(
    
    # Check the parameters recorded with this simulation
    parameters$grid_size == grid_size,
    parameters$n_species == expected_species,
    parameters$individuals_per_species ==
      n_cells / expected_species,
    parameters$n_periods == expected_generations,
    parameters$seed == expected_seed,
    
    parameters$short_dispersal == 1.5 * grid_size / 20,
    parameters$long_dispersal == 2.5 * grid_size / 20,
    
    parameters$seeds_per_plant == 2,
    parameters$death_probability == 0.1,
    parameters$shock_rate == 0.005,
    parameters$loss_fraction == 0.4,
    parameters$L == 2,
    parameters$p_g == 0.15,
    parameters$recovery_threshold == 0.8,
    
    # Generation 0 plus 500 completed generations
    nrow(counts) == expected_generations + 1,
    ncol(counts) == expected_species,
    
    # Plant counts must be valid
    all(is.finite(counts)),
    all(counts >= 0),
    all(counts == floor(counts)),
    all(rowSums(counts) <= n_cells),
    
    # All species start with equal abundance
    all(
      counts[1, ] ==
        n_cells / expected_species
    ),
    
    # Check the time records
    nrow(time_series) == expected_generations + 1,
    all(
      time_series$generation ==
        0:expected_generations
    ),
    
    # The summary must agree with the species counts
    all(
      time_series$total_plants ==
        rowSums(counts)
    ),
    
    all(
      time_series$total_species ==
        rowSums(counts > 0)
    ),
    
    all(
      time_series$short_plants ==
        rowSums(counts[, 1:50, drop = FALSE])
    ),
    
    all(
      time_series$long_plants ==
        rowSums(counts[, 51:100, drop = FALSE])
    ),
    
    # Check the disturbance records
    length(run$shock_counts) == expected_generations,
    all(is.finite(run$shock_counts)),
    all(run$shock_counts >= 0),
    all(run$shock_counts == floor(run$shock_counts)),
    
    length(run$events) ==
      sum(run$shock_counts)
    
  )
  
  # These before-and-after counts will be used when plotting disturbances
  for (event in run$events) {
    
    stopifnot(
      length(event$species_before) == expected_species,
      length(event$species_after) == expected_species,
      event$shock_time >= 0,
      event$shock_time < expected_generations
    )
    
  }
  
  return(invisible(TRUE))
  
}


# 3. Read the 10 batches for each grid

all_results <- list()

check_table <- data.frame(
  grid_size = integer(0),
  simulations = integer(0),
  without_disturbance = integer(0),
  with_disturbance = integer(0)
)

for (grid_size in grid_sizes) {
  
  grid_results <- list()
  collected_seeds <- integer(0)
  
  for (batch_id in seq_len(n_batches)) {
    
    filename <- sprintf(
      "part3_grid%d_batch%02d.rda",
      grid_size,
      batch_id
    )
    
    filepath <- file.path(
      summary_dir,
      filename
    )
    
    if (!file.exists(filepath)) {
      stop("Missing file: ", filepath)
    }
    
    # Load each file separately to avoid overwriting other objects
    batch_data <- new.env()
    
    load(
      filepath,
      envir = batch_data
    )
    
    stopifnot(
      exists(
        "batch_summary",
        envir = batch_data,
        inherits = FALSE
      ),
      exists(
        "metadata",
        envir = batch_data,
        inherits = FALSE
      )
    )
    
    batch_results <- batch_data$batch_summary
    metadata <- batch_data$metadata
    
    # Expected replicate numbers and seeds for this batch
    replicate_ids <-
      (batch_id - 1) * runs_per_batch +
      seq_len(runs_per_batch)
    
    expected_seeds <-
      first_seed + replicate_ids - 1
    
    stopifnot(
      
      # Confirm that this is a formal batch for the correct grid
      identical(metadata$test_mode, FALSE),
      metadata$grid_size == grid_size,
      metadata$batch_id == batch_id,
      
      # Each batch must contain 50 simulations
      length(batch_results) == runs_per_batch,
      length(metadata$replicate_ids) == runs_per_batch,
      length(metadata$seeds) == runs_per_batch,
      
      all(metadata$replicate_ids == replicate_ids),
      all(metadata$seeds == expected_seeds)
      
    )
    
    # Check all 50 simulations in this batch
    for (i in seq_along(batch_results)) {
      
      check_simulation(
        run = batch_results[[i]],
        grid_size = grid_size,
        expected_seed = expected_seeds[i]
      )
      
    }
    
    grid_results <- c(
      grid_results,
      batch_results
    )
    
    collected_seeds <- c(
      collected_seeds,
      metadata$seeds
    )
    
    cat(
      "Checked:",
      filename,
      "\n"
    )
    
  }
  
  
  # 4. Check that this grid has 500 distinct simulations
  
  expected_runs <- n_batches * runs_per_batch
  
  stopifnot(
    length(grid_results) == expected_runs,
    length(collected_seeds) == expected_runs,
    anyDuplicated(collected_seeds) == 0,
    
    all(
      sort(collected_seeds) ==
        first_seed + seq_len(expected_runs) - 1
    )
  )
  
  names(grid_results) <- paste0(
    "seed",
    collected_seeds
  )
  
  all_results[[paste0("grid", grid_size)]] <-
    grid_results
  
  
  # Count simulations with and without disturbances
  event_counts <- vapply(
    grid_results,
    function(run) length(run$events),
    integer(1)
  )
  
  check_table <- rbind(
    check_table,
    data.frame(
      grid_size = grid_size,
      simulations = length(grid_results),
      without_disturbance = sum(event_counts == 0),
      with_disturbance = sum(event_counts > 0)
    )
  )
  
}


# 5. Show the check results

cat("\nAll HPC summary checks passed.\n\n")

print(
  check_table,
  row.names = FALSE
)

cat(
  "\nTotal simulations:",
  sum(check_table$simulations),
  "\n"
)


# 6. Settings for the Panel A preview

generations_before <- 10
generations_after <- 100


# 7. Align plant cover to the first disturbance

align_cover <- function(runs, before, after) {
  
  relative_time <- seq.int(-before, after)
  zero_position <- which(relative_time == 0)
  
  # Two entries at zero show the states before and after clearing
  plot_time <- append(
    relative_time,
    0,
    after = zero_position
  )
  
  after_position <- zero_position + 1L
  
  columns <- c(
    "occupancy_percent",
    "short_occupancy_percent",
    "long_occupancy_percent"
  )
  
  cover <- array(
    NA_real_,
    dim = c(length(plot_time), 3, length(runs))
  )
  
  for (i in seq_along(runs)) {
    
    run <- runs[[i]]
    
    # Runs without a disturbance cannot be aligned to a first event
    if (length(run$events) == 0) {
      next
    }
    
    event_times <- vapply(
      run$events,
      function(event) event$shock_time,
      numeric(1)
    )
    
    first_time <- min(event_times)
    original_time <- first_time + plot_time
    
    # Use only generations recorded in this simulation
    available <- original_time >= 0 &
      original_time <= run$parameters$n_periods
    
    cover[available, , i] <- as.matrix(
      run$time_series[
        original_time[available] + 1L,
        columns,
        drop = FALSE
      ]
    )
    
    # Include all events if several occur at the same first time
    first_events <- which(event_times == first_time)
    
    last_event <- run$events[[
      tail(first_events, 1)
    ]]
    
    counts_after <- last_event$species_after
    
    half <- run$parameters$n_species / 2
    n_cells <- run$parameters$grid_size^2
    
    # Record cover immediately after clearing, before plant updating
    cover[after_position, , i] <- 100 * c(
      sum(counts_after),
      
      sum(
        counts_after[seq_len(half)]
      ),
      
      sum(
        counts_after[
          seq.int(half + 1, length(counts_after))
        ]
      )
    ) / n_cells
    
  }
  
  # Calculate mean cover from the available simulations at each time
  mean_cover <- apply(
    cover,
    c(1, 2),
    function(values) {
      
      if (all(is.na(values))) {
        return(NA_real_)
      }
      
      return(mean(values, na.rm = TRUE))
      
    }
  )
  
  # Count how many simulations contribute at each time
  n_available <- apply(
    !is.na(cover[, 1, , drop = FALSE]),
    1,
    sum
  )
  
  return(list(
    time = plot_time,
    mean_cover = mean_cover,
    n_available = n_available,
    after_position = after_position
  ))
  
}


# 8. Draw one separate Panel A for each grid

panel_a_data <- list()

for (grid_size in grid_sizes) {
  
  grid_name <- paste0("grid", grid_size)
  
  aligned <- align_cover(
    runs = all_results[[grid_name]],
    before = generations_before,
    after = generations_after
  )
  
  panel_a_data[[grid_name]] <- aligned
  
  par(
    mfrow = c(1, 1),
    mar = c(6, 5, 7, 1.5),
    mgp = c(3, 0.8, 0),
    las = 1,
    cex = 1.1
  )
  
  plot(
    aligned$time,
    aligned$mean_cover[, 1],
    type = "n",
    xlim = c(
      -generations_before,
      generations_after
    ),
    ylim = c(0, 100),
    xlab = "Generations relative to first disturbance",
    ylab = "Mean occupied cells (%)",
    main = "",
    bty = "l"
  )
  
  abline(
    v = 0,
    col = "grey65",
    lty = 3
  )
  
  colours <- c("black", "blue", "red")
  
  for (group in 1:3) {
    
    lines(
      aligned$time,
      aligned$mean_cover[, group],
      col = colours[group],
      lwd = 2
    )
    
  }
  
  # Put the legend above the plotting area
  legend(
    x = mean(par("usr")[1:2]),
    y = par("usr")[4] +
      0.04 * diff(par("usr")[3:4]),
    xjust = 0.5,
    yjust = 0,
    legend = c(
      "All plants",
      "Shorter dispersal",
      "Longer dispersal",
      "First disturbance"
    ),
    col = c(colours, "grey65"),
    lty = c(1, 1, 1, 3),
    lwd = c(2, 2, 2, 1),
    ncol = 2,
    bty = "n",
    cex = 0.85,
    xpd = NA
  )
  
  mtext(
    paste0(
      "Panel A: Mean plant cover (",
      grid_size,
      " x ",
      grid_size,
      ")"
    ),
    side = 3,
    line = 5,
    font = 2,
    cex = 1.2
  )
  
  n_at_zero <- aligned$n_available[
    aligned$after_position
  ]
  
  n_at_end <- tail(
    aligned$n_available,
    1
  )
  
  # Show the number of contributing simulations
  mtext(
    sprintf(
      "Simulations contributing: at 0 = %d; at +%d = %d",
      n_at_zero,
      generations_after,
      n_at_end
    ),
    side = 1,
    line = 4.5,
    cex = 0.75
  )
  
  cat(
    "Grid:",
    grid_size,
    "x",
    grid_size,
    "| Simulations at disturbance:",
    n_at_zero,
    "| Simulations at +",
    generations_after,
    ":",
    n_at_end,
    "\n"
  )
  
}



# 9. Settings for the Panel B preview

b_before <- 10
b_after <- 100


# 10. Align living species numbers to the first disturbance

align_richness <- function(runs, before, after) {
  
  relative_time <- seq.int(-before, after)
  zero_position <- which(relative_time == 0)
  
  # Show the states immediately before and after clearing
  plot_time <- append(
    relative_time,
    0,
    after = zero_position
  )
  
  after_position <- zero_position + 1L
  
  columns <- c(
    "total_species",
    "short_species",
    "long_species"
  )
  
  richness <- array(
    NA_real_,
    dim = c(length(plot_time), 3, length(runs))
  )
  
  for (i in seq_along(runs)) {
    
    run <- runs[[i]]
    
    if (length(run$events) == 0) {
      next
    }
    
    event_times <- vapply(
      run$events,
      function(event) event$shock_time,
      numeric(1)
    )
    
    first_time <- min(event_times)
    original_time <- first_time + plot_time
    
    available <- original_time >= 0 &
      original_time <= run$parameters$n_periods
    
    richness[available, , i] <- as.matrix(
      run$time_series[
        original_time[available] + 1L,
        columns,
        drop = FALSE
      ]
    )
    
    first_events <- which(
      event_times == first_time
    )
    
    last_event <- run$events[[
      tail(first_events, 1)
    ]]
    
    counts_after <- last_event$species_after
    
    half <- run$parameters$n_species / 2
    
    # Count species with at least one living plant
    richness[after_position, , i] <- c(
      sum(counts_after > 0),
      
      sum(
        counts_after[seq_len(half)] > 0
      ),
      
      sum(
        counts_after[
          seq.int(half + 1, length(counts_after))
        ] > 0
      )
    )
    
  }
  
  mean_richness <- apply(
    richness,
    c(1, 2),
    function(values) {
      
      if (all(is.na(values))) {
        return(NA_real_)
      }
      
      return(mean(values, na.rm = TRUE))
      
    }
  )
  
  n_available <- apply(
    !is.na(richness[, 1, , drop = FALSE]),
    1,
    sum
  )
  
  return(list(
    time = plot_time,
    mean_richness = mean_richness,
    n_available = n_available,
    after_position = after_position
  ))
  
}


# 11. Draw one separate Panel B for each grid

panel_b_data <- list()

for (grid_size in grid_sizes) {
  
  grid_name <- paste0("grid", grid_size)
  
  aligned <- align_richness(
    runs = all_results[[grid_name]],
    before = b_before,
    after = b_after
  )
  
  panel_b_data[[grid_name]] <- aligned
  
  par(
    mfrow = c(1, 1),
    mar = c(5, 5, 7, 1.5),
    mgp = c(3, 0.8, 0),
    las = 1,
    cex = 1.1
  )
  
  plot(
    aligned$time,
    aligned$mean_richness[, 1],
    type = "n",
    xlim = c(-b_before, b_after),
    ylim = c(0, 100),
    xlab = "Generations relative to first disturbance",
    ylab = "Mean number of living species",
    main = "",
    bty = "l"
  )
  
  abline(
    v = 0,
    col = "grey65",
    lty = 3
  )
  
  lines(
    aligned$time,
    aligned$mean_richness[, 1],
    col = "black",
    lwd = 2.2
  )
  
  lines(
    aligned$time,
    aligned$mean_richness[, 2],
    col = "blue",
    lwd = 2
  )
  
  lines(
    aligned$time,
    aligned$mean_richness[, 3],
    col = "red",
    lwd = 2,
    lty = 2
  )
  
  # Put the legend above the plotting area
  legend(
    x = mean(par("usr")[1:2]),
    y = par("usr")[4] +
      0.04 * diff(par("usr")[3:4]),
    xjust = 0.5,
    yjust = 0,
    legend = c(
      "All species",
      "Shorter dispersal",
      "Longer dispersal",
      "First disturbance"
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
    paste0(
      "Panel B: Living species (",
      grid_size,
      " x ",
      grid_size,
      ")"
    ),
    side = 3,
    line = 5,
    font = 2,
    cex = 1.2
  )
  
  # Report sample sizes in the Console
  cat(
    "Grid:",
    grid_size,
    "x",
    grid_size,
    "| Simulations at disturbance:",
    aligned$n_available[aligned$after_position],
    "| Simulations at +",
    b_after,
    ":",
    tail(aligned$n_available, 1),
    "\n"
  )
  
}


