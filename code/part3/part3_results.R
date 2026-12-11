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



# 12. Calculate pointwise 95% confidence intervals for the means

summarise_part3_ci <- function(values) {
  
  n <- apply(
    is.finite(values),
    c(1, 2),
    sum
  )
  
  average <- apply(
    values,
    c(1, 2),
    mean,
    na.rm = TRUE
  )
  
  variation <- apply(
    values,
    c(1, 2),
    sd,
    na.rm = TRUE
  )
  
  average[n == 0] <- NA_real_
  
  half_width <- matrix(
    NA_real_,
    nrow(n),
    ncol(n)
  )
  
  enough <- n >= 2
  
  half_width[enough] <-
    qt(0.975, df = n[enough] - 1) *
    variation[enough] /
    sqrt(n[enough])
  
  return(list(
    mean = average,
    lower = average - half_width,
    upper = average + half_width,
    n = n
  ))
  
}


add_part3_ci <- function(
    runs,
    reference_a,
    reference_b
) {
  
  times <- reference_a$time
  
  stopifnot(
    identical(
      as.numeric(times),
      as.numeric(reference_b$time)
    )
  )
  
  after_position <- reference_a$after_position
  
  stopifnot(
    length(after_position) == 1,
    times[after_position] == 0,
    sum(times == 0) == 2,
    after_position == reference_b$after_position
  )
  
  cover <- array(
    NA_real_,
    c(length(times), 3, length(runs))
  )
  
  richness <- array(
    NA_real_,
    c(length(times), 3, length(runs))
  )
  
  for (i in seq_along(runs)) {
    
    run <- runs[[i]]
    
    # Simulations without a disturbance do not enter aligned plots
    if (length(run$events) == 0) {
      next
    }
    
    event_times <- vapply(
      run$events,
      function(event) event$shock_time,
      numeric(1)
    )
    
    first_time <- min(event_times)
    
    first_events <- which(
      event_times == first_time
    )
    
    first_event <- run$events[[
      first_events[1]
    ]]
    
    last_event <- run$events[[
      tail(first_events, 1)
    ]]
    
    n_species <- run$parameters$n_species
    n_cells <- run$parameters$grid_size^2
    
    short <- seq_len(n_species / 2)
    
    long <- seq.int(
      n_species / 2 + 1,
      n_species
    )
    
    absolute_time <- first_time + times
    
    available <- absolute_time >= 0 &
      absolute_time <= nrow(run$species_counts) - 1
    
    counts <- matrix(
      NA_real_,
      length(times),
      n_species
    )
    
    counts[available, ] <- run$species_counts[
      absolute_time[available] + 1L,
      ,
      drop = FALSE
    ]
    
    # Two entries at time 0 show the immediate disturbance.
    # If several disturbances occur together, use the state
    # after all disturbances at that time.
    before_position <- which(times == 0)[1]
    
    counts[before_position, ] <-
      first_event$species_before
    
    counts[after_position, ] <-
      last_event$species_after
    
    cover[, , i] <- 100 / n_cells * cbind(
      rowSums(counts),
      rowSums(counts[, short, drop = FALSE]),
      rowSums(counts[, long, drop = FALSE])
    )
    
    richness[, , i] <- cbind(
      rowSums(counts > 0),
      rowSums(counts[, short, drop = FALSE] > 0),
      rowSums(counts[, long, drop = FALSE] > 0)
    )
    
  }
  
  a <- summarise_part3_ci(cover)
  b <- summarise_part3_ci(richness)
  
  # Confirm that the existing means and alignment are preserved
  same_a <- isTRUE(all.equal(
    unname(a$mean),
    unname(reference_a$mean_cover),
    tolerance = 1e-8,
    check.attributes = FALSE
  ))
  
  same_b <- isTRUE(all.equal(
    unname(b$mean),
    unname(reference_b$mean_richness),
    tolerance = 1e-8,
    check.attributes = FALSE
  ))
  
  same_n <- identical(
    as.integer(a$n[, 1]),
    as.integer(reference_a$n_available)
  ) &&
    identical(
      as.integer(b$n[, 1]),
      as.integer(reference_b$n_available)
    )
  
  if (!same_a || !same_b || !same_n) {
    stop(
      paste(
        "CI alignment differs from the existing plots.",
        "Check first-disturbance alignment."
      )
    )
  }
  
  reference_a$ci_lower <- a$lower
  reference_a$ci_upper <- a$upper
  
  reference_b$ci_lower <- b$lower
  reference_b$ci_upper <- b$upper
  
  return(list(
    a = reference_a,
    b = reference_b
  ))
  
}


grids <- c(20, 50, 100)
keys <- paste0("grid", grids)

stopifnot(
  exists("all_results"),
  all(keys %in% names(all_results)),
  all(keys %in% names(panel_a_data)),
  all(keys %in% names(panel_b_data))
)

ci_results <- lapply(
  keys,
  function(key) {
    
    stopifnot(
      length(all_results[[key]]) == 500
    )
    
    add_part3_ci(
      all_results[[key]],
      panel_a_data[[key]],
      panel_b_data[[key]]
    )
    
  }
)

names(ci_results) <- keys

for (key in keys) {
  
  panel_a_data[[key]] <- ci_results[[key]]$a
  panel_b_data[[key]] <- ci_results[[key]]$b
  
}

rm(ci_results)


# 13. Combined figure with pointwise 95% confidence intervals

draw_part3_combined <- function() {
  
  grids <- c(20, 50, 100)
  keys <- paste0("grid", grids)
  
  old_par <- par(no.readonly = TRUE)
  
  on.exit(
    par(old_par),
    add = TRUE
  )
  
  colours <- c(
    "black",
    "blue",
    "red"
  )
  
  line_types <- c(1, 1, 2)
  
  fills <- adjustcolor(
    colours,
    alpha.f = 0.14
  )
  
  par(
    oma = c(0.3, 0.4, 0.3, 0.4),
    mgp = c(2.5, 0.6, 0),
    las = 1,
    family = "sans",
    cex = 1,
    tcl = -0.25,
    fg = "black",
    col.axis = "black",
    col.lab = "black",
    col.main = "black",
    lend = "round",
    ljoin = "round"
  )
  
  # Three rows of panels and one shared legend
  layout(
    matrix(
      c(
        1, 2,
        3, 4,
        5, 6,
        7, 7
      ),
      ncol = 2,
      byrow = TRUE
    ),
    heights = c(
      2.8,
      2.8,
      2.8,
      1.05
    )
  )
  
  limits <- range(
    unlist(
      lapply(
        c(
          panel_a_data[keys],
          panel_b_data[keys]
        ),
        function(x) x$time
      )
    )
  )
  
  # Explicitly include the beginning of the pre-disturbance period
  ticks <- sort(
    unique(
      c(
        -10,
        0,
        pretty(limits, n = 5)
      )
    )
  )
  
  ticks <- ticks[
    ticks >= limits[1] &
      ticks <= limits[2]
  ]
  
  
  # Draw a ribbon without joining across missing observations
  draw_ribbon <- function(
    time,
    lower,
    upper,
    colour
  ) {
    
    good <- which(
      is.finite(time) &
        is.finite(lower) &
        is.finite(upper)
    )
    
    if (length(good) == 0) {
      return(invisible(NULL))
    }
    
    chunks <- split(
      good,
      cumsum(
        c(
          TRUE,
          diff(good) > 1
        )
      )
    )
    
    for (idx in chunks) {
      
      if (length(idx) < 2) {
        next
      }
      
      polygon(
        c(
          time[idx],
          rev(time[idx])
        ),
        c(
          lower[idx],
          rev(upper[idx])
        ),
        col = colour,
        border = NA
      )
      
    }
    
  }
  
  
  draw_panel <- function(
    time,
    values,
    lower,
    upper,
    label,
    y_label
  ) {
    
    par(
      mar = c(4.6, 4.8, 2.2, 0.8)
    )
    
    plot(
      time,
      values[, 1],
      type = "n",
      xlim = limits,
      ylim = c(0, 100),
      xlab = "Relative time (generations)",
      ylab = y_label,
      cex.lab = 1.15,
      font.lab = 2,
      axes = FALSE,
      xaxs = "r",
      yaxs = "r"
    )
    
    
    
    # Confidence intervals are drawn behind the mean curves
    for (group in 1:3) {
      
      draw_ribbon(
        time,
        lower[, group],
        upper[, group],
        fills[group]
      )
      
    }
    
    abline(
      v = 0,
      col = "grey65",
      lty = 3,
      lwd = 1
    )
    
    for (group in 1:3) {
      
      lines(
        time,
        values[, group],
        col = colours[group],
        lty = line_types[group],
        lwd = if (group == 1) 2.2 else 2
      )
      
    }
    
    axis(
      side = 1,
      at = ticks,
      cex.axis = 0.9
    )
    
    axis(
      side = 2,
      at = seq(0, 100, 20),
      cex.axis = 0.9
    )
    
    box(bty = "l")
    
    title(
      main = label,
      adj = 0,
      line = 0.45,
      cex.main = 1,
      font.main = 2
    )
    
  }
  
  
  for (row in seq_along(grids)) {
    
    a <- panel_a_data[[keys[row]]]
    b <- panel_b_data[[keys[row]]]
    
    side <- grids[row]
    
    draw_panel(
      time = a$time,
      values = a$mean_cover,
      lower = a$ci_lower,
      upper = a$ci_upper,
      label = sprintf(
        "(a%d) %d \u00d7 %d grid",
        row,
        side,
        side
      ),
      y_label = "Plant cover (%)"
    )
    
    draw_panel(
      time = b$time,
      values = b$mean_richness,
      lower = b$ci_lower,
      upper = b$ci_upper,
      label = sprintf(
        "(b%d) %d \u00d7 %d grid",
        row,
        side,
        side
      ),
      y_label = "Species richness"
    )
    
  }
  
  
  # Shared legend below all six panels
  par(
    mar = c(0, 0, 0, 0)
  )
  
  plot.new()
  
  plot.window(
    xlim = c(0, 1),
    ylim = c(0, 1)
  )
  
  legend(
    x = 0.5,
    y = 0.5,
    xjust = 0.5,
    yjust = 0.5,
    
    legend = c(
      "All plants (a) / species (b)",
      "Short-range dispersers",
      "Long-range dispersers",
      "First disturbance",
      "95% CI of mean"
    ),
    
    col = c(colours, "grey65", "grey80"),
    text.col = "black",
    
    lty = c(line_types, 3, NA),
    lwd = c(2.5, 2.3, 2.3, 1.3, 1),
    
    pch = c(NA, NA, NA, NA, 22),
    pt.bg = c(NA, NA, NA, NA, "grey85"),
    pt.cex = 1.7,
    pt.lwd = 1,
    
    ncol = 2,
    bty = "n",
    cex = 1.10,
    seg.len = 2.4,
    x.intersp = 0.8,
    y.intersp = 1.05
  )
  
}


# 14. Save the combined figure and plotting data

output_dir <- file.path(
  "results",
  "part3"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


save_part3_combined <- function(
    filename,
    format
) {
  
  if (format == "pdf") {
    
    pdf(
      filename,
      width = 7.4,
      height = 9.8,
      pointsize = 13,
      useDingbats = FALSE
    )
    
  } else {
    
    png(
      filename,
      width = 7.4,
      height = 9.8,
      units = "in",
      res = 600,
      pointsize = 13,
      bg = "white"
    )
    
  }
  
  on.exit(
    dev.off(),
    add = TRUE
  )
  
  draw_part3_combined()
  
}


pdf_file <- file.path(
  output_dir,
  "part3_results_combined.pdf"
)

png_file <- file.path(
  output_dir,
  "part3_results_combined.png"
)

save_part3_combined(
  pdf_file,
  "pdf"
)

save_part3_combined(
  png_file,
  "png"
)

save(
  panel_a_data,
  panel_b_data,
  file = file.path(
    output_dir,
    "part3_plot_data_ci.rda"
  )
)

cat(
  "Saved PDF:",
  pdf_file,
  "\n"
)

cat(
  "Saved PNG:",
  png_file,
  "\n"
)

cat(
  "Ribbons: pointwise 95% confidence intervals for the means.\n"
)


# Preview in RStudio
tryCatch(
  draw_part3_combined(),
  
  error = function(e) {
    
    message(
      "Files saved. Enlarge the Plots pane and run ",
      "draw_part3_combined() to preview."
    )
    
  }
)


