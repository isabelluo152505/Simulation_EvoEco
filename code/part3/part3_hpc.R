# Part 3 - Batch simulations for HPC
# Run from the project root.
# The model file must have the PART3_HPC loading switch.

local({
  
  # 1. Batch settings
  
  grid_sizes <- c(20L, 100L, 50L)
  
  simulations_per_job <- 50L
  jobs_per_grid <- 10L
  
  # Each grid uses seeds 2026 to 2525
  seed_start <- 2026L
  
  
  # 2. Read the task number
  
  args <- commandArgs(trailingOnly = TRUE)
  
  if (length(args) > 0) {
    
    task_id <- as.integer(args[1])
    
  } else {
    
    # Allows a small test from the RStudio Console
    task_id <- as.integer(
      Sys.getenv(
        "PART3_TASK_ID",
        unset = NA_character_
      )
    )
    
  }
  
  stopifnot(
    length(task_id) == 1,
    !is.na(task_id),
    task_id >= 1,
    task_id <= length(grid_sizes) * jobs_per_grid
  )
  
  
  # 3. Assign the grid, batch and random seeds
  
  # Test mode runs only two simulations in a separate output folder
  test_mode <- Sys.getenv(
    "PART3_TEST",
    unset = "0"
  ) == "1"
  
  n_runs <- if (test_mode) {
    2L
  } else {
    simulations_per_job
  }
  
  # Tasks 1-10: 20 x 20
  # Tasks 11-20: 100 x 100
  grid_index <- (task_id - 1L) %/% jobs_per_grid + 1L
  
  batch_id <- (task_id - 1L) %% jobs_per_grid + 1L
  
  side <- grid_sizes[grid_index]
  
  first_rep <- (batch_id - 1L) * simulations_per_job + 1L
  
  replicate_ids <- first_rep + seq_len(n_runs) - 1L
  
  seeds <- seed_start + replicate_ids - 1L
  
  
  # 4. Load the model functions without running the local example or plots
  
  load_model <- function(path) {
    
    previous_mode <- Sys.getenv(
      "PART3_HPC",
      unset = NA_character_
    )
    
    # Restore the previous setting after loading
    on.exit({
      
      if (is.na(previous_mode)) {
        
        Sys.unsetenv("PART3_HPC")
        
      } else {
        
        Sys.setenv(PART3_HPC = previous_mode)
        
      }
      
    })
    
    Sys.setenv(PART3_HPC = "1")
    
    model <- new.env(parent = globalenv())
    
    sys.source(
      path,
      envir = model
    )
    
    return(model)
    
  }
  
  model_file <- "code/part3/part3_disturbance.R"
  
  model <- load_model(model_file)
  
  # Loading should define functions, not run the local simulation
  if (exists("result", envir = model, inherits = FALSE)) {
    
    stop(
      "The model ran its local example. ",
      "Add the PART3_HPC loading switch first."
    )
    
  }
  
  stopifnot(
    exists(
      "simulate_community",
      envir = model,
      inherits = FALSE
    )
  )
  
  
  # 5. Set the parameters for this grid
  
  model$grid_size <- side
  model$n_species <- 100L
  
  model$individuals_per_species <-
    side^2 / model$n_species
  
  model$n_periods <- 500L
  
  model$short_dispersal <- 1.5 * side / 20
  model$long_dispersal <- 2.5 * side / 20
  
  # Confirm the agreed disturbance and recovery settings
  stopifnot(
    model$shock_rate == 0.005,
    model$loss_fraction == 0.4,
    model$L == 2,
    model$p_g == 0.15,
    model$recovery_threshold == 0.8
  )
  
  
  # 6. Prepare output folders
  
  if (test_mode) {
    
    output_root <- file.path(
      "results",
      "part3",
      "hpc_local_test"
    )
    
  } else {
    
    output_root <- file.path(
      "results",
      "part3"
    )
    
  }
  
  raw_dir <- file.path(
    output_root,
    "hpc_raw"
  )
  
  summary_dir <- file.path(
    output_root,
    "hpc_summary"
  )
  
  dir.create(
    raw_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  dir.create(
    summary_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  filename <- sprintf(
    "part3_grid%d_batch%02d.rda",
    side,
    batch_id
  )
  
  raw_file <- file.path(
    raw_dir,
    filename
  )
  
  summary_file <- file.path(
    summary_dir,
    filename
  )
  
  # Prevent accidentally overwriting formal results
  if (
    !test_mode &&
    (file.exists(raw_file) || file.exists(summary_file))
  ) {
    
    stop(
      "Output already exists for this task: ",
      filename
    )
    
  }
  
  
  # 7. Prepare smaller summaries for plotting
  # Full results are saved separately.
  
  summarise_run <- function(run) {
    
    events <- lapply(
      run$events,
      function(event) {
        
        # Retain species counts immediately before and after clearing
        event$species_before <- tabulate(
          event$community_before,
          nbins = 100
        )
        
        event$species_after <- tabulate(
          event$community_after,
          nbins = 100
        )
        
        # Full maps remain available in the raw results
        event$community_before <- NULL
        event$community_after <- NULL
        
        return(event)
        
      }
    )
    
    return(list(
      parameters = run$parameters,
      time_series = run$time_series,
      species_counts = run$species_counts,
      shock_counts = run$shock_counts,
      restricted_cells = run$restricted_cells,
      seed_history = run$seed_history,
      events = events
    ))
    
  }
  
  
  # 8. Run the assigned simulations
  
  cat(
    "Task:", task_id,
    "| Grid:", side, "x", side,
    "| Batch:", batch_id,
    "| Simulations:", n_runs,
    "| Test mode:", test_mode,
    "\n"
  )
  
  cat(
    "Seeds:",
    paste(seeds, collapse = ", "),
    "\n"
  )
  
  flush.console()
  
  raw_results <- vector(
    "list",
    n_runs
  )
  
  started <- proc.time()[["elapsed"]]
  
  for (i in seq_len(n_runs)) {
    
    run <- model$simulate_community(
      seeds[i]
    )
    
    # Check the output before retaining it
    stopifnot(
      
      run$parameters$grid_size == side,
      run$parameters$n_species == 100,
      
      all(
        run$species_counts[1, ] == side^2 / 100
      ),
      
      nrow(run$species_counts) == 501,
      
      all(
        rowSums(run$species_counts) <= side^2
      ),
      
      length(run$events) == sum(run$shock_counts)
      
    )
    
    raw_results[[i]] <- run
    
    if (i %% 5L == 0L || i == n_runs) {
      
      cat(
        "Completed",
        i,
        "of",
        n_runs,
        "simulations\n"
      )
      
      flush.console()
      
    }
    
  }
  
  
  # 9. Create summaries and record batch information
  
  batch_summary <- lapply(
    raw_results,
    summarise_run
  )
  
  metadata <- list(
    task_id = task_id,
    grid_size = side,
    batch_id = batch_id,
    replicate_ids = replicate_ids,
    seeds = seeds,
    test_mode = test_mode,
    simulations_per_job = simulations_per_job,
    jobs_per_grid = jobs_per_grid,
    model_md5 = unname(tools::md5sum(model_file)),
    R_version = R.version.string,
    RNG_kind = RNGkind(),
    simulation_seconds =
      proc.time()[["elapsed"]] - started
  )
  
  
  # 10. Save full results and plotting summaries
  
  save(
    raw_results,
    metadata,
    file = raw_file
  )
  
  save(
    batch_summary,
    metadata,
    file = summary_file
  )
  
  cat(
    "Saved full results:",
    raw_file,
    "\n"
  )
  
  cat(
    "Saved plotting summary:",
    summary_file,
    "\n"
  )
  
  cat(
    "Total elapsed seconds:",
    proc.time()[["elapsed"]] - started,
    "\n"
  )
  
})

