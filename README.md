#LIFE70065 Scientific Computing and Simulation for Ecology and Evolution

## Development diary

### 2026-11-29, 23:50 GMT — Part 1 model debugging, simulations and project organisation

I have debugged the model, run local simulations and HPC jobs, and completed the folder reorganisation and code-path updates.

#### Changes to `demographic.R`

Comparing my version with the code provided by the instructor, I changed two lines.

In `survival_maturation()`, I replaced:

```r
new_state <- sum_vect(new_state, individuals_count)
```

with:

```r
new_state <- new_state + individuals_count
```

The local simulation reported that `sum_vect()` could not be found, and I could not find a definition for this function. I therefore used R’s vector addition to accumulate the numbers of individuals in each life stage into the new population state.

In `multinomial()`, I replaced:

```r
x = as.vector(rmultinom(n=11, pool, probd))
```

with:

```r
x = as.vector(rmultinom(n=1, size=pool, prob=probd))
```

The original code generated eleven multinomial samples, but the subsequent code only retained the relevant life-stage counts from the first sample. I changed this to one sample to avoid unnecessary sampling and explicitly named the `size` and `prob` arguments.

After these changes, the stochastic simulation ran successfully. A simulation of 24 time steps returned 25 population values because the first value represents the initial population at time zero.

#### Approach to local simulations and HPC runs

My approach was to run a small number of simulations locally first, check that the model executed successfully and examine the deterministic and stochastic trajectories, before using HPC for larger numbers of repeated simulations. I kept the model functions in `demographic.R` and set parameters and called these functions from separate scripts, allowing the same model to be used with different initial conditions.

In `part1_test.R`, I simulated populations starting with either 10 or 100 adults over 24 time steps. For each initial condition, I generated one deterministic trajectory and initially ran ten stochastic simulations, later reducing this to five. I used the fixed random seed `123` so that the results could be reproduced under the same settings.

I plotted these trajectories on the same axes, using red and blue to distinguish initial population sizes, solid and dashed lines to distinguish deterministic and stochastic simulations, and a logarithmic y-axis. The associated data were saved as `panel_a.rda` for subsequent plotting.

Before submitting the HPC jobs, I also tested the batch script separately. I set `PBS_ARRAY_INDEX` to 1 locally so that the script could read a task index, set the random seed and successfully generate a test file named `results_1.rda`.

I then submitted twenty array tasks. Each task used its own index as its random seed and ran 40 simulations of 120 time steps for each initial adult population size of 3, 10, 30 and 100. This provided 800 simulations per initial population size and 3,200 simulations overall.

After the run, I downloaded twenty result files and forty output and error log files. For this update, I am including three `.e` files and three `.o` files as examples of the run records, together with the shell script. The remaining logs are retained locally. Saving the simulation outputs allows the analysis to be repeated without rerunning the HPC simulations.

The local test and the first HPC task used the same index and seed, resulting in two copies of `results_1.rda` containing identical data. After confirming that their contents matched, I deleted the initial local test copy and retained the HPC version.

#### Folder organisation and plot adjustments

Finally, I reorganised the project into `code`, `results` and `logs`, with `part1`, `part2` and `part3` subdirectories inside each. I updated the corresponding code paths to work from the project root and resolved a file-reading error caused by the working-directory setting.

I also adjusted the layouts of the two separate plots and moved the percentage labels in Panel B to prevent them from overlapping the connecting line. The combined figure is not yet finalised, so I have deferred further work on it and excluded the unfinished combined-figure script from this update.

I will subsequently adjust the font sizes of the titles, axis labels, tick labels and legends to improve readability in the final report.

#### AI use and reflection

I used ChatGPT to help explain the model functions, identify the missing-function problem, review the multinomial sampling call, and work through the local testing and HPC workflow. I also used it to understand error messages and clarify concepts from the lectures that I found difficult to understand.

During the reorganisation, I also used AI to compare duplicate result files, check file paths and compare the instructor’s version of `demographic.R` with my modified version line by line to confirm the actual changes.

Some suggestions for combining the plots introduced unnecessary complexity and did not produce the intended result. I stopped those adjustments, retained the two separately plotted panels, and prioritised organising and documenting the current work.