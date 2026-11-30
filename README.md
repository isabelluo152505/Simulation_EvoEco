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





## Development diary

### 2026-11-30, 23:30 GMT — Catching up on lectures and writing Part 2 Panel A

#### Lecture review

I caught up on last week's lectures, including parts of coalescence algorithms that I had not understood. I asked the instructor about page 58 of the Lecture 7 slides and used ChatGPT to help explain questions from the lectures.

#### Approach and implementation for Part 2 Panel A

I started writing `code/part2/part2_neutral.R`. I used pseudocode to write out the main steps and followed them to write and improve the current code.

Following the coursework worksheet, I represented the community as an integer vector. Each position represents an individual, and the integer gives its species identity. At each update, I randomly chose two different positions: one for the dead individual and one for the parent. With probability `nu`, the replacement individual belongs to a new species. Otherwise, it inherits the parent's species identity.

I divided the main operations into three functions.

`neutral_step()` takes the current community, speciation probability and next available species identity, and returns the updated community and next available species identity.

`neutral_generation()` repeatedly calls the update function to complete one generation and returns the updated community and next available species identity. Following the coursework definition, one generation contains 50 updates when the community has 100 individuals.

`species_richness()` takes the community vector and returns the number of species by counting the different species identities.

I created two initial communities, each containing 100 individuals: one initially had 100 species, and the other initially had only one species. Both followed the same update rules and ran for 200 generations. I recorded species richness at the start and after each generation, giving 201 records for each initial condition.

I used a fixed random seed so that running the whole script again would reproduce the results.

#### Pseudocode

```text
SET J = 100, generations = 200, nu = 0.1
SET random seed = 123

DEFINE neutral_step:
    RANDOMLY choose different individuals for death and parenthood
    WITH probability nu, replace the dead individual with a new species
        and increase the next available species identity by 1
    OTHERWISE, the offspring inherits the parent's species identity
    RETURN the updated community and next available species identity

DEFINE neutral_generation:
    REPEAT J / 2 updates, continuing from each updated result
    RETURN the updated community and next available species identity

DEFINE species_richness:
    COUNT the different species identities and RETURN this number

FOR each initial condition: maximum or minimum species richness
    CREATE the initial community and set the next available species identity
    RECORD initial species richness

    REPEAT 200 generations:
        UPDATE the community using neutral_generation
        RECORD species richness using species_richness
    END REPEAT

    KEEP the 201 species richness records
END FOR
```

#### Small-scale checks

Following the coursework worksheet's guidance to test small functions separately, I used a community of six individuals to check one update. I chose six individuals so that I could easily see what changed at each position. Each check started from the following community:

```r
community <- c(1, 1, 2, 3, 3, 3)
```

In one run with `nu = 0.1`, the offspring inherited the parent's species identity, and the community became `c(3, 1, 2, 3, 3, 3)`.

After temporarily setting `nu = 1`, a new species with identity 4 appeared, and the community became `c(1, 1, 4, 3, 3, 3)`.

The number of individuals remained six in both checks. After the checks, I restored `nu` to 0.1.

#### Results

I did not expect the community starting with one species to eventually fluctuate within a similar range to the community starting with 100 species.

This result helped me understand that, although the initial communities were very different, the effect of the initial condition can gradually weaken under the same update rules. The two curves still have their own random fluctuations and do not need to overlap exactly.

The simulation and plotting code for Panel A has been written. Panel B has not yet been added.

#### AI use

I asked ChatGPT to explain the Part 2 requirements, give me some suggestions and inspiration, and help me organise the pseudocode. I wrote the current R code based on the pseudocode, with help from AI to check the code and identify and fix errors. AI also gave me hints when I got stuck.

Throughout this process, I continued asking GPT to explain definitions and code that I did not understand. I also asked AI to explain the lectures I missed last week to help me catch up and understand the material, and used AI to help organise the structure and formatting of the README.