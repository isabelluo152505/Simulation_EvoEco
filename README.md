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


## Development diary

### 2026-12-01, 23:40 GMT — Writing Part 2 Panel B and adding tests

#### Panel B: Species abundance distribution

I continued working on Panel B in `part2_neutral.R`. The aim was to compare the mean species abundance distributions at dynamic equilibrium from the two initial communities.

I used the following pseudocode to describe the main steps for Panel B:

```text
SET community size, number of generations, speciation probability, seed and burn-in.

DEFINE species_octaves:
    Count the number of individuals belonging to each species.
    Group abundances into intervals: 1, 2–3, 4–7, 8–15, and so on.
    RETURN the number of species in each interval.

SET the random seed.

FOR each initial condition: maximum and minimum initial species richness:
    Create the initial community and set the next species ID.
    Set the total counts for each octave and the sample count to zero.

    FOR each generation:
        Update the community and the next species ID.
        Keep recording species richness for Panel A.

        IF the generation is after burn-in:
            Calculate the octave counts and add them to the totals.
            Increase the sample count by one.

    Divide the total count for each octave by the sample count.

PLOT the means from both initial conditions as side-by-side bars.
ADD numerical labels above the bars.
```

I first used the small community `c(1, 1, 2, 3, 3, 3)` and `table()` to count the individuals belonging to each species. I then grouped the abundances into octaves such as `1`, `2–3` and `4–7`, following the coursework worksheet. The expected octave counts were `c(1, 2, 0)`, which matched the output from `species_octaves()`.

I kept the simulation process for Panel A and added a step to count the individuals belonging to each species and group these abundances into octaves. I currently use the first 100 generations as burn-in and collect octave counts from generations 101–200. I calculate the mean across these 100 observations for each initial condition and display the results as side-by-side bars. I also added numerical labels above the bars.

#### Prediction and results

I expected the mean species abundance distributions from the two initial communities to be similar at dynamic equilibrium, because both simulations use the same parameters and update rules, with only the initial species composition differing.

The resulting distributions were broadly similar. For example, the mean counts for the species abundance = 1 group were 9.92 and 9.81, while those for the species abundance 2–3 group were 6.62 and 7.02. The results generally matched my expectation, although the values were not identical in every group. Both distributions showed more low-abundance species and fewer high-abundance species.

#### Basic function and Panel B tests

I created a separate file, `part2_neutral_tests.R`, using `stopifnot()` to check expected conditions automatically. The tests checked species richness and octave counts, whether a single update followed the model rules when `nu = 0` and `nu = 1`, and whether one generation for six individuals performed three updates and correctly passed on the next species ID. I also checked that the same inputs and random seed reproduced the same result.

For Panel B, I checked that both initial conditions provided 100 observations after burn-in. I then repeated the simulations using the original seed, stored the octave counts from every generation in a matrix, selected generations 101–200, and recalculated the means using `colMeans()`. These matched the results obtained by adding the counts and dividing by the number of observations in the original code.

All these tests passed. These checks currently cover the basic functions, sample counts and mean calculations, but I have not yet fully checked whether the burn-in period is sufficient. Further checks are needed for different parameter values, the runtime of the final script and PDF output.

#### AI use

I used ChatGPT to help me understand the Panel B requirements, the meaning of octaves, and the purpose and meaning of burn-in. I also asked AI to help organise the pseudocode, explain unit tests. When I write the final code based on the pseudocode, ChatGPT gave explanations and hints when I got stuck. I also asked AI to help identify errors that could affect code execution. I ran the tests in RStudio and confirmed that the checks above passed based on the actual output. I also used AI to help organise the structure and wording of the README.


## Development diary

### 2026-12-02, 23：30 GMT — Adding tests on Part2_neutral_test

#### Testing plan

I reviewed the coverage of yesterday's tests and continued adding checks to `part2_neutral_tests.R`. Yesterday's tests mainly covered the basic functions, along with the sample counts and mean calculations for Panel B. Today, I added checks for Panel A records, multiple generations, octave boundaries and different parameter values.

#### Panel A records and generation-by-generation comparison

I added checks for `richness_high` and `richness_low`, confirming that both contain `n_generations + 1` records, including the initial state; that the initial species richness values are `J` and `1`, respectively; and that all recorded values are integers between `1` and `J`.

I then repeated the simulations from both initial communities using the original random seed. For each generation, I counted species directly using `length(unique(...))` and compared each value with the original time series. This checked the species counts, where they were stored, and whether both time series could be reproduced.

#### Multiple generations and new species IDs

I used small communities of six individuals to check the results of running ten consecutive generations with `nu = 0`. I expected a single-species community to remain a single-species community, while species richness could not increase in a community starting with multiple species. I also checked that community size remained unchanged and that no new species IDs were used.

I also set `nu` to `1` and ran twelve consecutive updates in which speciation was certain. I checked that each update changed only one position and that new species IDs increased correctly without being reused. The tests recorded all previously used IDs, including those belonging to species that later disappeared, so these IDs would not be reused as new IDs.

#### Octave grouping and different parameters

I used examples with abundances of `3`, `4`, `7` and `8` to check whether values at the grouping boundaries entered the correct octave. For example, an abundance of `3` should enter the `2–3` group, an abundance of `4` should enter the `4–7` group, and an abundance of `8` should enter the `8–15` group.

I also created a mixed community containing these abundances and checked the grouping results, along with whether the sum of the counts across all groups equalled the total number of species in the community.

I then checked four parameter combinations: `J = 2`, 5 generations and `nu = 0`; `J = 9`, 12 generations and `nu = 1`; `J = 60`, 35 generations and `nu = 0.03`; and `J = 180`, 60 generations and `nu = 0.25`. Each combination was checked from both initial conditions. For every generation, I checked community size, species IDs, species richness and octave counts. All four parameter checks passed.

#### Burn-in and parameter checks

I kept `burn_in = 100` and retained yesterday's checks of the sample counts and mean calculations across the full period from generations 101–200. These checks confirmed that the program collected and calculated the data according to the settings.

While checking how the code worked with different parameters, I considered that burn-in could be greater than or equal to the total simulation duration. I therefore added parameter checks to `part2_neutral.R`, requiring the number of generations to be a positive integer, burn-in to be a non-negative integer, and burn-in to be smaller than the total number of generations. This prevents all records from being skipped, leaving no data for calculating the mean.

#### AI use

I used ChatGPT to suggest tests based on my model functions and help identify what needed to be checked. I also asked AI to provide hints and explanations while I wrote the test code, help check file path issues, and organise the README structure.