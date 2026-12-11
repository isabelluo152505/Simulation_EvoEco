# LIFE70065 Scientific Computing and Simulation for Ecology and Evolution

## Project overview

This repository contains the R code, simulation outputs, figures, final report and HPC run records for the three parts of the coursework.

- **Part 1: Demographic population model.** Compares deterministic and stochastic population dynamics and uses HPC simulations to estimate extinction probabilities for different initial population sizes. The stretch goal adds shared environmental variation alongside individual demographic stochasticity.
- **Part 2: Neutral community model.** Compares community dynamics and equilibrium species abundance distributions from maximum and minimum initial species richness. The stretch goal uses backward-lineage methods to calculate expected richness and sample equilibrium communities.
- **Part 3: Community recovery after disturbance.** Uses a spatially explicit individual-based model to compare plant cover and species richness between short-range and long-range dispersers across different grid sizes.

The final report is saved as `results/results.pdf`. The development process, model choices, predictions, testing and AI use are documented in the **Development diary** below.

## Software requirements

- **R:** All calculations and plotting use functions included with R. No additional R packages need to be installed.
- **RStudio:** Optional, for running scripts and viewing figures.
- **Git:** For obtaining the repository and version control.

The completed HPC runs used Bash, the PBS scheduler and the `R/4.4.1-gfbf-2023b` module. HPC access is not required to reproduce the final figures from the saved results.

## Repository structure

| Path | Contents |
|---|---|
| `README.md` | Project overview, usage instructions and development diary |
| `.gitignore` | Excludes local RStudio and R session files |
| `Silmulation_EvoEco.Rproj` | RStudio project file |
| `code/part1/` | Demographic model, environmental extension, plotting, tests and HPC scripts |
| `code/part2/` | Neutral model, coalescence extension and tests |
| `code/part3/` | Disturbance-recovery model, HPC batches, result processing and tests |
| `results/part1/` | Part 1 HPC results, plotting data and figures |
| `results/part2/` | Part 2 figures |
| `results/part3/` | Part 3 HPC summaries, plotting data, results figure and conceptual diagram |
| `results/results.pdf` | Final report |
| `logs/part1/` | Sample Part 1 HPC output and error logs |
| `logs/part3/` | Part 3 HPC output and error logs |

## Working directory

All relative paths assume that the working directory is the **repository root**.

In RStudio, open `Silmulation_EvoEco.Rproj` from the repository root, then run the commands below in the **R Console**. Check the working directory with:

```r
getwd()
```

This directory should contain `code`, `results` and `README.md`.

## Reproducing the final results figures

Using the saved data, run:

```r
source("code/part1/part1_stretch.R")

source("code/part2/part2_neutral.R")

source("code/part3/part3_results.R")
```

The final combined figures are saved as:

| Part | PDF | PNG |
|---|---|---|
| Part 1 | `results/part1/part1_figure_stretch.pdf` | `results/part1/part1_figure_stretch.png` |
| Part 2 | `results/part2/part2_figure.pdf` | `results/part2/part2_figure.png` |
| Part 3 | `results/part3/part3_results_combined.pdf` | `results/part3/part3_results_combined.png` |

These scripts regenerate the corresponding output files.

The conceptual diagram is saved as `results/part3/part3_conceptual_diagram.png` and is not redrawn by these R scripts. The final report, `results/results.pdf`, is assembled separately and is also not generated automatically by these scripts.

## Part 1: Files and usage

| File | Purpose and inputs | Outputs |
|---|---|---|
| `demographic.R` | Defines deterministic and demographic stochastic model functions, loaded by other scripts | R functions; no files saved directly |
| `part1_test.R` | Uses model parameters to generate local deterministic and stochastic trajectories for visual checking | `panel_a.rda` and a preview plot |
| `part1_hpc.R` | Reads the task index and random seed from `PBS_ARRAY_INDEX` and runs extinction simulations | `results_<task index>.rda` |
| `run_part1.sh` | Loads the R module and specifies array tasks 1–20 | HPC output and error logs |
| `part1_results.R` | Reads `results_1.rda` to `results_20.rda` and calculates extinction probabilities | `panel_b.rda` and a preview plot |
| `part1_figure.R` | Reads `panel_a.rda` and `panel_b.rda` | Original individual panels and `part1_figure.pdf/.png` |
| `part1_environment.R` | Defines the environmental stochasticity model, loaded by the stretch script | R functions; no files saved directly |
| `part1_stretch.R` | Reads both panel data files, runs environmental-model examples and combines the panels | `part1_figure_stretch.pdf/.png` and `part1_environment_examples.rda` |
| `part1_environment_tests.R` | Automatically runs the stretch script and checks the added mechanism | Test messages; also regenerates the stretch outputs |

The result files listed above are stored in `results/part1/`.

To regenerate the original local trajectories, process the saved HPC batches and draw the original figures, run:

```r
source("code/part1/part1_test.R")
source("code/part1/part1_results.R")
source("code/part1/part1_figure.R")
```

To generate the final figure including the stretch goal:

```r
source("code/part1/part1_stretch.R")
```

To test the added mechanism:

```r
source("code/part1/part1_environment_tests.R")
```

The function files are loaded automatically by the main scripts. They can also be loaded separately:

```r
source("code/part1/demographic.R")
source("code/part1/part1_environment.R")
```

`part1_hpc.R` is intended for PBS array jobs rather than ordinary local execution. It checks that the task index is an integer from 1 to 20 and provides a clear error message if it is invalid.

Panel A of the final figure includes the environmental extension. Panel B continues to use the original demographic stochasticity HPC results, with 800 simulations per initial population size.

## Part 2: Files and usage

| File | Purpose and inputs | Outputs |
|---|---|---|
| `part2_neutral.R` | Uses parameters at the top of the file to run forward simulations from both initial conditions and call the coalescence functions | Individual panels and `part2_figure.pdf/.png` |
| `part2_coalescence.R` | Defines backward-lineage richness expectations and independent equilibrium abundance sampling | R functions; no files saved directly |
| `part2_neutral_tests.R` | Automatically loads the main script and checks the model, sampling averages, parameter settings and coalescence | Test messages; also regenerates the figures |

Outputs are stored in `results/part2/`. No external data files or HPC results are required.

Run the main script:

```r
source("code/part2/part2_neutral.R")
```

Run the tests:

```r
source("code/part2/part2_neutral_tests.R")
```

To load only the coalescence functions:

```r
source("code/part2/part2_coalescence.R")
```

Default parameters are `J = 100`, `n_generations = 200` and `nu = 0.1`. Burn-in is automatically set to half the simulation duration. The Panel B coalescence mean uses 1,000 independent equilibrium samples. Parameters are grouped at the top of the main script.

## Part 3: Files and usage

| File | Purpose and inputs | Outputs |
|---|---|---|
| `part3_disturbance.R` | Defines the model functions and runs one local simulation by default | `part3_local_seed2026.rda` and preview plots |
| `part3_test.R` | Automatically loads the model, generates a local result and checks disturbance and recovery rules | Local simulation output and test messages |
| `part3_hpc.R` | Assigns the grid, batch and random seeds using a task index | Full results and plotting summaries for each batch |
| `run_part3.sh` | Loads the R module and passes the PBS array index to the HPC script | HPC output and error logs |
| `part3_results.R` | Reads the 30 HPC summary files, checks the data and calculates means and confidence intervals | Final PDF, PNG and `part3_plot_data_ci.rda` |

Run one local simulation:

```r
Sys.unsetenv("PART3_HPC")
source("code/part3/part3_disturbance.R")
```

Run the model tests:

```r
source("code/part3/part3_test.R")
```

The test script loads the model and generates a fresh local `result` automatically. Running the model file manually beforehand is not required.

Reproduce the final results figure:

```r
source("code/part3/part3_results.R")
```

This reads 30 files from `results/part3/hpc_summary/`:

| Grid | File range |
|---|---|
| 20 × 20 | `part3_grid20_batch01.rda` to `part3_grid20_batch10.rda` |
| 50 × 50 | `part3_grid50_batch01.rda` to `part3_grid50_batch10.rda` |
| 100 × 100 | `part3_grid100_batch01.rda` to `part3_grid100_batch10.rda` |

Each file contains 50 simulations, giving 500 simulations per grid and 1,500 simulations overall. The final plotting stage requires these summaries, not the full `hpc_raw` files.

### Optional local check of the batch script

This check is not required to reproduce the final figure. It runs two simulations for each grid and saves them in a separate test directory:

```r
Sys.setenv(PART3_TEST = "1")

for (task in c(1, 11, 21)) {

  Sys.setenv(
    PART3_TASK_ID = as.character(task)
  )

  source("code/part3/part3_hpc.R")

}

Sys.unsetenv(c("PART3_TEST", "PART3_TASK_ID"))
```

Test outputs are saved in:

```text
results/part3/hpc_local_test/hpc_raw/
results/part3/hpc_local_test/hpc_summary/
```

These test files are not used to calculate the final figures.

## HPC simulation records

The Part 1 and Part 3 HPC simulations have already been completed. The repository retains submission scripts, run logs and the RDA files needed to reproduce the final analysis. Use these saved results to reproduce the figures; resubmitting the HPC jobs is not required.

Part 1 used 20 tasks, each running 40 simulations for each of four initial population sizes, giving 3,200 simulations overall.

Part 3 completed 500 simulations for each of three grid sizes, with 500 generations per simulation, giving 1,500 simulations overall.

## Development records

Model changes, code fixes, testing methods and results are documented in the development diary below. Commands for running the tests are provided in the usage instructions above.

## AI use

The specific purposes of AI assistance, associated checks and reflections are documented in the **AI use** sections of the development diary entries below.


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



## Development diary

### 2026-12-03, 23:40 GMT — Part 3 literature preparation, initial ideas and discussion of model mechanisms

#### Understanding the task and biological rationale

Today I checked the Part 3 assignment requirements, reviewed the microproject introduction in Lecture 6, and began considering how to use my existing experience with individual-based models to formulate a small question with a biological rationale that could be answered through stochastic simulation. I confirmed that the final report needs to include a literature background, model methods, a conceptual diagram, a multi-panel results figure, a discussion and Harvard-style references, and that HPC must be used.

I specifically asked about the meaning of “biological rationale”. I understand that this requires explaining the connection between the research question and biological phenomena, and why the birth, death, resource or movement rules in the model are suitable for representing the process being studied. I need to explain which biological processes the model retains, which factors it temporarily leaves out, and why these choices are suitable for answering my question.

I also reviewed the basic assumptions of neutral theory: in a simple neutral model, individuals of different species have equal opportunities at the individual level, but the number of individuals of each species can differ. Random birth, death and movement alone can make some species common and cause others to disappear from the community. This provides a starting point for comparison when further considering slight differences in abilities between species.

#### Searching the literature and preparing reading materials

I chose habitat loss, meaning a reduction in the habitat available to organisms, from the directions listed by the instructor as a source of inspiration. I downloaded four papers and used AI to help me read their abstracts and main research content and gain a basic understanding of their models, as preparation for further reading and topic selection. This stage mainly involved literature preparation and clarifying concepts.

Halley and Iwasa (2011) used a neutral model to study the rate of species loss following habitat loss. The authors represented habitat loss as a decline in the number of individuals that could be supported, and then studied how random birth and death cause species richness to change over time. The model assumes a closed community, with no immigration of individuals from outside and no speciation, and considers the influence of the initial species abundance distribution on the results. This paper provided a reference for using simple birth–death processes to study how species gradually disappear over time following habitat loss.

Wu et al. (2020) developed a time-dependent stochastic neutral model to study how birth, death, immigration and emigration jointly influence species loss in a local area. The authors also considered the effects of the degree of habitat destruction and the initial species abundance distribution. This paper helped me understand that immigration of individuals from elsewhere does not necessarily cause losses and may also allow species that have already disappeared locally to reappear, so it is necessary to distinguish immigration from harmful invasions by non-native species.

Thompson et al. (2019) used spatial neutral models and mathematical analysis to study how species richness changes following habitat loss and fragmentation. The authors considered both how many individuals the remaining habitat could support and how easily individuals could move between these spaces, and used individual-based simulations to test the predictions of their formulas. This paper reminded me that, in addition to the total amount of remaining habitat, spatial distribution and individual movement may also need to be considered.

de Jager and Pos (2026) used an individual-based model to compare situations in which all species have the same dispersal ability with situations in which different species have different dispersal abilities. The authors varied the amount and spatial distribution of habitat loss to study how these conditions influence immediate species loss and losses that continue to occur afterwards. This paper helped me consider how differences in abilities between species interact with habitat changes to influence outcomes, and why the temporal and spatial scope of the study needs to be clearly defined.

#### Candidate ideas I proposed

**Resource decline and crowding pressure.** I considered habitat loss leading to reduced resource availability as the background, for example starting with 100 units of resources and then gradually reducing them. During the discussion, I combined resource decline and crowding into one possible mechanism: if the number of individuals does not immediately decline along with resources, the average amount of resources available to each individual will decrease. This pressure could be expressed in terms of the current number of individuals relative to the resource supply; if crowding in physical space is being studied, the meaning of area or location would also need to be clearly defined.

**Differences in the ability to compete for resources.** I proposed that different individuals or species might have different abilities to acquire resources. This idea needs to be translated into clearly defined stochastic rules, such as giving some individuals a slightly higher chance of acquiring resources, rather than directly specifying that they will always win. Only then can simulations be used to observe whether differences in competitive ability affect the chances of species persisting.

**The effect of population size.** I wanted to study whether a species initially having more or fewer individuals would affect the probability and rate of its disappearance. I distinguished the total number of individuals in the entire community from the number of individuals belonging to a particular species. The former changes the size of the entire community, while the latter is the population size difference I am interested in here. At the same time, I need to distinguish the number of individuals that die from the disappearance of an entire species from the community: even if a larger population loses more individuals, it does not necessarily reach zero more quickly. The finding of Wu et al. (2020) that higher initial abundance can slow population extinction provided a reference for this idea.

**Tolerance of environmental change.** I proposed that, after habitat becomes smaller, different populations might differ slightly in their sensitivity: some might be more vulnerable, while others might withstand a greater decline in resources. This idea could initially be represented as differences between species in their mortality or reproductive responses to resource shortages, without immediately simulating genetic change or evolution. The study by de Jager and Pos (2026), in which different existing dispersal traits perform differently after environmental change, provided inspiration for understanding this distinction.

#### Distinguishing numerical advantage, competitive ability and tolerance

After the discussion, I separated three possible advantages: numerical advantage means that a species has more individuals; competitive ability means that an individual can acquire resources more easily; and tolerance means that an individual is less affected when resources are insufficient. These factors do not need to be assumed to always change together.

I also asked how to quantify being “better at acquiring resources”. ChatGPT explained this using competition weights; for example, when two individuals with weights of 1 and 1.1 compete for the same unit of resource, their probabilities of acquiring it can be calculated from their relative weights. These values were only examples to explain the method; they have not become model parameters and were not estimated from real data. If this mechanism is adopted later, I will need to explain what the parameters represent and describe their basis in the literature or their exploratory settings.

#### Current status and next steps

Today I have not yet finalised the research question, implemented the candidate mechanisms above or run Part 3 simulations. My current ideas focus on a common question: after habitat loss, why are some populations more likely to persist than others? Resource pressure, initial numbers of individuals, competitive ability and tolerance are several possible influencing factors that I proposed.

Next, I plan to discuss with the instructor which factors are most appropriate to retain in this project, then select one main question and clarify the conditions to compare and the outcomes to record. The records I am currently considering include the number of individuals of each species, the number of original species remaining, and whether local extinction occurs within a specified observation period. Once the question is decided, I will start trial runs with a simple version and use the results to plan subsequent simulations and HPC runs.

#### AI use

I used ChatGPT to help me understand the assignment requirements and explain biological rationale. AI helped me read paper abstracts, locate key figures, explain model assumptions, and distinguish immigration from invasion, community size from the population size of a single species, and competitive ability from tolerance.

Resource decline, crowding, resource competition, population size and differences in tolerance were candidate ideas that I proposed during the discussion. AI helped me organise the connections between them and used competition weights to explain one possible way of quantifying competitive ability.

## References

de Jager, M. and Pos, E.T. (2026) ‘Variation in species’ dispersal capacities amplifies effects of habitat loss and fragmentation on biodiversity loss’, *Ecosphere*, 17(1), e70516. [https://doi.org/10.1002/ecs2.70516](https://doi.org/10.1002/ecs2.70516).

Halley, J.M. and Iwasa, Y. (2011) ‘Neutral theory as a predictor of avifaunal extinctions after habitat loss’, *Proceedings of the National Academy of Sciences*, 108(6), pp. 2316–2321. [https://doi.org/10.1073/pnas.1011217108](https://doi.org/10.1073/pnas.1011217108).

Thompson, S.E.D., Chisholm, R.A. and Rosindell, J. (2019) ‘Characterising extinction debt following habitat fragmentation using neutral theory’, *Ecology Letters*, 22(12), pp. 2087–2096. [https://doi.org/10.1111/ele.13398](https://doi.org/10.1111/ele.13398).

Wu, Y., Chen, Y., Chang, S.-C., Chen, Y.-F. and Shen, T.-J. (2020) ‘Extinction debt in local habitats: quantifying the roles of random drift, immigration and emigration’, *Royal Society Open Science*, 7(1), 191039. [https://doi.org/10.1098/rsos.191039](https://doi.org/10.1098/rsos.191039






## Development diary

### 2026-12-04, 23:48 GMT — Adding Part 2 parameter tests, organising Part 1 and Part 2 figures, and continuing discussions of the Part 3 topic

#### Part 2: Adding a parameter test for a larger community

Today I continued checking whether Part 2 could run correctly with different parameters, adding a case with `J = 500` to the original four parameter tests to check whether the model could still run correctly when community size increased substantially. I increased the total number of individuals in the community to 500 while keeping `n_generations = 200` and `nu = 0.1`.

The additional case continued to check both initial conditions and used the existing checks for each generation, including the total number of individuals, species IDs, species richness and octave statistics. The output showed that the original four parameter cases and the additional case with `J = 500` all passed the checks.

#### Part 2: Organising the figures and exporting files for the report

I organised the plotting and export section of Part 2, saving Panel A and Panel B separately as PDFs and arranging the two panels vertically to combine them into one complete figure. I also exported a high-resolution PNG for later insertion into the report.

The output files were saved in `results/part2/`, including:

- `panel_a.pdf`
- `panel_b.pdf`
- `part2_figure.pdf`
- `part2_figure.png`

I added A and B labels to the figure and adjusted the fonts, legends, axes and numerical labels above the bars so that the figures would remain easy to read when resized for the report. I also further distinguished between a figure and a panel: the complete figure contains two panels, each showing different results.

This work retained the original model parameters, random seed and simulation rules. Panel A still compares the time series from the maximum and minimum initial species richness conditions; Panel B still uses `burn_in = 100`, averaging the octave counts over generations 101–200.

#### Part 1: Standardising the figure format and adjusting numerical labels

I organised the Part 1 figures according to the same report layout requirements, using the previously saved `panel_a.rda` and `panel_b.rda` to recreate the plots, exporting the two panels separately and then combining them vertically into one figure. This work used the existing simulation results, without submitting another HPC job.

The output files were saved in `results/part1/`, including:

- `panel_a.pdf`
- `panel_b.pdf`
- `part1_figure.pdf`
- `part1_figure.png`

I checked the font sizes, legend positions and readability of the numerical labels, and changed all percentage labels in Panel B to black to distinguish them from the red curve. I also moved the 6.25% label slightly upwards to reduce its overlap with the curve.

#### Part 3: Reconsidering the research question and ideas from the literature

Today I continued discussing the research direction for Part 3 and reconsidered the instructor’s feedback about keeping the model simple while proposing a question with greater potential for exploration. I wanted to translate the relatively broad ideas of resource pressure and differences in abilities into parameters that could be explicitly changed and outcomes that could be recorded from simulations.

I continued searching for and discussing literature related to habitat loss, dispersal ability and fecundity, and revisited relevant studies found previously. Among these, the approach of de Jager and Pos (2026), which compares dispersal abilities among species, is closely related to the direction I am currently interested in. I used AI to help me understand the abstracts and model ideas of relevant papers as preparation for further reading and model design.

#### Part 3: Considering seed production and dispersal distance

The candidate direction I am currently most interested in is: when the number of places where plants can live decreases, how do differences in seed production and dispersal distance affect the chances of species persisting? I would like to consider both traits and further assess whether such a model can be completed within the available time.

During the discussion, I distinguished between two parameters:

- **Seed production**: how many seeds each individual plant produces.
- **Dispersal distance**: how far seeds can typically travel.

I also further distinguished between producing seeds, seeds reaching a particular location, and seeds successfully establishing as new individuals. Producing more seeds and dispersing farther affect different stages, which need to be explicitly represented in the model rules.

I proposed a hypothesis to be tested: under certain patterns of habitat loss, species with shorter seed dispersal distances may be more likely to persist than species with longer dispersal distances.

The outcomes I am currently considering recording include the number of individuals of each species, the proportion of the original species still present after a specified time, and the number of species remaining within different strategy groups. I also need to distinguish species-level persistence from individual-level survival to avoid directly interpreting a larger total number of individuals as the retention of more species.

#### Current status and next steps

Today I completed the additional Part 2 parameter test and organised and exported the Part 1 and Part 2 figures. Part 3 remains at the literature preparation and model design stage, and the research question has not yet been finalised. I plan to continue reading relevant literature tomorrow.

#### AI use

I used ChatGPT to help clarify the purpose of the parameter tests and assist with adding the test case with `J = 500`. I used AI to help me adjust fonts, layouts and numerical label positions.

For Part 3, I used AI to help find relevant papers, explain abstracts and model ideas, and organise the relationships between seed production, dispersal distance, habitat loss and species persistence. I also used AI to help organise the structure of this development diary entry.





### 2026-12-05, 23:27 GMT — Part 2 stretch goal and literature reading and topic development for Part 3

#### Research objective and implementation approach

Today I began working through the coalescence stretch goal for Part 2. This task involves using backward tracing of ancestral lineages to generate part or all of the neutral model figure and exploring how to improve computational efficiency for larger communities. I focused this stage of the work on Panel A, calculating the expected species richness through time under two initial conditions and comparing these expectations with forward stochastic simulations in the same plot.

I followed the hints and guidance provided by ChatGPT to work through the implementation: starting from the J individuals at the observation time, tracing their ancestry backwards, and calculating the probabilities of different lineage events. The code weights possible ancestral histories by their probabilities to obtain the expected species richness at each time point.

#### Backward lineage events and probabilities

At the start of the backward calculation, the J observed individuals correspond to J ancestral lineages that remain to be traced. During backward tracing, two lineages may find a common ancestor and merge. Alternatively, a lineage may reach a speciation event, identifying one species and ending the tracing of that lineage. Both events reduce the number of active lineages by one.

When n lineages remain, the probability of encountering a speciation event in one update is `nu * n / J`, and the probability of coalescence is `(1 - nu) * n * (n - 1) / (J * (J - 1))`. I used a probability vector of length `J + 1` to represent the possible numbers of remaining lineages, from 0 to J, and updated these probabilities step by step.

The new probability of each state has two contributions: the probability of remaining at the same lineage count, and the probability of arriving from a state with one additional lineage after a reduction of one. At the same time, the code accumulates the expected number of species identified through speciation events.

#### Expected richness under the two initial conditions

Under maximum initial richness, each initial individual belongs to a different species. The expected species richness therefore equals the expected number of species already identified, plus the expected number of lineages that still trace back to the initial time.

Under minimum initial richness, all initial individuals belong to the same species. Therefore, in addition to the species already identified, one initial species must be counted whenever any lineage still traces back to the initial time.

I organised this probability recursion into an R function whose inputs are community size J, speciation probability nu, and the number of generations. The function checks that the inputs are valid and returns the generations and the corresponding expected richness under both initial conditions.

#### Integrating the results into Panel A

I used `J = 100`, `n_generations = 200`, and `nu = 0.1`, so that the backward calculation and forward simulation use the same parameters. Each generation corresponds to `floor(J / 2)` updates, keeping the time units consistent between the two calculations.

The plotting integration uses `source("code/part2/part2_coalescence.R")` to load the backward function and stores the calculated results as `stretch_a`. I added the expected curves to `draw_panel_a()`: blue and red solid lines represent the forward stochastic results under maximum and minimum initial richness, respectively, while dashed lines in the same colours represent the corresponding expected richness.

I also updated the legend to distinguish simulation from expected results. The standalone Panel A and the combined figure are exported through the same plotting function, keeping the line types, colours, and descriptions consistent.

#### Reading the paper on immigration inference and non-neutral communities

Today I focused on reading and discussing the preprint by Rafay et al. (2025), *How to quantify immigration from community abundance data using the Neutral Community Model*, particularly its model specification, non-neutrality tests, and suggestions for further research in the Discussion.

The paper describes a local community shaped by stochastic birth, death, and immigration from an external source. Whenever an individual is lost, it is replaced by an immigrant with probability m or by the offspring of a local individual with probability 1 − m. The authors investigate how immigration intensity can be inferred from community abundance data and how sampling and non-neutral effects influence these estimates.

In their non-neutrality tests, the authors first generate abundances consistent with the neutral model and then add random shifts controlled by the parameter σ. The Discussion suggests testing the robustness of these inference methods under other forms of non-neutrality. This provides an opening for incorporating a specific environmental mechanism into an individual-based model.

#### Reading the niche–neutral paper

Following the niche–neutral direction presented in Lecture 6, I also read and discussed Chisholm and Pacala (2010), *Niche and neutral models predict asymptotically equivalent species abundance distributions in high-diversity ecological communities*.

The authors divide the community into different environmental categories, with neutral dynamics operating within each category. They demonstrate that, under conditions including high diversity, a model with strong environmental differentiation can also produce an expected species abundance distribution similar to that of a neutral model.

This paper encouraged me to consider whether similar overall abundance distributions necessarily arise from similar ecological processes, and whether species’ responses to different environments could influence our interpretation of immigration.

#### Research direction discussed further today

The direction discussed further today concerns the conditions under which environmental differences among locations could cause a neutral model to underestimate immigration probability, and the size of that underestimation.

I considered two habitat types, wet and dry, with species A having a higher local reproductive weight in wet conditions and species B having a higher local reproductive weight in dry conditions. By varying the strength of environmental preference, I could investigate how community composition changes among locations and whether neutral inference that omits these reproductive differences can recover the known immigration probability.

This direction connects to the paper through the reliability of immigration inference. The proposed extension would generate environmental effects through the biological rules governing individual updates, rather than directly adjusting the final abundances.

#### Difficulties in choosing a topic

I am still deciding on the specific topic for Part 3 and am mainly considering two directions.

The first is the habitat loss direction discussed yesterday: investigating whether species with different seed dispersal distances differ in their persistence after habitat loss. I also considered seed production as another factor that might influence the outcome.

The second is the immigration inference question discussed today: investigating whether environmental differences among locations could cause a neutral model to underestimate immigration probability, and how large that bias might be.

Both directions still lack a clear, specific implementation plan, and the research questions and model specifications need further development. I plan to continue reading relevant literature before deciding on the final research direction.

#### AI use

I used ChatGPT to help work through the implementation approach for the coalescence stretch goal and derive the probabilities of lineage events. I followed ChatGPT’s hints and guidance to organise the backward process. When writing the probability recursion and plotting integration code, I ask AI questions when I get stuck.

I used ChatGPT to assist with reading paper abstracts, model methods, and Discussion sections, and to organise what the authors had already investigated and the further questions they proposed. I discussed with AI how environmental effects could be translated into individual update rules, how to distinguish true parameters, estimated values, and fitted models, and how to define the scope of the project.

I also used AI to help organise the literature content and correct the structure and wording of this development diary.

#### References

Chisholm, R.A. and Pacala, S.W. (2010) ‘Niche and neutral models predict asymptotically equivalent species abundance distributions in high-diversity ecological communities’, *Proceedings of the National Academy of Sciences*, 107(36), pp. 15821–15825. https://doi.org/10.1073/pnas.1009387107.

Rafay, R., Jones, E.W., Sivak, D.A. and Fowler, S.J. (2025) ‘How to quantify immigration from community abundance data using the Neutral Community Model’, *bioRxiv* [Preprint]. https://doi.org/10.1101/2025.04.12.648546.





### 2026-12-07, 23:21 GMT — Designing the Part 3 disturbance model and developing the local code

#### Changes to the research idea

Today, I further defined my direction for Part 3: using a Poisson process to simulate major random disturbances, then investigating plant community recovery through an individual-based model with different seed dispersal distances.

Previously, I considered disturbances occurring at fixed intervals, such as every 5 or 20 generations, to compare recovery under different disturbance intervals. I later thought about major disturbances in nature, such as lightning-caused fires, whose occurrence is difficult to describe using fixed intervals. I therefore changed to a Poisson process to represent random disturbance events.

I also distinguished the randomness of the disturbance location from the shape of the affected area. The disturbance centre is selected randomly, but the affected cells are concentrated around it, forming a contiguous cleared area rather than scattered individual clearings across the grid.

This idea was inspired by de Jager and Pos (2026). Their paper investigates how differences in seed dispersal capacity affect species loss following habitat loss and fragmentation. It also discusses the intervals and sizes of habitat loss events and species’ ability to reach restored areas. I would like to adapt their dispersal mechanism and focus on recolonisation following a major disturbance.

My current research question is:

**How do differences in seed dispersal distance affect plant community recovery speed and composition following a major random disturbance?**

#### Simulating major disturbances using a Poisson process

The number of major disturbances is sampled from a Poisson distribution. If $\rho$ is the mean number of disturbances per period, then:

$$
M_t \sim \mathrm{Poisson}(\rho).
$$

Here, $M_t$ represents the number of disturbances in period $t$. I currently set $\rho = 0.005$, corresponding to one disturbance every 200 periods on average. The actual timing is random, rather than requiring an event every 200 periods. A period may contain no disturbances, one disturbance or several disturbances.

The Poisson process determines the number of events. The spatial extent of each event follows these rules:

1. Randomly select a cell as the disturbance centre.
2. Calculate the distance from every other cell to this centre.
3. Clear the nearest cells comprising 40% of the entire grid.
4. Randomly break ties between equally distant cells to maintain the required number of cleared cells.

The grid currently contains 20 × 20 cells, giving 400 cells in total. Each event therefore selects 160 cells. Cells that are already empty are included in these 160 cells, so the number of plants killed may be less than 160.

Only plants are removed from the selected cells; the cells remain available for seed establishment afterwards. The model therefore represents vegetation removal following a major disturbance and the subsequent recolonisation of the cleared area. The Poisson distribution describes disturbance occurrence, rather than seed arrival numbers or the area cleared.

#### Community structure and plant update rules

I added spatial positions and empty cells to the individual-based framework from Part 2. Each cell can contain at most one plant. The community is recorded as a vector: positive integers represent species identities, and 0 represents an empty cell.

The initial community contains 10 species, with 40 plants per species randomly distributed across the 400 cells. Species 1–5 belong to the group with shorter dispersal distances, while species 6–10 belong to the group with longer dispersal distances.

The model does not include external immigration, speciation or a seed bank. Recovery depends entirely on seeds produced by surviving plants within the grid. If a species disappears from the entire grid, it cannot return.

Each period follows this sequence:

1. Sample the number of disturbances and apply the corresponding plant removal.
2. Each remaining plant experiences the same background mortality probability, currently set to 0.1.
3. Each surviving plant produces the same number of seeds, currently set to 2.
4. Each seed randomly selects a destination according to its parent’s location and its species’ dispersal parameter.
5. Seeds landing in occupied cells cannot establish; seeds landing in empty cells compete for establishment.
6. If several seeds arrive at the same empty cell, one is selected randomly to establish. Cells receiving no seeds remain empty.
7. After seed dispersal and competition, successfully established plants are added to the empty cells. These plants begin producing seeds in the following period.

One period represents one complete update cycle. A plant’s death does not guarantee immediate replacement, so total plant abundance can decline and subsequently increase through recolonisation.

#### Adapting the seed dispersal model from the paper

The dispersal mechanism is based on the two-dimensional exponential dispersal function used by de Jager and Pos (2026):

$$
K_s(r) = \frac{1}{2\pi\lambda_s^2}
\exp\left(-\frac{r}{\lambda_s}\right).
$$

Here, $r$ is the distance between the parent and the seed’s destination, and $\lambda_s$ is the dispersal distance scale of species $s$. A larger $\lambda_s$ allows seeds to reach more distant locations more readily; it does not mean that every seed travels the same distance.

On my grid, I use this exponential form to calculate destination weights, then convert them into probabilities that sum to 1:

$$
P_{ij,s} =
\frac{\exp(-d_{ij}/\lambda_s)}
{\sum_{k \in \mathcal G}\exp(-d_{ik}/\lambda_s)}.
$$

Here, $P_{ij,s}$ is the probability that a seed from a plant of species $s$ in cell $i$ lands in cell $j$. The denominator sums over all candidate cells in the grid, including empty and occupied cells.

I set the baseline dispersal scale to $\lambda_0 = 2$, then decrease and increase it by 25% to obtain the two groups’ parameters:

$$
\lambda_{\text{short}} = 2(1-0.25) = 1.5,
$$

$$
\lambda_{\text{long}} = 2(1+0.25) = 2.5.
$$

This calculation explicitly controls the difference between the groups’ dispersal scales. Both groups have equal initial abundance, so the initial mean dispersal scale remains 2. The scales are expressed in cell-width units; seeds do not move a fixed distance of 1.5 or 2.5 cells.

Seed production, background mortality and establishment rules are identical between the groups. Only the dispersal parameters differ. These rules operate from the beginning of the simulation and continue throughout recovery after disturbance.

In the paper’s original model, each cell contains multiple individuals, and arriving offspring replace other individuals. I adapted its dispersal mechanism to a grid with at most one plant per cell and persistent empty cells, allowing gradual recolonisation to be studied.

#### Intended responses

I plan to examine a time series of vegetation occupancy across the entire grid:

$$
C(t) =
\frac{\text{Number of occupied cells at time }t}
{\text{Total number of grid cells}}
\times 100\%.
$$

The horizontal axis shows simulation periods, and the vertical axis shows percentage occupancy. Disturbance times are marked on the graph. The black line represents all plants, the blue line represents the shorter-distance group, and the red line represents the longer-distance group. All three use the total number of grid cells as their denominator, so the blue and red lines sum to the black line.

I would like to investigate recovery speed through the decline and recovery of occupancy, and then define a suitable recovery-time measure of resilience for this project. I will also retain abundance records for every species to examine changes in dispersal-strategy composition and species richness.

One possibility to investigate is that vegetation occupancy recovers while community composition differs substantially from its pre-disturbance state.

#### Current code progress

I started organising the model in `code/part3/part3_disturbance.R`. So far, I have organised parameter settings and checks, distances between grid cells, seed landing probabilities, a major disturbance function, and a function for plant death, seed dispersal and establishment.

Parameters are grouped at the beginning of the file. The simulation duration is set to 500 periods, and the random-number seed is set to 123. I connected the left and right boundaries and the top and bottom boundaries, allowing seeds to disperse across the grid boundaries and reducing the influence of artificial map edges.



#### AI use

I used ChatGPT to help clarify the difference between fixed disturbance intervals and Poisson random disturbances, and to discuss how this setting relates to de Jager and Pos (2026). AI also explained the exponential dispersal function and seed landing probabilities. Based on my model settings and ideas, AI provided a pseudocode draft, gave me hints and assistance when I became stuck while writing the code, and helped correct coding errors.

AI also helped organise this development diary and correct my wording and grammar.

#### References

de Jager, M. and Pos, E.T. (2026) ‘Variation in species’ dispersal capacities amplifies effects of habitat loss and fragmentation on biodiversity loss’, *Ecosphere*, 17(1), e70516. https://doi.org/10.1002/ecs2.70516.






### 2026-12-08, 23:44 GMT — Adding seed establishment and recovery rules to Part 3

#### Additions to and reflections on the model

Today, following the lecturer’s advice about the birth component of the model, I reconsidered how seeds become new plants after reaching empty cells. The original rules allowed seeds to establish directly after landing in empty cells, without separately representing waiting or establishment failure. I therefore consulted relevant literature and added processes that occur after seed arrival, making the model rules more complete.

I distinguished seed production from the actual number of new plants: the number of seeds produced by each plant does not equal the number of plants that eventually establish. Establishment also depends on the destination, waiting time, establishment success and competition among seeds within the same cell.

#### New parameters and their literature basis

I added an establishment probability of `p_g = 0.15`. Enright et al. (1998) reported that, across different fires, 3%–27% of released seeds of their study species produced seedlings during the first winter. I used the midpoint of this range as an exploratory setting:

$$
p_g = (0.03 + 0.27)/2 = 0.15.
$$

This value is not the empirical mean reported by the paper. The conditions under which the published proportions were measured also differ from those in our grid model. Therefore, the reported range provides a reference rather than directly calibrating the parameter.

I also added a fixed waiting time of `L = 2`: seeds wait two generations after landing, then make one establishment attempt with a 15% probability of success. Unsuccessful seeds are removed. Tomback et al. (2001) observed germination after seeds had experienced two winters, while Thomson, Meyer and Whitcomb (2021) observed that seedling emergence was concentrated in the second growing year after fire. These studies provide inspiration for delayed establishment, but do not directly demonstrate that seeds should wait two simulated generations. Therefore, `L = 2` remains a simplifying assumption.

#### Where the restrictions apply and how long they last

I decided to apply the new restrictions only to cells affected by a disturbance. Before the first disturbance, and in unaffected cells, the original establishment rules remain in place. The restrictions depend on the seed’s destination rather than the location of the plant that produced it.

I also considered that permanently retaining the restrictions would leave previously disturbed cells with consistently poorer establishment conditions. In reality, unfavourable conditions caused by fire do not necessarily persist indefinitely; ground conditions and vegetation may gradually recover over time. I therefore want the model to represent a temporary barrier to establishment rather than assume that disturbed land remains in the same condition permanently.

Based on this reasoning, I initially set the restrictions to last **10 generations**, after which newly arriving seeds follow the original rules. Seeds already waiting still complete their scheduled waiting period and establishment attempt. If a cell is disturbed again, its restriction period restarts.

The duration of 10 generations is an exploratory setting, with no direct literature support for this specific period. Removing the restrictions does not mean that all functions of the land have recovered, nor does it automatically fill empty cells.

#### Further specification of the birth rules

Birth is currently determined jointly by seed production, dispersal, waiting, establishment success and competition. At most one plant can establish in each cell, but plants can establish in several different cells during the same generation.

I am not currently adding a separate seedling maturation stage. Newly established plants can produce seeds from the following generation. `L = 2` represents only the waiting period before establishment and does not include the time required for seedlings to reach maturity.

#### AI use

I asked ChatGPT to help find literature related to the fixed waiting time of seeds and their probability of success, to understand the biological evidence that could inform these parameters and the distinction between published findings and model assumptions.

#### References

Enright, N.J., Marsula, R., Lamont, B.B. and Wissel, C. (1998) ‘The ecological significance of canopy seed storage in fire-prone environments: a model for non-sprouting shrubs’, *Journal of Ecology*, 86(6), pp. 946–959. https://doi.org/10.1046/j.1365-2745.1998.00312.x.

Thomson, D.M., Meyer, W.M. III and Whitcomb, I.F. (2021) ‘Non-native plant removal and high rainfall years promote post-fire recovery of Artemisia californica in southern California sage scrub’, *PLOS ONE*, 16(7), e0254398. https://doi.org/10.1371/journal.pone.0254398.

Tomback, D.F., Anderies, A.J., Carsey, K.S., Powell, M.L. and Mellmann-Brown, S. (2001) ‘Delayed seed germination in whitebark pine and regeneration patterns following the Yellowstone fires’, *Ecology*, 82(9), pp. 2587–2600. [https://doi.org/10.1890/0012-9658(2001)082[2587:DSGIWP]2.0.CO;2](https://doi.org/10.1890/0012-9658%282001%29082%5B2587%3ADSGIWP%5D2.0.CO%3B2).



## Development diary

### 2026-12-09, 20:05 GMT — Improving the recovery rules in Part 3 based on the literature

#### Further reflections on the recovery rules

Today, I continued reading and discussing literature on vegetation recovery to further improve the Part 3 model. Yesterday’s setting was to remove the additional establishment restrictions in the affected area at the 10th generation after a disturbance. These restrictions specifically included the following: after seeds arrive at empty cells in the affected area, they must wait for 2 generations; after this waiting period, each seed has a 15% probability of passing an establishment attempt, and successful seeds then compete for an empty cell. I felt that removing the restrictions at a fixed time of 10 generations lacked direct support from the literature and did not reflect differences in the actual recovery progress of different areas. Therefore, I changed the rule so that the timing of restriction removal depends on the extent of plant recolonisation.

Mandl et al. (2024) studied post-disturbance recovery using the proportion of area covered by trees and used reaching 80% of the average pre-disturbance tree cover as one recovery target, termed baseline-normalized recovery, meaning recovery relative to a reference state. I drew on this approach of defining a recovery target relative to the pre-disturbance state and applied it to the number of cells containing plants in my model. The paper measured tree-covered area, whereas my model measures the proportion of cells containing plants, so the two measures are not identical.

The new rule is as follows: before each disturbance, I first record the number of cells containing plants within the same area that is about to be cleared. When the number of cells containing plants in this area first reaches 80% of its pre-disturbance count, the additional establishment restrictions associated with that disturbance are removed from the next generation onwards. If the area was not fully occupied before the disturbance, the recovery target is calculated from the actual occupied-cell count rather than from 80% of all cells.

For example, if 150 of the 160 cells to be cleared contained plants before the disturbance, the recovery target is for at least 120 cells to contain plants again. After the restrictions are removed, newly arriving seeds return to the establishment rules used without the additional restrictions; seeds already waiting continue to follow their originally assigned waiting time and success probability.

The approach used by Mandl et al. (2024), which measures recovery relative to the pre-disturbance state, provided inspiration for this model improvement. I further used reaching the 80% recovery target as the condition for removing the additional establishment restrictions. This is a simplifying assumption adopted in this project.

#### Clarifying the meaning of disturbance

I noticed that yesterday’s README directly stated: “In reality, unfavourable conditions caused by fire do not necessarily persist indefinitely.” Fire was an example I used, rather than an indication that the major, infrequent random disturbances in the model refer specifically to fire. Therefore, this wording should refer to disturbances in general rather than specifically to fire.

#### AI use

I used ChatGPT to help find and understand literature on recovery, and I discussed with AI the differences between plant biomass, the proportion of area covered by trees, and the proportion of cells containing plants. I also discussed with AI how to apply a recovery target of 80% relative to the pre-disturbance state to the model, and how to distinguish the measurement criteria used in the literature from the additional assumption in this project about removing restrictions.

AI also helped organise the structure of this README and improve some wording, grammar and sentence structure.

#### References

Mandl, L., Viana-Soto, A., Seidl, R., Stritih, A. and Senf, C. (2024) ‘Unmixing-based forest recovery indicators for predicting long-term recovery success’, *Remote Sensing of Environment*, 308, 114194. Available at: https://doi.org/10.1016/j.rse.2024.114194.




## Development diary

### 2026-12-10, 02:00 GMT — Completing the Part 3 model and tests, and planning simulations with different grid sizes

#### Adjusting the initial species settings

Previously, in my development diary entry on 7 December, I recorded the initial settings: a 20×20 grid containing 400 plants, with 10 species and 40 plants per species.

I considered the original initial setting of 10 species to be relatively small and wanted to observe changes in abundance and persistence among more species during random disturbances and recovery. I therefore increased the initial number of species to 100. The current grid contains 400 cells, with each cell accommodating at most one plant, so each species initially has four plants.

Species 1–50 belong to the shorter-dispersal group, while species 51–100 belong to the longer-dispersal group. Each group initially contains 200 plants. I expressed the initial number of plants per species as `grid_size^2 / n_species`, allowing it to be calculated from the grid size.

#### Completing the model code

I continued writing `code/part3/part3_disturbance.R`, connecting the parameter settings, distance calculations, seed dispersal, random disturbances and recovery processes into a complete simulation loop.

Each generation first samples the number of disturbances from a Poisson distribution, then carries out area clearing, background mortality, seed dispersal and establishment. Seeds landing within areas that are still restricted wait for two generations before making one establishment attempt with a 15% probability of success. Successful seeds then compete for empty cells.

For each disturbance, the code records the number of plants in the affected area before clearing. When the number of plants in that area first reaches 80% of this baseline, the additional restrictions associated with that disturbance are removed for newly arriving seeds from the next generation onwards. The code also handles repeated disturbances clearing waiting seeds and cases where different disturbed areas overlap.

The simulation results include plant counts, occupancy percentages, numbers of living species and grid states for each generation, together with disturbance times, affected locations and recovery records. I also wrote local plotting code for Panel A and Panel B to examine changes in plant occupancy and species numbers.

#### Writing the test code

I wrote a separate file, `code/part3/part3_test.R`, using `stopifnot()` to check whether the model behaves according to the specified rules.

The tests cover whether disturbances clear the nearest 40% of cells to the centre, whether plants outside the affected area are incorrectly modified, whether plant counts before clearing are recorded correctly, and the results when the clearing fraction is 0 or 1.

The seed and recovery tests check the waiting time, the outcomes when the success probability is 0 or 1, competition among seeds within the same empty cell, the 80% recovery target, and restrictions in overlapping areas. Short simulations on small grids also check the calls to the Poisson generator, the removal of restrictions only from the next generation, repeated disturbances clearing waiting seeds, and the handling of multiple disturbances within the same generation.

In addition, the test file checks whether the main simulation actually starts with 100 species, whether all species have equal initial abundance, and whether the two dispersal groups contain equal initial numbers of plants.

#### Calculating dispersal scales in proportion to grid size

I plan to compare recovery processes across different grid sizes. The initial species number is set to 100 throughout, with 50 species in each dispersal group and the initial plants distributed equally among species.

To keep the dispersal scale at a similar proportion of the grid’s side length, I calculate the new dispersal scale according to the change in side length:

$$
\lambda_{\mathrm{new}} = \lambda_{\mathrm{original}} \times \frac{\text{side length of the new grid}}{\text{side length of the original grid}}.
$$

The original 20×20 grid uses a baseline dispersal scale of $\lambda_0=2$. The shorter- and longer-dispersal groups respectively decrease and increase this baseline by 25%, giving 1.5 and 2.5.

When the grid increases to 50×50, its side length becomes 2.5 times the original length. The baseline scale therefore becomes 5, and the shorter- and longer-dispersal scales become 3.75 and 6.25. If a 100×100 grid is used, its side length is five times the original length, giving corresponding scales of 7.5 and 12.5.

| Grid | Initial total plants | Initial plants per species | Baseline scale | Shorter-dispersal scale | Longer-dispersal scale |
|---|---:|---:|---:|---:|---:|
| 20×20 | 400 | 4 | 2 | 1.5 | 2.5 |
| 50×50 | 2,500 | 25 | 5 | 3.75 | 6.25 |
| 100×100 (to be decided) | 10,000 | 100 | 10 | 7.5 | 12.5 |

The adjustment follows the ratio of side lengths rather than the ratio of total cell numbers, because the dispersal function uses distance. Consequently, the shorter- and longer-dispersal scales correspond to 7.5% and 12.5% of the grid’s side length, respectively. These proportions describe the scale of the dispersal function; they do not mean that every seed travels that distance.

#### Preliminary HPC plan

I plan to first prepare the 20×20 and 50×50 grids. I am currently considering conducting 500 independent simulations for each grid size, using a different random-number seed for each simulation and running each for 500 generations. The number of repetitions has not yet been finalised, and I am still considering whether 500 repetitions would be excessive and how much computing time would actually be required.

I am considering having each HPC job run a batch of simulations sequentially. If I ultimately use 500 simulations per grid size and 50 simulations per job, the two grid sizes would require 20 main jobs. The specific arrangement will be decided following local performance checks.

Whether to include the 100×100 grid has also not yet been fully decided. This requires checking the runtime and memory requirements of the larger grid first.

Each simulation will record both plant occupancy and species numbers, together with disturbance times, recovery records, parameters and the random-number seed. Panel A and Panel B can use the same batch of simulation outputs. Whether the final presentation uses individual examples, mean curves, or summaries aligned to the first disturbance will be decided after examining the results.

#### AI use

I used ChatGPT to help discuss the adjustment of the initial species number and to assist in completing the model code according to the rules I specified. AI also provided assistance with writing and explaining some of the test code and helped me distinguish the main simulation parameters from temporary test conditions.

I used AI to assist with writing this README.



## Development diary

### 2026-12-10, 04:50 GMT — Optimising the Part 3 model code and preparing HPC batch simulations

#### Improving the model code and tests

I optimised how distances and dispersal probabilities are stored in `part3_disturbance.R` and adjusted how seed destinations are sampled to reduce memory use and computation time for larger grids. The biological rules of the model were unchanged.

I also updated `part3_test.R` to check the disturbance footprint, seed waiting time, establishment probability, the 80% recovery target, and the handling of repeated and overlapping disturbances. The relevant tests all passed.

#### Preparing HPC batch simulations

I wrote `part3_hpc.R` and `run_part3.sh` to organise repeated simulations and submit jobs to the university HPC, respectively. I also added a condition to the model script so that loading it through the batch script skips the local example simulation and plotting.

I currently plan to compare two grid sizes: `20 x 20` and `100 x 100`. Both grids start with 100 species, with 50 species in the shorter-dispersal group and the other 50 in the longer-dispersal group. All species have equal initial abundance.

Dispersal scales are adjusted in proportion to grid side length so that their range relative to grid size remains consistent:

| Grid size | Initial individuals per species | Shorter dispersal scale | Longer dispersal scale |
|---|---:|---:|---:|
| 20 x 20 | 4 | 1.5 | 2.5 |
| 100 x 100 | 100 | 7.5 | 12.5 |

For each grid size, I plan to run 500 independent simulations, each using a different random number seed and lasting 500 generations. Each job will run 50 simulations, giving 20 jobs across the two grid sizes.

The scripts will save the full simulation results and summary data for subsequent analysis separately. No jobs have been submitted to the university HPC yet. The next step is to synchronise the code and run one batch first, checking its output before submitting the remaining jobs.

#### AI use

I used ChatGPT to assist with optimising parts of the model code, adjusting and explaining some of the test code, and to provide guidance and explanations while I worked on the HPC batch and submission scripts.

AI also helped organise the structure of this README and improve some wording.




## Development diary

### 2026-12-10, 11:37 GMT — Completing the Part 3 HPC simulations, checking results and creating previews aligned to the first disturbance

#### Completing the HPC simulations and checking the results

I used the university HPC to complete simulations for the 20 x 20 and 100 x 100 grids. Each grid size had 500 independent simulations, each lasting 500 generations. Each job contained 50 simulations, giving 20 jobs in total.

After the jobs finished, I checked the logs and downloaded the summary results and log files. I wrote `part3_results.R` to read and check the results for both grid sizes, including batch counts, random number seeds, model parameters, initial species numbers, and consistency between the plant counts and species richness records. All checks passed, covering 1,000 simulations.

#### Calculating Panel A and Panel B

I set the first disturbance time in each simulation to 0 on the graph, allowing simulations to be compared according to how many generations had passed since their first disturbance. This only adjusts the time coordinates for plotting; it does not change the original random disturbance process.

The current graphs show the period from 10 generations before to 100 generations after the first disturbance. At time 0, the code retains both the state before clearing and the state immediately after clearing, before the plant update, to show the immediate change caused by the disturbance.

Panel A shows mean plant cover across the whole grid. For each simulation, I separately calculate the numbers of cells occupied by all plants, the shorter-dispersal group and the longer-dispersal group, divide these by the total number of grid cells, and convert them to percentages. I then average these values across simulations at the corresponding relative times.

Panel B shows the mean number of living species. A species is counted as present if it still has at least one living plant; waiting seeds are not included. The code first counts living species among all species, the shorter-dispersal group and the longer-dispersal group in each simulation, then calculates the averages across simulations. The mean species numbers can therefore contain decimals.

Both panels use black lines for all plants or species, blue lines for the shorter-dispersal group and red lines for the longer-dispersal group.

#### Simulations contributing to the averages and subsequent disturbances

| Grid size | Total simulations | With disturbances | Without disturbances |
|---|---:|---:|---:|
| 20 x 20 | 500 | 463 | 37 |
| 100 x 100 | 500 | 454 | 46 |

Simulations without disturbances during the 500 generations are excluded from these plots. Only simulations that experienced disturbances are aligned to their first disturbance and included in the averages.

For simulations whose first disturbance occurs later, only the available post-disturbance records are used; missing times are not filled in. Consequently, the number of simulations contributing to the averages may differ between time points. For example, a simulation whose first disturbance occurs at generation 450 provides only 50 generations of post-disturbance records and cannot contribute to the average at 100 generations after the disturbance.

Second, third and subsequent disturbances are also included in both panels; the records are not cut off before the second disturbance. Because subsequent disturbances occur at different times in different simulations, their effects usually do not appear as a sharp drop at the same time after averaging.

I am currently using this approach for exploratory previews. Because the set of contributing simulations may change over time, I plan to also select simulations with complete records from 10 generations before to 100 generations after the first disturbance and compare the curves using the same set of simulations throughout. This can be done with the existing results without rerunning the model.

#### Pseudocode for the plotting process

The following pseudocode describes how the two panels are produced from multiple simulations.

```text
For each grid size:

    Create an empty collection of aligned observations

    For each simulation within that grid size:

        If no disturbance occurred:
            Skip first-disturbance alignment for this simulation

        Find the first disturbance time, t0

        For each available record from 10 generations before
        to 100 generations after the first disturbance:

            Relative time = original time - t0

            Calculate the following for all plants or species,
            the shorter-dispersal group and the longer-dispersal group:
                Plant cover
                Number of living species

            Store the calculated values at the corresponding relative time

        Add the immediate post-clearing state
        Keep separate before-clearing and after-clearing points at time 0

    For each relative time, including the separate states at time 0:

        Identify simulations with available records
        Calculate mean plant cover and mean living species numbers
        Count the contributing simulations

    Plot mean plant cover in Panel A
    Plot mean living species numbers in Panel B
```

#### Predictions and unexpected results

I predict that clearing 40% of the grid will cause noticeable declines in both plant cover and living species numbers. In particular, I expect species numbers to be substantially affected in both the 20 x 20 and 100 x 100 grids.

However, the preview results surprised me. Plant cover declined noticeably after the first disturbance, whereas living species numbers in the 100 x 100 grid remained almost unchanged around the first disturbance and declined only slowly over the following 100 generations.

To investigate this, I directly compared species numbers immediately before and after the first disturbance in each simulation of the 100 x 100 grid. Of the 454 simulations that experienced disturbances, 385 lost no species immediately, while 69 lost at least one species. The mean immediate loss was approximately 0.194 species.

This shows that, under the current model settings, removing many plants does not necessarily immediately eliminate an entire species. In the 100 x 100 grid, each species initially has 100 plants; if individuals survive outside the disturbed area, the species is still counted as present.

#### Next steps

Based on the current results, I plan to add 500 independent simulations of a 50 x 50 grid to examine changes in plant cover and species numbers at an intermediate community size and further investigate differences between grid sizes.

The 50 x 50 grid will also start with 100 species, with 25 plants per species. The shorter and longer dispersal scales will be 3.75 and 6.25, respectively, with the other model rules unchanged. I plan to add 10 HPC jobs, each containing 50 simulations. These simulations have not yet been run.

#### AI use

I asked ChatGPT to draft pseudocode based on my ideas and model rules. I used ChatGPT to assist with writing and explaining parts of the result-reading, checking and plotting code, and to discuss first-disturbance alignment, averaging across simulations. AI also helped organise the structure of this README and improve some wording.



## Development diary

### 2026-12-10, 13:25 GMT — Adding HPC simulations for the 50 x 50 grid and updating the code

#### Additional HPC simulations

I added 500 independent simulations of the 50 x 50 grid. The grid contains 2,500 cells and initially has 100 species, with 25 plants per species. The shorter and longer dispersal scales are 3.75 and 6.25, respectively. Each simulation lasts 500 generations, with the other model rules unchanged.

I added 50 to the end of the grid-size list in `part3_hpc.R`, so that the new tasks 21–30 correspond to this grid. Each task runs 50 simulations. The `.sh` submission script did not require modification, and the 20 x 20 and 100 x 100 simulations were not rerun.

All additional tasks completed. I checked the completion records and downloaded the summary results and logs. Each of the three grid sizes now has 500 completed simulations, giving 1,500 simulations in total.

#### Updating the result-processing and plotting code

I updated the grid-size list and both plotting loops in `part3_results.R`, allowing the code to read the 30 summary files across the three grid sizes. All checks passed.

| Grid size | Simulations | With disturbances | Without disturbances |
|---|---:|---:|---:|
| 20 x 20 | 500 | 463 | 37 |
| 50 x 50 | 500 | 455 | 45 |
| 100 x 100 | 500 | 454 | 46 |

The code can now generate Panel A and Panel B for each grid size, producing six preview plots showing mean plant cover and mean living species numbers, respectively. The first-disturbance alignment and averaging rules remain the same as before.

#### AI use

I used ChatGPT to help confirm which HPC task numbers correspond to the newly added grid.

AI also helped organise the structure of this README and improve some wording.



## Development diary

### 2026-12-10, 23:17 GMT — Updating the final results figure and standardising terminology

#### Updating the combined results figure

I updated `part3_results.R` to combine the results for the 20 × 20, 50 × 50 and 100 × 100 grids into a single figure with two columns and three rows.

The left column shows mean plant cover, labelled Panel (a1)–(a3), while the right column shows mean species richness, labelled Panel (b1)–(b3). The rows correspond to the three grid sizes in ascending order.

I enlarged and bolded the axis titles in every panel, standardised the panel labels and multiplication symbol “×”, and placed a shared legend below the six panels. I also added a −10 tick to clarify the time before the first disturbance. The combined figure is saved as a PDF and a high-resolution PNG.

#### Adding 95% confidence intervals

I added semi-transparent 95% confidence interval (95% CI) ribbons to each of the three mean curves in every panel. These intervals are calculated separately at each time point using the sample standard deviation, the number of available simulation replicates and the corresponding Student's t critical value.

The ribbons represent uncertainty in the estimated means, rather than the range containing 95% of simulation results. I removed the grey background before the first disturbance while retaining the CI ribbons throughout the plotted period and the vertical line marking the first disturbance.

The first-disturbance alignment and averaging rules remain unchanged. These updates use the existing HPC results and do not require additional simulations.

#### Standardising terminology

I standardised the terminology across the results figure and conceptual diagram, using **plant cover**, **species richness**, **short-range dispersers**, **long-range dispersers**, **first disturbance** and **relative time (generations)**.

Relative time 0 represents the first disturbance, rather than the beginning of the simulation.

#### AI use

I used ChatGPT to assist with some modifications to the plotting code.

AI also helped organise the structure of this README and improve some wording.



### 2026-12-11, 04:19 GMT — Confirming the final Part 3 question and model, refining the figures and checking seed return to the parent cell

#### Final research question and model

After completing the results analysis, I realised that descriptions of my research idea and model settings were scattered across diary entries from different stages, and some no longer matched the final version. I therefore summarise the final research question and model here, retaining earlier entries as a record of development.

My final research question is: **How does seed dispersal affect recovery after disturbance?** I compare plant cover and species richness between short-range and long-range dispersers across different two-dimensional grid sizes. The model examines recolonisation following spatially contiguous plant removal, with cleared cells remaining habitable. Wildfire provides biological inspiration for some model rules.

Each grid initially contains 100 equally abundant species, randomly distributed to fill every cell. Each dispersal group contains 50 species, and the groups differ only in dispersal scale. Periodic boundaries connect opposite edges of the grid.

| Grid | Initial plants per species | Short-range dispersal scale | Long-range dispersal scale |
|---|---:|---:|---:|
| 20 × 20 | 4 | 1.5 | 2.5 |
| 50 × 50 | 25 | 3.75 | 6.25 |
| 100 × 100 | 100 | 7.5 | 12.5 |

At the start of each generation, the number of grid-wide disturbances is drawn from Poisson(0.005). Each disturbance randomly selects a cell and removes plants and waiting seeds from the nearest 40% of cells. Each remaining plant then dies independently with probability 0.1, and each survivor produces two seeds. Seeds land according to a normalised negative-exponential dispersal kernel, with dispersal scale determined by their group and grid size.

Seeds landing in occupied cells are discarded. In unrestricted empty cells, one arriving seed is selected at random to establish, provided at least one seed arrives. New arrivals in restricted empty cells wait two generations before a single germination attempt with probability 0.15. Successful seeds then enter the recruitment lottery. At most one plant can establish per cell.

When plant abundance within an event's affected area reaches 80% of its pre-disturbance abundance, rounded up, that event's restrictions are lifted for new arrivals from the following generation. Existing waiting seeds retain their original rules. Overlapping cells remain restricted while covered by at least one active event.

Waiting seeds were introduced with the two-generation delay rule and are temporary records needed to implement that delay. A species with no living plants may still re-establish from its remaining waiting seeds. With no immigration or speciation, a species cannot return once both its living plants and waiting seeds have disappeared.

#### Refining the results figure and conceptual diagram

The final results figure retains two columns and three rows, showing plant cover and species richness for each grid size. The axes use **Plant cover (%)**, **Species richness** and **Relative time (generations)**. Each panel has its own enlarged, bold axis titles, with labels such as **(a1) 20 × 20 grid**.

The shared legend at the bottom has been enlarged, and the black-line label is now **All plants (a) / species (b)**. Blue solid lines represent **Short-range dispersers**, and red dashed lines represent **Long-range dispersers**, keeping terminology consistent between the results figure and conceptual diagram.

The curves still represent means across replicate simulations, with translucent shading showing the pointwise **95% CI of mean** for each curve. Removing “Mean” from the axis titles simplifies the labels without changing the calculations.

The conceptual diagram explicitly identifies the two restrictions in affected cells: a two-generation delay and a germination probability of 0.15. It also includes background mortality and seed production. The unrestricted recruitment rule is labelled **Unrestricted cells: immediate seed lottery**, and repeated titles and some explanatory text have been removed.

The results remain aligned to the first disturbance at time 0, covering 10 generations before and 100 generations after it. Both the pre-clearing and post-clearing states at 0 are retained, and subsequent disturbances remain included. Simulations without disturbances are excluded from this alignment. Each time point uses the replicates with available observations, without filling in missing observations beyond the simulation endpoint.

#### Narrow 95% confidence intervals in the final figure

Some 95% confidence intervals are very narrow, particularly for the 100 × 100 grid, where the shading is almost hidden by the curves. These intervals describe **uncertainty in the estimated mean**, rather than a range containing 95% of individual simulation outcomes.

Interval width depends on the standard deviation across replicates and the number of contributing replicates. The standard error is the standard deviation divided by the square root of that number. More than 400 replicates contribute at most plotted time points, so the standard error can be small. The common 0–100 vertical scale and the width of the plotted lines also make narrow intervals harder to see.

Narrow intervals therefore indicate precise estimates of the simulation means; they do not imply that individual simulations are identical. I retained the calculated intervals rather than enlarging them to make the shading more visible.

#### Calculating seed return to the parent cell in the Console

I used `parent_return_probability()` to check the probability of a seed landing in its parent's cell. The function takes grid side length and dispersal scale as inputs, calculates distances using periodic boundaries, and returns:

```r
1 / sum(exp(-distances / dispersal_scale))
```

The parent cell has distance 0 and therefore a weight of 1. This calculates a probability directly from the dispersal kernel and does not require rerunning the simulations.

| Grid | Short-range dispersers | Long-range dispersers |
|---|---:|---:|
| 20 × 20 | 7.0403% | 2.7208% |
| 50 × 50 | 1.1376% | 0.4361% |
| 100 × 100 | 0.2846% | 0.1090% |

Seeds from short-range dispersers are more likely to return to the cell still occupied by their parent, where they cannot establish. This suggests one possible mechanism contributing to differences between the groups. However, this calculation alone cannot quantify its contribution to the result curves or isolate the effect of disturbance.

#### AI use

I used ChatGPT to assist with parts of the plotting code, explain the calculations of seed return probabilities and 95% confidence intervals, and check the final model description. AI also helped organise the structure of this README and improve some wording.



### 2026-12-11, 06:51 GMT — Completing the Part 2 and Part 1 stretch goals

#### Completing the Part 2 coalescence extension

I completed the coalescence component of Panel B while retaining the previously implemented backward-lineage expectations for species richness in Panel A.

Following the algorithm in Lecture 7, each ancestral lineage records the number of present-day individuals it represents. Working backwards, lineages merge through common ancestry or are recorded as distinct species when a speciation event is reached, ultimately producing species abundances at equilibrium.

I repeatedly sampled independent equilibrium communities, grouped abundances into octaves such as 1, 2–3 and 4–7, and calculated the mean number of species in each octave. Panel B therefore compares the forward-simulation means from both initial conditions with the coalescence sample mean. The latter provides a shared equilibrium reference for both initial conditions and requires no additional burn-in.

I changed the coalescence results to a third set of bars and removed the numerical labels above the bars to simplify the figure. I also restored automatic burn-in settings:

```r
burn_in <- floor(n_generations / 2)
```

This retains a 100-generation burn-in under the default parameters while automatically adjusting the sampling period for shorter simulations. I also added parameter checks for `J` and `nu`, together with coalescence tests covering conservation of individuals, no speciation and certain speciation.

#### Adding environmental stochasticity to Part 1

The original stochastic model includes random individual survival, maturation and reproductive outcomes. I extended it by adding environmental stochasticity, so that all adults experience the same environmental conditions within a time step.

Each time step independently has an equal probability of being good or bad. Breeding success probability is multiplied by 1.5 in good conditions and 0.5 in bad conditions. Adults still reproduce independently conditional on the environment, while the original survival, maturation and offspring-number sampling rules remain unchanged.

Average breeding success probability remains equal to that of the original model. Expected offspring production per adult is 3.9 in good conditions and 1.3 in bad conditions, averaging 2.6. The extension therefore changes temporal variation in reproductive conditions without changing mean fecundity.

Before implementation, I predicted that shared environmental fluctuations could produce greater population fluctuations and affect extinction risk. In the current figure, I added two environmental-model example trajectories for each initial population size to Panel A. Panel B continues to use the original demographic-model HPC results, and no additional HPC jobs were submitted.

The new code is stored in `part1_environment.R` and `part1_stretch.R`, with tests saved separately in `part1_environment_tests.R`. The new figure is exported as PDF and PNG files named `part1_figure_stretch`, and the additional simulation records are saved separately.

#### Refining the Part 1 figure and repairing the HPC scripts

I adjusted the top margin, title and legend positions in Panel A to reduce the whitespace between the legend and plotting area.

Panel B now consistently displays percentages, with the vertical axis labelled **Extinction probability (%)** and ticks labelled from 0 to 50 in increments of 10. The underlying probability data remain unchanged. Point labels were simplified to **41%, 6.3%, 0.13% and 0%**, avoiding excessive decimal precision.

I also repaired the missing results-saving step in `part1_hpc.R`, allowing each job to save a `results_*.rda` file using its array index. I added `#PBS -J 1-20` to `run_part1.sh` to explicitly record the job-array range. These changes complete the steps needed to rerun the simulations without changing the model rules or rerunning the existing HPC simulations.

#### Checks and interpretation

Tests confirmed that disabling environmental variation reproduces the original model's results. I also checked that breeding probabilities remain valid in both environments and that mean fecundity is unchanged. These checks are saved in a reproducible test script.

I calculated the dominant eigenvalue of the projection matrix in the R Console using `max(Mod(eigen(growth_matrix + reproduction_matrix)$values))`, obtaining λ ≈ 1.039, rounded to 1.04 in the report. Since λ > 1, this explains the deterministic model's long-term growth under the current parameters.

The additional curves illustrate possible trajectories under the environmental model, but a small number of examples cannot quantify its extinction risk. The final figure and text therefore distinguish between Panel A, which includes the environmental extension, and Panel B, which reports extinction probabilities only for the original model.

#### AI use

I used ChatGPT to help develop the coalescence and environmental-stochasticity approaches, assist with parts of the code, explain and check their implementation, and refine the figures. AI also helped organise the structure of this README and improve some wording.



### 2026-12-11, 08:20 GMT — Improving script loading and error handling

#### Changes

I added model-loading steps at the start of `part3_test.R`, allowing the tests to run directly from the project root without requiring model objects to be created manually beforehand. The testing instructions will be updated when the project usage guide is added to the README.

I added validation of `PBS_ARRAY_INDEX` in `part1_hpc.R`. If the task index is missing, is not an integer or falls outside 1–20, the script now provides a clear error message rather than failing with an unclear random-seed error.

These changes do not alter the model rules or require the HPC simulations to be rerun.

#### AI use

I used ChatGPT to help check script dependencies and improve error messages. AI also helped organise the wording of this diary entry.


