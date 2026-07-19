# Stress-relevant traits in extreme aquatic environments

This repository contains the reproducible R code supporting the manuscript:

**Understanding fish functional diversity in extreme aquatic environments requires stress-relevant traits**

## Overview

The manuscript examines how conventional trait frameworks may overlook important functional differences among fishes inhabiting extreme aquatic environments. We argue that trait selection should reflect the dominant environmental stressors affecting organismal performance.

The simulation illustrates how progressively replacing traditional traits with stress-relevant traits can alter the functional differentiation between fish metacommunities.

## Simulation design

The script simulates:

- A regional pool of 160 fish species;
- Two metacommunities representing extreme and non-extreme environments;
- 30 local assemblages per metacommunity;
- 30 species per local assemblage;
- Ten traditional and three stress-relevant continuous traits;
- All 286 possible ten-trait combinations containing zero to three stress-relevant traits.

Traits are standardized before calculating Euclidean distances. Functional spaces are represented using the first two axes of a principal coordinates analysis (PCoA).

## Repository contents

- `simulation.R`: complete simulation and Figure 1 code.

All data are generated within the script using a fixed random seed; no external dataset is required.

## Reproducing the analysis

Run the following command from the repository directory:

```bash
Rscript simulation.R
