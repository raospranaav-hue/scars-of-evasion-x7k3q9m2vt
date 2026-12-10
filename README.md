# Scars of Evasion

A Nemesis Engine for measuring what it costs to be unpredictable.

This is a single R program that runs a small research study on adversarial bit sequences. An attacker (the Nemesis Engine) generates each next bit against a forecast made by a crowd of nine simple predictors, so the sequence is built to evade them. A panel of independent statistical detectors then checks whether the evasion leaves a measurable trace, which the project calls a scar. The experiments (E0 to E6) cover controls, scar census, ensemble defense, the cost of stealth, de Bruijn-style pattern migration, hard drain, and ablations.

The project is entered in the Texas science fair path toward ISEF.

## Run it

The code uses base R only, so there is nothing to install. It needs R 3.6.0 or newer.

In RStudio, open `scars_of_evasion.R` and press Source (Ctrl+Shift+S).

From a terminal:

    SOE_MODE=quick Rscript scars_of_evasion.R

`SOE_MODE` can be `quick` (under a minute), `standard` (2 to 5 minutes) or `thorough` (10 to 20 minutes, the default). `SOE_SEED` changes the master seed and `SOE_OUT` changes the output folder.

## Reproducibility

Every random draw comes from the master seed `20260927`, so a given mode and seed produce the same results each time. `results/session_info.txt` records the R version and platform used for the included run.

## What is in this repo

- `scars_of_evasion.R`: the whole program
- `results/report.txt`: the text report from one thorough run
- `results/tables/`: CSV tables for each experiment
- `results/figures/`: the six figures from that run
