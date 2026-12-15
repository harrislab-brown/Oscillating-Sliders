> **Now published** in *Physical Review Fluids* **11**, 114003 (2026). [DOI 10.1103/6wxh-z29m](https://doi.org/10.1103/6wxh-z29m)

# Oscillating Interfacial Sliders Data Release

This repository contains the experimental data associated with the manuscript “Hydrodynamic Resistance on Oscillating Planar Interfacial Bodies.” Pre-print is available at: https://arxiv.org/abs/2606.12570. The experiments measure the steady-state response of floating centimeter-scale sliders driven laterally at an air–water interface, with the goal of extracting effective added-mass and damping coefficients.

## Contents

The dataset is organized into seven MATLAB .mat files:

- R=16mm_release_data.mat
- R=16mm_medium_release_data.mat
- R=16mm_heavy_release_data.mat
- R=20mm_release_data.mat
- R=25mm_release_data.mat
- square_release_data.mat
- ellipse_release_data.mat

Each file contains a MATLAB structure named releaseData, with slider-level metadata and an array of experimental trials.

## Data structure

Each releaseData structure contains:

- slider_radius_m — characteristic slider radius, in meters
- slider_mass_kg — slider mass, in kilograms
- entries — structure array containing one element per experimental trial

Each element of releaseData.entries contains:

- frequency_Hz — driving frequency
- A_m — measured drive amplitude
- B_m — measured slider response amplitude
- B_over_A — normalized response amplitude
- phi_rad — phase lag in radians
- phi_deg — phase lag in degrees
- trial_index — trial number
- t_s — time vector
- x_slider_m — time-resolved slider position

## Plotting example

The script plot_release_data.m loads all seven release files and reproduces a representative added-mass and damping coefficient plot from the released trial-level data.

To run the example, place plot_release_data.m in the same directory as the .mat files and run:

matlab plot_release_data 

## Notes

All dimensional quantities are stored in SI units unless otherwise noted. The released files contain the processed experimental quantities used for the manuscript figures, along with the time-resolved slider trajectories for each trial.

---

# Oscillating Interfacial Sliders Data Release (v2)

[Version 2](v2_extended/) includes sample videos for all seven slider configurations. At each frequency, `videos/` shows one trial with tracking markers and synchronized displacement plots. The matching file in `tracked_trajectories/` contains both the driving displacement signal as well as the slider response signal. 

Each trial contains the following fields.

- `t_s` — time in seconds
- `x_carriage_m` — horizontal carriage displacement in meters
- `x_slider_m` — horizontal slider displacement in meters
- `frequency_Hz` — nominal driving frequency in hertz
- `fps` — video frame rate in frames per second
- `trial_index` — trial number (1–3)

## Plotting example

```matlab
plot_figure2ab
plot_figure2c
```

`plot_figure2ab` fits sinusoids to both trajectories over 16 ≤ ft < 34. It plots the amplitude ratio and phase lag for each trial. These values can differ slightly from v1.

`plot_figure2c` plots the measured slider displacement, prescribed sinusoidal drive, and four-step Adams–Bashforth solution, all normalized by the fitted carriage amplitude.

[Supplementary material](v2_extended/supplementary_material/) includes the PDF and Movies S1–S3.
