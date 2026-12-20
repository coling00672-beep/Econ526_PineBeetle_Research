# Econ526 Mountain Pine Beetle Impact on Logging Activity in British Columbia
This is my end of term research project for my Econ526 Quantitative Economics with Data Science Applications course at UBC VSE.
Using the FRDR "Raster datasets relevant to mountain pine beetle outbreak ecology in the province of British Columbia" dataset from Koch and Lewis (2020) at the University of Alberta for all of my analysis in R.

Refer to the renv.lock file to see version and package details. R 4.5.3 used for this project

The code for this project can be found in the [R](./R/) folder. The code for this project is broken up into 7 main scripts. Scripts were broken up this way to aleviate the burden of rerunning different specifications, because some steps (like the initial import and cleaning of the data) takes hours to run. 
- 00_setup.R doesn't have anything to run in it. Its just the switches for sampling rules and a source of definitions for later scripts to pull from. Analysis can be tweaked by playing with the switches there. The settings for my specifications and results as they appear in my paper are saved to what you see in 00_setup.R.
- 01_pilot.R checked which layers existed and ensured geometries overlapped.
- 02_import.R batch imports the data as it is too big to take at once. I selects only the four layers that I need for my analysis, along with the underlying BC geometry of the data.
- 03_clean.R imposes the cleaning and sampling rules that are discussed in the [research paper](./paper/) folder in this repository.
- 04_estimate.R runs my TWFE, Sun-Abraham, and Callaway-Sant'Anna estimates both with and without pine share adjustments. The plots are also drawn here.
- 05_robustness.R runs my robustness checks on spillover terms, HonestDiD, error clustering, treatment thresholds, neighbourhood cut rule radii.
- functions.R holds all the custom functions used throughout the scripts.
- 03b_diagnostics.R, 03c_treat_dist, and 06_figures.R were made for me to test out what is causing my pre-trends, play around with some sampling rules, and make my plots. These three are not necessary to run with the others.
Running each of the main scripts sequentially, 00->01->02->03->04->05 will reproduce the results shown in the research paper.
All random steps (control thinning, bootstrap) use fixed seeds set in 00_setup.R and functions.R, so the scripts reproduce every reported number exactly.

## AI Disclaimer
AI (Claude Opus 5.5) was used in the production and assistance of producing the code seen in this repository.
