# Code for "A simple set of behavioral rules can recapitulate Hymenoptera social diversity".

This folder contains the models, figure notebooks, input data, and exported panels.
All paths are relative to this folder.

## Files

| File                          | Purpose                                                                                                                               |
| ----------------------------- | ------------------------------------------------------------------------------------------------------------------------------------- |
| `model.jl`                  | Gillespie algorith for simulating the model.                                                                                          |
| `model_closed_nests.jl`     | Gillespie algorith for simulating the model under the assumption of closed colonies: fixed group size and emerging females disperse. |
| `model_season.jl`           | Simulation of an open nest over a finite season: the end of the season also contributes to the dispersal stimulus.                    |
| `Simulate.ipynb`            | Set parameters, simulate an open or closed nest, and plot its trajectory.                                                             |
| `Figure2a_EDFig1.ipynb`     | Classify and plot Figure 2a and Extended Data Figure 1 from supplied CSVs.                                                            |
| `Figure3d.ipynb`            | Classify and plot Figure 3d.i-ii from supplied CSVs.                                                                                  |
| `EDFig3.jl`                 | Run the reproductive-turnover and heterogeneity analysis and write CSV results.                                                       |
| `EDFig3.ipynb`              | Read those CSVs and plot Extended Data Figure 3.                                                                                      |
| `Figure2bcf.jl`             | Run the finite-season social-type grids (Figure 2b, c; Extended Data Figure 2) and the two example nests (Figure 2f) and write CSV results.|
| `Figure2bcf_EDFig2.ipynb`   | Read those CSVs and plot Figure 2b, c, f and Extended Data Figure 2.                                                                  |

## Model notation

| Code                       | Paper        | Meaning                                                          |
| -------------------------- | ------------ | ---------------------------------------------------------------- |
| `R`, `P`, `N`        | R, P, N      | Reproductive, non-reproductive, and total adult counts.          |
| `L`                      | L            | Larval count.                                                    |
| `alpha`, `beta`          | α, β         | Adult-mediated inhibition strength and inhibition per larva.     |
| `gamma`                  | γ            | Contribution of reproductive inhibition to dispersal.            |
| `delta`                  | δ            | Dispersal stimulus from each adult nestmate.                     |
| `theta_DP`               | θ_DP         | Dispersal threshold; theta_DP / delta is the social tolerance.   |
| `theta_RI`, `Theta_RI`   | θ_RI, Θ_RI   | Baseline and resistant-female inhibition thresholds.             |
| `sigma_RI`, `sigma_DP`   | σ_RI, σ_DP   | Reproductive-inhibition and dispersal stimuli.                   |
| `Gamma`                  | Γ           | Threshold-response function.                                     |
| `eta`, `lambda`, `b`     | η, λ, b      | Response steepness, maximum behavioral rate, and egg-laying rate.|
| `S`, `w`               | S, w         | Season length and width of the decline in foraging availability. |
| `tau`                    | τ            | Conversion factor between seasonal cues and dispersal stimulus.  |
