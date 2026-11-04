# Code for "A simple set of behavioral rules can recapitulate Hymenoptera social diversity".

This folder contains the models, figure notebooks, input data, and exported panels.
All paths are relative to this folder.

## Files

| File                      | Purpose                                                                                                                               |
| ------------------------- | ------------------------------------------------------------------------------------------------------------------------------------- |
| `model.jl`              | Gillespie algorith for simulating the model.                                                                                          |
| `model_closed_nests.jl` | Gillespie algorith for simulating the model under the assumption of closed colonies: fixed group size and emerging females disperse. |
| `Simulate.ipynb`        | Set parameters, simulate an open or closed nest, and plot its trajectory.                                                             |
| `Figure2_EDFig1.ipynb`  | Classify and plot Figure 2a-c and Extended Data Figure 1 from supplied CSVs.                                                          |
| `Figure3d.ipynb`        | Classify and plot Figure 3d.i-ii from supplied CSVs.                                                                                  |
| `EDFig2.jl`             | Run the reproductive-turnover and heterogeneity analysis and write CSV results.                                                       |
| `EDFig2.ipynb`          | Read those CSVs and plot Extended Data Figure 2.                                                                                      |

## Model notation

| Code                       | Paper        | Meaning                                                        |
| -------------------------- | ------------ | -------------------------------------------------------------- |
| `R`, `P`, `N`        | R, P, N      | Reproductive, non-reproductive, and total adult counts.        |
| `L`                      | L            | Larval count.                                                  |
| `alpha`, `beta`        | α, β       | Aggression and larval inhibition strengths.                    |
| `gamma`                  | γ           | Aggression contribution to dispersal.                          |
| `delta`                  | δ           | Crowding contribution per nestmate.                            |
| `theta_ST`               | θ_ST        | Social-tolerance threshold.                                    |
| `theta_RI`, `Theta_RI` | θ_RI, Θ_RI | Ordinary and resistant inhibition thresholds.                  |
| `sigma_RI`, `sigma_ST` | σ_RI, σ_ST | Reproductive-inhibition and dispersal stimuli.                 |
| `Gamma`                  | Γ           | Threshold-response function.                                   |
| `eta`, `lambda`, `b` | η, λ, b    | Sigmoid steepness, behavioral rate scale, and egg-laying rate. |
