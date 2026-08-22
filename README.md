# Unit Commitment Prediction and Optimization Acceleration Based on Machine Learning

Predicting the on/off commitment of thermal generating units with machine learning classifiers, and injecting those predictions as a **warm start** into a MISOCP unit commitment solver to cut computation time without giving up feasibility or optimality.

B.Sc. thesis project — Department of Electrical Engineering (Control), Amirkabir University of Technology (Tehran Polytechnic).

---

## Overview

The unit commitment (UC) problem is solved daily by system operators under a hard computational deadline. As wind penetration grows, the problem must be re-solved more often, and a mixed-integer solver that runs out of time returns a solution with a large optimality gap — which is expensive.

This project exploits the fact that the *same* UC problem is solved every day with only slightly different inputs. Historical solutions are used to train binary classifiers that predict the commitment vector for a new day. The prediction is repaired for feasibility and handed to the solver as an initial incumbent, so the branch-and-bound tree can be pruned immediately instead of from scratch.

Two classifier families are compared:

- **SVM** — a support vector machine, equivalent to a Wasserstein distributionally robust classifier, giving an out-of-sample performance guarantee.
- **Random Forest** — a non-parametric ensemble baseline.

Because the solver still solves the original problem, feasibility and optimality of the final solution are preserved. The learning stage only changes *how fast* the solver gets there.

---

## Method

The framework runs in two phases.

### Offline

1. **Scenario generation.** Random perturbations are applied around reference load and wind profiles.
2. **Adaptive stopping.** Sampling continues until the Good–Turing estimate of the probability of encountering an unseen commitment strategy falls below a tolerance, so the dataset size is set by the complexity of the network rather than guessed.
3. **Labelling.** Each scenario is solved to optimality as a MISOCP with the exact solver; the optimal binary commitment vector becomes the label.
4. **Training.** One independent binary classifier is trained per (unit, hour) pair. Labels are mapped to `{-1, +1}`; features are standardized.

### Online

1. New day-ahead load and wind forecasts arrive.
2. Classifiers predict the commitment status of every unit over the 24-hour horizon.
3. A **repair heuristic** post-processes the raw prediction, scanning for startup/shutdown events and forcing any violated minimum-up / minimum-down window to a consistent value. This guarantees the warm start is time-feasible before it reaches the solver.
4. The repaired vector is injected as a MIP start.

### Optimization model

The UC problem is formulated with:

- Quadratic fuel cost plus startup and shutdown cost
- Binary commitment / startup / shutdown logic
- Active and reactive output limits, ramp rates, minimum up and down times
- **AC** power flow, not DC

The non-convex AC equations are handled with the standard two-stage relaxation: auxiliary variables `W`, `R`, `I` replace the squared voltage magnitudes and trigonometric products, and the equality `R² + I² = W_i W_j` is relaxed to an inequality, yielding a second-order cone. The result is a **MISOCP**.

---

## Test system

IEEE 118-bus:

| Property | Value |
|---|---|
| Thermal units | 54 |
| Transmission lines | 186 |
| Load buses | 91 |
| Planning horizon | 24 h |
| Binary decision variables | 1,296 |
| Feature vector dimension | 93 |
| Training scenarios | 5,000 |
| Test scenarios | 1,000 |

Data sources: IEEE 118-bus standard case for network and unit parameters, PJM profiles for load, NREL for wind.

---

## Results

### Classification accuracy

Misclassified samples out of 1,000 test scenarios:

| Model | Nominal test set | Shifted test set |
|---|---|---|
| SVM | 107 | 135 |
| Random Forest | 216 | 312 |

### Solver acceleration

**Scenario 1 — 600 s time limit.** Average optimality gap when the solver is stopped at the deadline:

| Warm start | Optimality gap |
|---|---|
| None (cold start) | 12.40% |
| Random Forest | 8.80% |
| SVM | 6.15% |

**Scenario 2 — no time limit.** Speed-up factor to reach the optimal solution:

| Warm start | Speed-up |
|---|---|
| None (cold start) | 1.00× |
| Random Forest | 1.19× |
| SVM | 1.42× |

The SVM warm start reduces solution time by 42% and roughly halves the gap reachable inside a tight operational window.

### Tuned hyperparameters

| Model | Parameter | Search range | Selected |
|---|---|---|---|
| SVM | Wasserstein regularization λ | 10⁻³ – 10² | 0.05 |
| Random Forest | `n_estimators` | 50 – 300 | 200 |
| Random Forest | `max_depth` | — | 15 |
| Random Forest | `max_features` | — | 9 (≈ √93) |

Selected by grid search with 4-fold cross-validation.

---

## Repository structure

### Code

| File | Description |
|---|---|
| `socp_uc_118bus.m` | MISOCP unit commitment model for the IEEE 118-bus system, with conic-relaxed AC power flow. Solves each scenario to optimality to produce the commitment labels. |
| `SVM_crossvalidation` | Trains one binary SVM classifier per (unit, hour) pair. Regularization parameter tuned by 4-fold cross-validation. |
| `best_svm.joblib` | Serialized trained classifier, ready to load with `joblib.load()` for prediction without retraining. |

### Network and system data

| File | Description |
|---|---|
| `Data_118bus.mat` | IEEE 118-bus network data — line impedances, thermal limits, generator cost coefficients and operating constraints. |
| `Demand118.mat` | Hourly demand profiles at the load buses. |
| `Windfarm_118bus.mat` | Wind farm locations and capacities. |
| `Features118.mat` | Assembled feature matrix used as classifier input. |

### Wind scenario datasets

| File | Description |
|---|---|
| `wind_train.csv` | Training scenarios. |
| `wind_test_b.csv` | Biased test set — drawn close to the training distribution. |
| `wind_test_unb.csv` | Unbiased test set — deliberately less similar to the training distribution, used to measure out-of-sample robustness under distribution shift. |

## Usage

1. Run `socp_uc_118bus.m` in MATLAB to solve the UC problem across the wind and demand scenarios and generate the optimal commitment labels.
2. Run `SVM_crossvalidation` to train the per-(unit, hour) classifiers with 4-fold cross-validation. The selected model is saved to `best_svm.joblib`.
3. Load `best_svm.joblib` to predict commitments for a new feature vector, then inject the prediction into the solver as a MIP start.

!! for randomforest joblib file contact me because it is large and can not be uploaded:
mahtabseyedmirzaei@gmail.com
---

## Citation

```bibtex
@thesis{seyedmirzaei2026uc,
  author      = {Seyedmirzaei, Mahtab},
  title       = {Unit Commitment Prediction and Optimization Acceleration
                 Based on Machine Learning Algorithms},
  type        = {B.Sc. Thesis},
  institution = {Amirkabir University of Technology (Tehran Polytechnic)},
  address     = {Tehran, Iran},
  year        = {2026}
}
```

---

## Author

**Mahtab Seyedmirzaei** — Department of Electrical Engineering, Amirkabir University of Technology
Supervisor: **Dr. Mehdi Karrari**
