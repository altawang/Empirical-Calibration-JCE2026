# Empirical Calibration of P-values under Unmeasured Confounding

This repository provides the R simulation framework supporting the study:

> **Evaluating empirical calibration of P-values under unmeasured confounding bias: a simulation study and real-world application**  
> *Journal of Clinical Epidemiology* (2026)  
> **Authors:** Mengyao Wang, Wenwen Li, Zhenzhen Lu, Yingying Wang, Lihong Huang, Feng Chen

---

## 📖 Project Overview

This project systematically evaluates the statistical performance of empirical P-value calibration using negative controls under varying structures of unmeasured confounding.

The framework investigates:
- **Type I error control**
- **Statistical power (Type II error)**
- **Robustness** to violations of the *U-comparability assumption*
- Influence of the **number of negative controls**
- Impact of **sample size** and **bias direction**

The simulations are designed to examine how empirical calibration behaves under controlled bias-generating mechanisms and to clarify its practical reliability in real-world evidence studies.

---

## 🧪 Simulation Scenarios

The simulation framework includes structured scenarios representing different levels of adherence to the U-comparability assumption:

| Scenario | Description |
| :--- | :--- |
| **Scenario 1** | Ideal U-comparability |
| **Scenario 2** | Realistic U-comparability |
| **Scenario 3** | Complete violation of U-comparability |
| **Scenario 4a/b** | Partial violations (mixed settings) |

Each scenario compares **calibrated** and **uncalibrated** inference under systematically varied confounding structures.

---

## 🚀 Run the Simulation

### Step 1: Download the Script
Download the `Simulation_Framework.R` file from this repository.

### Step 2: Execute the Script
Open the file in **R** or **RStudio** and run the script.

The program is fully automated and will:

- Execute simulations for all scenarios (S1–S4)
- Automatically create a folder named `Simulation_Results`
- Export all results as `.xlsx` files

**Note:** No additional configuration is required.

---

## ⚠️ Reproducibility Statement

The code in this repository has been refactored from the original analysis scripts to improve clarity, modularity, and computational efficiency.

Although the underlying data-generating mechanisms and analytical logic remain unchanged, minor variations in random number consumption order during refactoring may result in small numerical differences (e.g., decimal-level variation) compared to the exact values reported in the published article.

These variations do **not** affect:

- Statistical trends  
- Error rate behavior  
- Overall conclusions  
- Interpretation of findings  

---

## 📎 Citation

If you use this code or its findings in your research, please cite:

Wang M, Li W, Lu Z, Wang Y, Huang L, Chen F.  
*Evaluating empirical calibration of P-values under unmeasured confounding bias: a simulation study and real-world application.*  
Journal of Clinical Epidemiology. 2026.

---

## 📬 Contact

**Mengyao Wang**  
Master’s Candidate in Clinical Epidemiiology and Evidence-Based Medicine  
Zhongshan Hospital, Fudan University
