# Low-dose prophylaxis versus on-demand treatment for severe hemophilia A in Indonesia

R code for the cost-utility analysis in:

> Putri S, Atika N, Khoe LC, Pertiwi DT, Chozie NA, Sudarmanto B, Primacakti F, Lubis B, Widjajanto PH, Susanah S. Low-dose prophylaxis versus on-demand treatment for children with severe hemophilia A in Indonesia: a cost-effectiveness analysis. *Cost Effectiveness and Resource Allocation* (under review).

Conceptual model is published in:
> Khoe, L. C., Atika, N., Pertiwi, D. T., & Putri, S. (2026). Low-Dose Prophylaxis Versus On-Demand Treatment for Children with Severe Hemophilia A in Indonesia: A Conceptual Model. Kesmas, 21(1), 68-77.

The model compares low-dose prophylaxis (LDP) with on-demand (OD) treatment for children with severe hemophilia A in Indonesia, from a societal perspective, over a lifetime horizon.

![Model structure](results/Figure1_model_structure.png)

## Model at a glance

| | |
|---|---|
| Model type | Markov cohort model, 4 health states (base state, joint bleeding, target joint, death) |
| Cohort | Children with severe hemophilia A without inhibitors, entering at age 12 |
| Time horizon | 80 annual cycles (age 12 to 92) |
| Perspective | Societal (direct medical, direct non-medical and productivity costs) |
| Outcome | QALYs; ICER in IDR and USD (conversion year: 2025) per QALY gained |
| Discounting | 3% per year for costs and outcomes |
| Thresholds | 1×, 2× and 3× GDP per capita (Indonesian HTA guideline) |

## Files

| File | Description |
|---|---|
| `ldp_od_markov.R` | The model, one-way sensitivity analysis, probabilistic sensitivity analysis (PSA) and Figures 2–4 |
| `figure1_model_structure.R` | Figure 1 (model diagram) |
| `parameters.csv` | All input parameters: values, distributions and sensitivity ranges (Table 1 of the paper) |
| `results/results.txt` | Main results: costs, QALYs and ICER by hospital class, PSA summary, transition-matrix check, top DSA parameters |
| `results/dsa.csv` | One-way sensitivity analysis results |
| `results/psa_draws.csv` | The 1,000 PSA iterations, including the sampled base-state transitions and the validity check of every transition matrix |

## How to run

You need [R](https://cran.r-project.org/) (tested with 4.3.3) and the `ggplot2` package (tested with 3.4.4).

```r
install.packages("ggplot2")
```

Download this repository, open a terminal in its folder and run:

```bash
Rscript ldp_od_markov.R
Rscript figure1_model_structure.R
```

Results and figures are written to the `results` folder. The random seed (20261105) is fixed, so the results are reproduced exactly.

## Citation

If you use this code, please cite the paper above. See also `CITATION.cff`.

## License

Code: MIT License (see `LICENSE`).

## Contact

Septiara Putri, Center for Health Economics and Policy Studies (CHEPS), Faculty of Public Health, Universitas Indonesia
