| Section | Manuscript number | Published | As published (rerun) | Corrected pipeline | Status |
|---|---|---|---|---|---|
| Cohorts | cohorts in compendium | 21 | 21 | 21 | exact |
| Cohorts | cohorts passing the gate | 15 | 14 | 14 | exact |
| Cohorts | samples | 1121 | 1086 | 1086 | exact |
| Cohorts | response-labeled | 905 | 873 | 873 | exact |
| Cohorts | with overall survival | 862 | 862 | 862 | exact |
| Cohorts | pooled responder rate | 0.33 | 0.3299 | 0.3299 | exact |
| Cohorts | cancer types | 6 | 5 | 5 | exact |
| Cohorts | 'Mariathasan n=348, Braun n=181' | 348 / 181 | 348 / 181 samples; 235 / 142 labeled |  | exact |
| Signatures | signatures (12 canonical + 90 IOBR) | 102 | 102 | 102 | exact |
| Signatures | signature x cohort tests | 1463 | 1463 | 1424 | exact |
| Signatures | mean AUROC over tests | 0.549 | 0.5489 | 0.5414 | exact |
| Signatures | median AUROC over tests | 0.548 | 0.5486 | 0.5413 | near |
| Signatures | tests below 0.55 | 0.51 | 0.5038 | 0.5281 | near |
| Signatures | top signature mean AUROC | 0.649 | 0.649 |  | exact |
| Signatures | 'median gene coverage 92%' | 0.92 | mean 0.918; median 1.00 | 0.9722 | exact |
| Random-signature null | tests beating the null at p<0.05 | 30.5% (446) | 30.3% (443); 434-446 over 10 seeds | 27.6% | monte-carlo |
| Random-signature null | canonical predictors beating the null | 44.5% | 46.8% (81/173); 45.1-46.8% over seeds | 48.8% | near |
| Random-signature null | median null 95th percentile | 0.621 | 0.6222 | 0.6205 | monte-carlo |
| Random-signature null | mean null AUROC | 0.489 | 0.4889 | 0.4972 | exact |
| Random-signature null | signatures FDR<0.05 with positive effect | 68 | 68 | 56 | monte-carlo |
| Random-signature null | null-beating rate by cohort, lowest | 2% (Miao, Nathanson) | Miao1 2.0%, Nathanson 2.0% |  | exact |
| Random-signature null | null-beating rate by cohort, highest | 66% (Liu, Gide) | Liu 64.4%, Gide 63.4% |  | near |
| Random-signature null | no cancer type exceeds 48% | 47.6% (gastric) | 46.5% (Gastric) |  | near |
| Random-signature null | bladder and renal lowest | 15-18% | Bladder 13.9%, Kidney 17.2% |  | monte-carlo |
| Random-signature null | canonical rate across three seeds | 0.47-0.48 | 0.451-0.468 |  | near |
| Single axis | PC1 variance explained, mean | 0.55 | 0.5463 | 0.5554 | exact |
| Single axis | PC1 variance explained, max | 0.76 | 0.7568 | 0.7472 | exact |
| Single axis | corr(PC1, T-cell-inflamed profile) | 0.79 | 0.7901 | 0.8335 | exact |
| Single axis | Venet Pearson r | 0.79 | 0.7887 | 0.8165 | exact |
| Single axis | Venet R-squared | 0.63 | 0.622 | 0.6667 | near |
| Infiltration confound | corr(axis, ESTIMATE immune) | 0.63 | 0.6289 | 0.6256 | exact |
| Infiltration confound | corr(axis, tumor purity) | -0.68 | -0.6707 | -0.6264 | near |
| Infiltration confound | ESTIMATE immune mean AUROC | 0.63 | 0.6238 |  | near |
| Infiltration confound | best-10 mean AUROC | 0.64 | 0.6396 | 0.6352 | exact |
| Infiltration confound | mean AUROC after removing infiltration | 0.503 | 0.5035 | 0.5115 | exact |
| Meta-analysis | signatures meta-analyzable | 100 | 100 | 99 | exact |
| Meta-analysis | best pooled AUROC (95% CI) | 0.628 (0.563-0.689) | 0.628 (0.563-0.689), T_cell_inflamed_GEP_Ayers_et_al | 0.627 | exact |
| Meta-analysis | pooled CIs excluding 0.5 | 32 | 32 | 33 | exact |
| Meta-analysis | median I-squared | 15% | 15.2 | 14.9 | exact |
| Transferable ceiling | single axis, leave-one-cohort-out | 0.594 | 0.5972 | 0.6018 | near |
| Transferable ceiling | single axis 95% CI | 0.562-0.658 | 0.558-0.671 |  | near |
| Transferable ceiling | axis + ESTIMATE immune (Fig 7A) | 0.582 | 0.5839 |  | near |
| Transferable ceiling | ESTIMATE immune alone | 0.556 | 0.5568 | 0.5874 | near |
| Transferable ceiling | full 102-signature panel | 0.553 | 0.5544 | 0.567 | near |
| Transferable ceiling | panel + infiltration | 0.55 | 0.552 | 0.58 | near |
| Transferable ceiling | random 102-gene-set panel | 0.441 | mean 0.482, sd 0.034, range 0.406-0.535 over 20 seeds | 0.5079 | monte-carlo |
| Transferable ceiling | best signature selected within cohort | 0.76 | 0.7602 | 0.7634 | exact |
| Transferable ceiling | within-cohort trained panel | 0.624 | 0.610-0.624 over 4 fold seeds | 0.6123 | monte-carlo |
| Transferable ceiling | optimism gap | 0.17 | 0.163 | 0.162 | near |
| Robustness | mean-z vs ssGSEA, Pearson r | 0.94 | 0.9343 | 0.9374 | near |
| Robustness | mean-z vs ssGSEA, Spearman rho | 0.93 | 0.9253 | 0.9363 | exact |
| Robustness | Venet R-squared under ssGSEA | 0.81 | 0.8161 | 0.8875 | near |
| Robustness | PC1 variance explained under ssGSEA (Fig 8C) | 0.43 | 0.3981 | 0.4265 | unresolved |
| Robustness | top signatures, standard definition | 0.645 | 0.6452 |  | exact |
| Robustness | top signatures, CR/PR vs PD | 0.633 | 0.6336 |  | exact |
