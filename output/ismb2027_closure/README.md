# Enzyme screening evaluation supplement

This supplement evaluates historical hydrolase assay panels and frozen UniProt search results. The original assay panels, fitted models, scoring weights and previous result tables are unmodified. Screening outcomes are descriptive at the study and reaction level.

## Verification status

| Status | Evidence |
| --- | --- |
| Completed | Reconstruction of Esterase 2018 and Huang 2015 from source workbooks, cross-check of the Gao 2014 pilot against Tables 3–5, six ranking policies, equal cold-cache inference, paired reaction results, and single-property ablations. |
| Partial | Database recall and ranking were measured on three search scopes. The positive result came from a source-strain-constrained search in the modern catalogue. Training exposure and whole-family screening were evaluated within documented sequences, reactions and known assay family assignments. |
| Pending | Independently confirming open retrieval and ranking across unseen families, source-independent calibration of turnover at useful scale, full pretraining-family exposure, and EzHit inference on Huang 2015. |

## Historical panels

| Panel | Role | Enzymes × reactions | Detected / assay non-detections | Scope |
| --- | --- | ---: | ---: | --- |
| Gao 2014 | Development pilot | 5 × 5 | 11 / 14 | GH1 and GH3 from one strain. Table 4 provides qualitative oligosaccharide signals, Table 3 provides chromogenic detections, and Table 5 provides four quantitative turnover estimates on one substrate. |
| Esterase 2018 | Main external comparison | 124 × 5 | 125 / 495 | Named esterase families. Whole-cell activity combines catalysis and expression. Quantitative outcomes are compared within each substrate. |
| Huang 2015 | Secondary external comparison | 214 × 5 | 227 / 843 | Source-defined SFLD subgroups within the HAD superfamily. Background-corrected absorbance above 0.2 is a detection. The model uses 25 °C as a proxy for the reported room temperature. |

Blank or unresolved observations retain their original status. Database candidates lacking a matching measured sequence remain unlabeled. The independently reported activity, absorbance and turnover endpoints have distinct units. [Gao original tables](https://journals.asm.org/doi/full/10.1128/jb.02194-14) · [Esterase study and supplement](https://pubs.acs.org/doi/10.1021/acschembio.7b00996) · [Huang study](https://doi.org/10.1073/pnas.1423570112)

## Candidate retrieval

The fixed UniProt 2026_04 search plan is evaluated by exact assay sequence match on the full deduplicated pool and then by the deployed property Top-5. Each channel accepted at most two pages of 150 entries. The global cellobiose EC channel was capped. Positive-family recovery counts the number of families with at least one recovered assay positive.

| Scope | Database pool | Known positives recovered | Positive families recovered | Top-5 known positives | Top-5 without assay labels |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cellobiose, global | 414 | 0/2 | 0/2 | 0/2 | 5 |
| Cellobiose, known source strain | 12 | 2/2 | 2/2 | 1/2 | 4 |
| Ethyl acetate, global | 298 | 0/8 | 0/2 | 0/8 | 5 |

The two scoped positives come from GH1 and GH3. The UniSave check confirms pre-publication sequences for matches in the modern strain-scoped pool. Retrieval still used current annotations and prior source-strain information. The conditional retention of retrieved positives is 1/2 for the strain case and undefined for the two zero-recall global cases. These denominators are known positives in the historical panels. [UniProt search API](https://www.uniprot.org/help/api_queries) · [UniSave entry history](https://www.uniprot.org/help/entry_history)

## Property model validation

All three frozen local models are composition and hashed dipeptide ExtraTrees baselines. Recovered training, validation and test records match their recorded source hashes, split keys and stored test predictions to numerical tolerance. The sequence-neighbor audit searches the full development split from the model manifest, using the same MMseqs2 identity and coverage rule as the historical assay audit.

| Endpoint | Sources and train / validation / test rows | Test metric | Test rows with a development neighbor | Metric after neighbor removal |
| --- | --- | --- | ---: | --- |
| log₁₀(kcat / s⁻¹) | CatPred data and author OOD40 subset, 18,968 / 3,907 / 160 | MAE 1.234, RMSE 1.596 | 5 | MAE 1.260, RMSE 1.618 |
| Tm (°C) | ProMelt training source and author test set, 27,527 / 6,898 / 6,398 | MAE 5.081, RMSE 6.823 | 946 | MAE 4.974, RMSE 6.688 |
| *E. coli* soluble expression | PSI Biology and NESG, 8,188 / 2,921 / 1,323 | AUROC 0.667, AP 0.772, Brier 0.214 | 77 | AUROC 0.666, AP 0.768, Brier 0.215 |

The frozen splits share zero exact test versus development sequences. The MMseqs2 matches above qualify the author split descriptions, including the nominal ProMelt sequence separation. The Tm endpoint is a sequence-based estimate in degrees Celsius and does not capture buffer-specific stability. The solubility probabilities apply to the *E. coli* expression setting represented by the model and lack calibration for other expression conditions. Neither endpoint has validation measurements in these historical candidate-ranking panels. [CatPred data](https://github.com/maranasgroup/catpred) · [ProMelt archive](https://zenodo.org/records/20067528) · [NetSolP training and test data](https://services.healthtech.dtu.dk/services/NetSolP-1.0/)

The turnover test has 100 records with a substrate string already seen in training or validation and 13 missing temperature or pH. The nominal 90% validation residual interval has radius 2.503 log₁₀ units and covers 136/160 observations on the author OOD40 subset, or 131/155 after neighbor removal. In the Gao pNP-glucoside cross-check, two of four assayed proteins have training or validation neighbors and nine fitted-development records match the normalized reaction. MAE is 0.666 log₁₀ units on the four cases and 1.133 on the two without detected sequence neighbors. This is a descriptive assay check with reaction exposure and is insufficient for independent turnover calibration. The Esterase whole-cell readout and Huang absorbance are distinct experimental endpoints. [Gao original turnover measurements](https://journals.asm.org/doi/full/10.1128/jb.02194-14)

## Ranking implementations and budget

Let `S` denote the mean specificity score of the five EzHit general checkpoints on Gao and Esterase. Huang uses the mean sigmoid output of the two frozen local B1 checkpoints. Ensemble standard deviation `σ` is a ranking signal. The three bounded score contributions are `a = 0.10 clip(log10(max(kcat, 0.001))/3)`, `t = 0.02 clip((Tm − 50)/30)` and `s = 0.03 clip(2p − 1)`, with clipping to [−1, 1]. Inputs are protein sequence and reaction chemistry for specificity, the first reactant plus temperature and pH for turnover, sequence for Tm, and sequence with the fixed *E. coli* expression model for solubility.

| Method | Score | Auxiliary selection |
| --- | --- | --- |
| EzHit alone or local PU B1 alone | S | None |
| kcat only | Predicted kcat in s⁻¹ | Every candidate, kcat |
| Fixed three-property fusion | a + t + s | Every candidate, all three |
| Full-pool evidence fusion | S + a + t + s | Every candidate, all three |
| Fixed-budget fusion | S + available contributions | First B by S, all three |
| Adaptive-budget fusion | S + available contributions | First B by ascending abs(S − S at the Top-K boundary) − σ, all three |

Missing and unrequested contributions add zero under the evidence-fusion policies. Ties in deployed rankings use SHA-256 of the protein sequence. The matched comparisons use the same candidates and K within each reaction. K and B are 2 and 2 in Gao, and 5 and 12 in the external panels. The budget is in candidate–property evaluations. A successful cold-cache batch invokes one auxiliary estimator for one property on all selected candidates. `comparison.tsv` records available predictions, candidate–property calls and estimator batches via the validated live runs. `specificity_cost.tsv` reports the shared upstream workload separately. Warm-cache methods start with empty caches per study and reuse successful Tm and solubility values over reactions. Actual request counts are retained by method. Execution time is descriptive on the recorded process and hardware.

| Panel | Fixed Top-K detections | Adaptive Top-K detections | Cold auxiliary calls, each | Warm auxiliary calls, fixed / adaptive |
| --- | ---: | ---: | ---: | ---: |
| Gao | 3/10 | 2/10 | 30 | 18 / 18 |
| Esterase | 11/25 | 11/25 | 180 | 116 / 122 |
| Huang | 5/25 | 5/25 | 180 | 86 / 88 |
| Esterase, exposure-filtered | 4/20 | 4/20 | 144 | 82 / 92 |

Gao has one reaction with one fewer adaptive hit. Every other paired hit difference is zero. EzHit alone also recovered 11/25 and 4/20 on the two Esterase rosters, with zero additional property calls. This comparison concerns computational allocation on retrospective assays. The ablations rescore the same pool from frozen evidence, with an empty cache per method and one property omitted at a time. For Esterase, the full-pool fusion had 11 hits, omission of kcat had 10, and either other omission had 11. The four exposure-filtered Esterase reactions had four total hits across all five ablation policies. [EzHit reference implementation](https://github.com/ld139/EzHit)

## Leakage and family exposure

Exact sequences, normalized reactions and study-spanning clusters were zero between the three frozen panels. External family labels were absent in the development pilot according to source-defined taxonomies. Homology screening used MMseqs2 with at least 40% identity on at least 80% of both sequences. The archived EzHit comparison found 55 distinct Huang sequences in supervised training or validation, one Esterase reaction match in 66 training rows, and zero exact pairs. An extensive reaction audit found 451,818 archive rows with generic atom tokens on a reaction side, outside the resolved matching scope.

`family.tsv` counts per-family positive recovery from the same mixed-family Top-K. In the conservative Esterase sensitivity analysis, a whole named family was eligible only if every member survived the documented training-neighbor exclusions, its source family label was absent from the development study, and reaction overlap was removed. Only the carbohydrate esterase-like family met these criteria and had at least K members. Its six enzymes were assayed on four retained substrates. The kcat-only and three-property policies each recovered one detection in 20 slots, and the four specificity-based policies recovered zero. This small fold uses K = 5 and B = 6, so both budget policies score the entire fold. Full family annotation is unavailable for the upstream models and pretrained encoder. This sensitivity analysis measures documented exposure and remains insufficient for a claim of model-level unseen-family generalization.

## Reproduce

From the supplementary archive directory with Python 3.10 or newer:

```text
python -S -m enzyme_miner.screening_closure --work evidence --replay-archive ismb2027_replay.zip --out rebuilt
```

Compare the TSV files under `rebuilt` with the supplied copies under `tables`. The reconstruction uses frozen per-candidate predictions and reruns the policies and ablations. For the figure, rerun without `-S` and append `--plot` in an environment with Matplotlib. The supplied live traces record model calls. The public bundle carries checksums and derived audit artifacts. It depends on the local verified model weights, supplements and UniProt snapshot only when regenerating predictions or running the source audits.

To run the source audit in the project workspace, install the same validated model environment and the workbook dependencies `xlrd==2.0.2` and `openpyxl==3.1.5`. Run the closure command above using `--work results/ismb2027_screening --replay-archive output/ismb2027_replay.zip --refresh-audits`. The turnover and property validation audit is available through `python -m enzyme_miner.screening_property_audit --help`. Use `screening_comparison --cold-cache` with the same panel, model and exposure arguments as the matching prior warm-cache report to regenerate the live traces.
