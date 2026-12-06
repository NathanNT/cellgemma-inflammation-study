# Testing CellGemma on human inflammatory responses

[Read the research manuscript (PDF)](paper/CellGemma_inflammation_study.pdf) · [Editable manuscript](paper/manuscript.html) · [Two exact model inputs for one donor](example)

This independent secondary analysis evaluates whether CellGemma can distinguish two inflammatory signals, rank candidate compounds, and recover the average molecular response of a treated joint. The manuscript describes the experiments, their limitations and the evidence for each conclusion.

| What was predicted? | Independent biological units | Result |
|---|---|---|
| Which cytokine leads to higher IL6 RNA? | 6 cartilage and 6 synovial fibroblast donors with knee osteoarthritis | Measurements favored IL-17A over IL-17F in 12/12. The targeted score favored IL-17F in 12/12. |
| Which gene activations or compounds lower inflammatory signals most? Rankings sealed before unblinding. | 2 blood donors for 24 genes, 3 blood donors for 24 and 138 compounds, one activated lot for 24 compounds | Rank agreement with measurements between −0.13 and +0.05. A simple control reached −0.02 to +0.26. |
| Which of two genes rises under one corticosteroid? | 4 blood donors, 12 markers | 52.1% for a short free generation and 82.9% for the targeted score adjusted for vehicle at six hours. A rule from the known mechanism reaches 96.4%. Six markers were selected for a known steroid response. |
| Which of two compounds produces a larger mean change in six inflammatory RNAs? | 138 compounds, 3 CD4 donors | The full-text readout ordered 49.5% of pairs correctly. Random ordering gives 50%. |
| Which of two genes changes more after 12 weeks of secukinumab? | 7 paired joint biopsies, scored on the group mean | 53.7% for the targeted score given an empirical skin reference, 60.3% for directly reading the two input lists and 71.2% for the numerical response in the 12-person source skin cohort. |

### Try the worked example

The public sample identifier P226 belongs to the [GSE171952 osteoarthritis culture study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171952). The starting and reference lists in its two prompts are identical. In [the paired table](data/joint_culture.csv), filter to P226 and IL6. Measured A minus F is +0.5872 in normalized natural-log units. The archived model score difference is −10.1878 in log-probability units. The units are different. The sign and rank comparisons are the relevant checks.

### Recalculate

From the repository root, using Python 3.11 or later:

```sh
python verify.py
```

This standard-library script checks the reported culture, blood and biopsy comparisons from the recorded measurements and scores. It rebuilds the three sealed ranking files and checks their SHA-256 digests, then recalculates the sealed-screen results, the corticosteroid settings and the IL-17A free generation. It also recovers the P226 result from the two model output files.

```sh
python -m pip install numpy
python refit_op3.py
```

This refits the six-marker regression from all 414 signed gene lists, excluding both the donor and the compound group evaluated. Each of the 18 splits is compared against the archived predictions. Recalculation accepts small floating-point differences between BLAS implementations.

The optional [forward-pass script](example/replay_prompts.py) expects locally available CellGemma weights at revision `6212145e0131d3744171739ea5232afc6aaa7c76`, a suitable CUDA device, PyTorch, Transformers and Accelerate. The study used BF16 and disabled custom kernels. Exact outputs may vary with hardware, batch shape and library versions. The release checks recalculate results from archived scores. The optional single-example forward pass was supplied for an independent inference check.

```sh
python example/replay_prompts.py /path/to/local/checkpoint
```

### Data dictionary

| File | Contents and units |
|---|---|
| [joint_culture.csv](data/joint_culture.csv) | 672 rows, 12 donors × 56 genes. HAC means articular chondrocytes and SF means synovial fibroblasts. Observations are differences of log1p counts normalized to 10,000 coding-gene counts per sample. Score units are conditional log-probability differences. |
| [op3_predictions.csv](data/op3_predictions.csv) | 2,484 rows, 138 compounds × 3 donors × 6 genes. Includes fixed compound split, measured change and four held-out predictions. RNA changes use log2(1 + normalized abundance), scaled to a library size of 1,543 within the measured overlap. DMSO controls are matched by donor, plate and row. |
| [OP3 generations](data/op3_generations.csv.gz) and [gene vocabulary](data/op3_vocabulary.txt) | Signed free-text outputs capped at 512 tokens, with token lengths and whether each output finished. The regression uses the documented vocabulary and treats positive and negative lists separately. |
| [sealed_gene_screen.csv](data/sealed_gene_screen.csv) | 24 gene activations. Sealed model score (lower means a stronger preference for a fall in TNF), baseline co-expression with TNF, and measured guide enrichment in the TNF-high versus TNF-low fraction for each of two blood donors and their mean. |
| [sealed_compound_screens.csv](data/sealed_compound_screens.csv) | 138 compounds, of which 24 form the primary panel. Sealed model score (lower means a larger predicted fall), mechanism control (higher means higher priority), mean change of seven RNAs versus DMSO in OP3 with the number of donors evaluable, and the same seven-RNA change in D-SPIN for the primary panel. |
| [seals.json](data/seals.json) | SHA-256 digest of each sealed ranking file, the protocol digest, the model revision and the local time of sealing. Timestamps are local and have no third-party record. |
| [steroid_settings.csv](data/steroid_settings.csv) | 4 donors × 12 markers at six hours. Observed change, mechanism rule, other donors’ response and six readout settings that differ from the targeted score by one setting each. |
| [il17a_free_generation.csv](data/il17a_free_generation.csv) | 12 donors, IL-17A versus vehicle. Rank agreement on 24 markers for free generation decoded with the Parse decoder, the Parse reference alone, the targeted score and the other donors’ measurements, with token counts. Per-donor summaries; none of the generations ended naturally. |
| [steroid_predictions.csv](data/steroid_predictions.csv) | 4 donors × 12 markers × 2 time points. Observed change in log2(CPM + 0.5), compared with a short free-generation score, a vehicle-adjusted targeted score, a mechanism rule and the other donors’ response. |
| [clinical_group.csv](data/clinical_group.csv) | Scores with active treatment and without treatment, numerical reference shifts, input-list ranks and observed mean response by gene. Rank 1,001 indicates absence from the corresponding list. Repeated observed values across references refer to the same samples. |
| [clinical_followup.csv](data/clinical_followup.csv) | Paired expression change for each measured marker in 38 treated and 24 placebo skin participants and 7 treated joint participants. Skin means are placebo-adjusted at group level. Joint measurements have no placebo arm. Identifiers are study codes from the source records. |
| [decoder_transfers.csv](data/decoder_transfers.csv) | Summary-level results of six external calibration transfers and five comparators. Includes the number of training genes outside the marker panel, test gene count, mean absolute error in normalized log2 units and gene-pair concordance. |

### Primary sources

The [CellGemma technical report](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf) and [model card](https://huggingface.co/google/cellgemma-e4b) describe residual generation and the expression decoders. The sources for the measured RNA results are the [IL-17A/F cultures](https://pmc.ncbi.nlm.nih.gov/articles/PMC8153485/), [OP3 blood screen](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279945), [corticosteroid study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112101), [source skin cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171012), [placebo-controlled skin cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201827) and [synovial biopsies](https://pmc.ncbi.nlm.nih.gov/articles/PMC12587550/). The culture-to-culture calibrations used [GSE24767](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE24767) and [GSE171170](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171170).

### Further reading

Three other independent evaluations of CellGemma appeared in the same week. This study did not draw on them, and their results have not been verified here.

- [cellgemma-bench](https://github.com/ZhaojieC/cellgemma-bench), by Z. Chai and G. E. Karniadakis. A reader for the model's sampled gene lists and a small benchmark against directions reported in the literature.
- [cellgemma-audit](https://github.com/longswordinhand/cellgemma-audit), by Guo. A pre-registered audit of pathway predictions for drug and cell pairs inside and outside the fine-tuning data.
- [CellGemma-StressTest](https://github.com/LEEGIYEONG/CellGemma-StressTest), by LEEGIYEONG. A toolkit and pilot comparing predictions with a mean-shift baseline.

### Build the PDF

```sh
python -m pip install matplotlib pymupdf
python paper/build.py
```

The figure is drawn from the individual donors’ measurements and archived scores. This package provides derived measurements, readouts and statistical replay. Primary assay data and model weights are distributed at the source links above.
