# Machine-learning classifier (course practice)

This page gives the details behind the machine-learning section of the
[README](../README.md). It is a learning exercise for the concepts in a
bioinformatics course: supervised vs unsupervised learning, cross-validation,
overfitting, regularization, permutation testing, and
sensitivity/specificity. With 11 samples the point is a correct evaluation,
not a high accuracy number.

Script: [`ML_drought_classifier.R`](../scripts/ML_drought_classifier.R).
Outputs start with `ML_` in [`results`](../results).

**Question.** Can drought vs watered be predicted from root gene expression,
and how much of that survives an honest evaluation? Drought is the positive
class (6 samples), watered the negative class (5). Genotype is treated as a
nuisance factor.

## Leakage rules

- **Done once on all 11 samples, because they never use the labels:** the
  low-count filter (total reads ≥ 10, as in the DESeq2 scripts), DESeq2 VST
  with design `~ 1` and `blind = TRUE`, and the choice of the 500 most
  variable genes for PCA. VST still uses the expression values of samples that
  later serve as test samples, but not their labels.
- **Repeated inside every cross-validation fold, on the training samples
  only:** choosing the top 50 genes by Welch t statistic, fitting the model,
  and tuning hyperparameters. The number of genes (50) was fixed in advance.
- **Tuning by an inner leave-one-out CV** on the 10 training samples: the
  glmnet λ (`lambda.min` of the binomial deviance) and the number of PLS-DA
  components (1–3, lowest PRESS). Genes are selected once per outer fold,
  not again inside the inner folds, so the inner estimate is slightly
  optimistic; the outer test sample is never touched.
- **Permutation tests rerun the whole pipeline** for every relabelling.

## Unsupervised baseline

PCA of the 500 most variable genes separates the samples without seeing any
label: PC1 (68.0% of the variance) is condition (R² = 0.97) and PC2 (16.2%) is
genotype (R² = 0.88). Drought is the largest source of variation in this
dataset, so a supervised classifier is expected to do well
([`ML_PCA.png`](../results/ML_PCA.png)).

## Results: nested leave-one-out CV

| Model | Accuracy | Sensitivity | Specificity | AUC | Permutation p, stratified (accuracy / AUC) | Permutation p, unrestricted (accuracy / AUC) |
|---|---:|---:|---:|---:|---:|---:|
| Lasso (L1, α = 1) | 1 | 1 | 1 | 1 | 0.005 / 0.015 | 0.022 / 0.033 |
| Elastic net (α = 0.5) | 1 | 1 | 1 | 1 | 0.005 / 0.005 | 0.004 / 0.004 |
| PLS-DA (1–3 components) | 1 | 1 | 1 | 1 | 0.005 / 0.005 | 0.004 / 0.009 |
| Random forest (1,000 trees, default `mtry`) | 1 | 1 | 1 | 1 | 0.005 / 0.005 | 0.004 / 0.007 |

All 11 left-out samples were predicted correctly by every model, and the ROC
curves are a single right angle ([`ML_ROC.png`](../results/ML_ROC.png)). With
11 samples the ROC has at most 11 steps, and with every model at the ceiling
this dataset cannot rank the models. The samples closest to the boundary were
the same across models (*WT_Drought_Rep1*, *WT_Watered_Rep3*), which points to
the data rather than to one model.

- **Regularization did not really get tuned.** The training data are perfectly
  separable, so the inner-CV deviance keeps falling as λ shrinks and
  `lambda.min` sat at the end of glmnet's λ path in every fold
  ([`ML_lasso_inner_CV_curve.png`](../results/ML_lasso_inner_CV_curve.png)). Here
  the penalty mainly keeps the coefficients finite and, for the lasso, makes
  the model sparse (3–7 genes per fold); elastic net kept all 50 genes.
- **PLS-DA picked 1 component in 8 of 11 folds** and 3 in the others, all of
  which left out a watered sample. The inner PRESS values were close, so the
  choice is noisy rather than meaningful.

**Permutation tests.** Every distinct relabelling was enumerated instead of
sampled: 199 relabellings that keep the drought count within each genotype
(stratified; C(6,3) × C(5,3) = 200 minus the real one) and 461 without that
restriction (C(11,6) = 462 minus the real one). p = (r + 1)/(N + 1), where r
counts relabellings scoring at least as well as the real labels. The
stratified test is the main result because it does not let shuffled labels
borrow the genotype signal; p = 1/200 = 0.005 is the smallest value it can
give. In the unrestricted test the one relabelling that equals the genotype
split was learned perfectly by every model, and the lasso also reached 11/11
on 8 other relabellings with no clear structure, a sign of its high variance
([`ML_permutation_null.png`](../results/ML_permutation_null.png)). The null
distributions sit below chance (mean accuracy 0.36–0.45), because leaving one
sample out shifts the training class balance against it. Their right tails
come from relabellings that are close to the real labels, close to their
inverse, or close to the genotype split
([`ML_permutation_agreement.png`](../results/ML_permutation_agreement.png)).

## Leaky vs correct gene selection

The same lasso pipeline was run twice: once choosing the 50 genes inside each
fold (correct), once choosing them on all 11 samples before the CV loop
(leaky).

| Labels | Correct pipeline accuracy | Leaky pipeline accuracy |
|---|---:|---:|
| Real labels | 1.00 | 1.00 |
| 50 shuffled label sets, mean | 0.42 | 0.74 |
| 50 shuffled label sets, median | 0.36 | 0.82 |

On the real labels the signal is so strong that leakage changes nothing. On
shuffled labels, where there is nothing to learn, the leaky pipeline still
reaches a median of 9/11 correct and sometimes 11/11, because the genes were
picked to fit the test samples' random labels too
([`ML_leakage_demo.png`](../results/ML_leakage_demo.png)). This is the selection
bias described by Ambroise and McLachlan (2002), also called circular
analysis or double dipping (Kriegeskorte et al., 2009).

PLS-DA shows the same overfitting gap in R² (fit to the training data) vs Q²
(LOOCV predictions). With real labels R² = 0.99 and Q² = 0.93 for one
component. With shuffled labels R² is still 0.96, but Q² = −1.57: a high R²
alone means nothing when genes far outnumber samples
([`ML_PLSDA_R2_Q2.png`](../results/ML_PLSDA_R2_Q2.png); see Westerhuis et al.,
2008).

## Cross-genotype test

Training on one genotype and testing on the other is closer to an external
test set than LOOCV. BRL3 has only two watered samples, so an inner LOOCV is
impossible when training on BRL3; for that direction λ was fixed at the end of
the λ path and PLS-DA at 1 component, the values the 11-sample nested CV had
chosen.

| Model | WT → BRL3: accuracy / AUC | BRL3 → WT: accuracy / AUC |
|---|---:|---:|
| Lasso | 0.80 / 0.83 | 0.67 / 0.89 |
| Elastic net | 1.00 / 1.00 | 1.00 / 1.00 |
| PLS-DA | 1.00 / 1.00 | 1.00 / 1.00 |
| Random forest | 1.00 / 1.00 | 0.83 / 1.00 |

The drought signature learned in one genotype transfers to the other for the
models that spread weight over many genes. Random forest ranked all WT samples
correctly (AUC 1) but put *WT_Watered_Rep3* at 0.53, just over the 0.5
threshold: the genotype shift moved the scores, not the ranking. The lasso
failed in both directions. Training on BRL3, almost all of its weight went to
*AT1G63140*, a gene with 11 reads in total: 3 reads in each BRL3 drought
sample, 0 in the two BRL3 watered samples, and 0 in five of the six WT
samples. Meanwhile *AT1G16850*, which has thousands of reads and separates WT
drought from watered cleanly, got a coefficient of 0.004. Both genes separate
the five training samples perfectly, and the lasso keeps only one.

## Gene-selection stability

Across the 11 LOOCV folds the lasso made 61 selections from 25 different genes
([`ML_lasso_selection_frequency.tsv`](../results/ML_lasso_selection_frequency.tsv),
[`.png`](../results/ML_lasso_selection_frequency.png)). A small core was chosen
almost every time (*IAN2* and *AT1G60110* in 10 folds, *AtAVT3* in 9, *NUDT2*
in 7), while 18 genes were chosen only once. Neighbouring members of the *IAN*
cluster (*AT1G33840*, *IAN4*) appeared once each, which looks like correlated
genes swapping weight. 13 of the 25 genes are drought DEGs in both genotypes
in the DESeq2 tables (padj < 0.05, |log2FC| ≥ 1), against 4.5% of all genes.
That agreement is expected, because the genes were pre-filtered by t
statistic. *NUDT2* is the exception worth noting: it changes only ~1.9-fold
(not a DEG at |log2FC| ≥ 1) but very consistently, which is what a t
statistic rewards. None of the 25 genes has a significant genotype × drought
interaction.

Model weights show association with drought in these samples, not causation.
Correlated genes can share or swap weight, so an unselected gene is not
necessarily unimportant, and a selected gene is more likely a strong
downstream marker than a regulator.

## Side check: classifying genotype

Predicting WT vs BRL3 is trivially perfect (11/11), with or without *BRL3*
(*AT3G13380*) itself. *BRL3* has 34 times more reads in the overexpression
lines but was selected in only 1 of 11 folds. The lasso preferred *ATHB17*
(*AT2G01430*, about 80 times more reads in BRL3 lines, 11/11 folds) and
*AT2G06475*, which has 0 reads in every WT sample and 10 reads in total in
BRL3 (8/11 folds). Removing the obvious gene changed nothing, because other
shortcuts remain. Whether *ATHB17* is a downstream target of BRL3 signalling
or an effect of the transgene insertion cannot be told from these data. A
perfect classifier here only confirms how the lines were made.

## Sensitivity analysis: a stricter low-count filter

Two of the problems above came from genes with almost no reads, so I reran the
affected analyses with a stricter filter that still ignores the labels: ≥ 10
reads in at least 3 samples (20,749 instead of 23,253 genes). This was decided
before looking at the result and is reported next to the main filter, not
instead of it.

| Analysis | Total reads ≥ 10 | ≥ 10 reads in ≥ 3 samples |
|---|---|---|
| Lasso WT → BRL3, accuracy / AUC | 0.80 / 0.83 | 0.80 / 1.00 |
| Lasso BRL3 → WT, accuracy / AUC | 0.67 / 0.89 | 0.83 / 0.89 |
| Lasso LOOCV, distinct genes selected | 25 | 24 |
| Lasso LOOCV, most selected genes | *IAN2*, *AT1G60110* (10), *AtAVT3* (9), *NUDT2* (7) | *AT1G60110* (11), *AT1G50050*, *NUDT2* (10), *AtAVT3* (9) |

The low-count gene was the direct cause of the BRL3 → WT failure: with the
stricter filter all three WT drought samples were recognised. But the lasso
still made one error per direction, on a different sample, so sparsity plus
very few training samples remains the underlying problem; elastic net had no
errors even with the original filter. *IAN2* drops out under the stricter
filter because it has 0 reads in every drought sample and only 5–9 in each
watered sample, an example of a real on/off signal that a strict filter
removes. *AT1G60110* and *AtAVT3* are the only genes selected in at least 9
of 11 folds under both filters.

## Limitations

With 11 samples every metric moves in large steps (one sample is 9% of
accuracy, 17–20% of sensitivity or specificity), and all four models hit the
ceiling, so the dataset cannot compare models. The BRL3 watered group has only
two replicates, which made inner CV impossible for the BRL3 → WT direction and
leaves the cross-genotype results resting on 5–6 test samples. Hyperparameter
tuning was close to uninformative: λ always reached the end of its path and
the number of PLS-DA components flipped between folds. VST and the low-count
filter used all samples' expression values (not their labels), and genes were
selected once per outer fold rather than inside each inner fold. These results
are exploratory and come from one experiment; none of the model genes has been
validated independently.

## Plain-language summary

**Trustworthy:** drought changes root gene expression so strongly that it is
visible without any labels (PCA), and every model recognised drought in all
held-out samples, with permutation p = 0.005, the smallest this design allows.
Models that combine many genes also recognised drought in a genotype they had
never seen.

**Probably noise:** which exact genes the lasso picks. Its list changed with
the samples, with the preprocessing, and between genotypes, and twice it relied
on genes with only a handful of reads. The differences between the four models
are also not interpretable, because all of them scored 100%.

**With more samples** I would hold out a separate test set instead of relying
only on LOOCV, tune λ and the number of components over a real range rather
than at the boundary, use stability selection to find genes that are chosen
consistently, and test the candidate markers (*AT1G60110*, *AtAVT3*) by qPCR
in an independent experiment.

## References

Ambroise, C. & McLachlan, G. J.  
Selection bias in gene extraction on the basis of microarray gene-expression data.  
*Proceedings of the National Academy of Sciences* **99**, 6562–6566 (2002).  
[https://doi.org/10.1073/pnas.102102699](https://doi.org/10.1073/pnas.102102699)

Kriegeskorte, N., Simmons, W. K., Bellgowan, P. S. F. & Baker, C. I.  
Circular analysis in systems neuroscience: the dangers of double dipping.  
*Nature Neuroscience* **12**, 535–540 (2009).  
[https://doi.org/10.1038/nn.2303](https://doi.org/10.1038/nn.2303)

Westerhuis, J. A., Hoefsloot, H. C. J., Smit, S. *et al.*  
Assessment of PLSDA cross validation.  
*Metabolomics* **4**, 81–89 (2008).  
[https://doi.org/10.1007/s11306-007-0099-6](https://doi.org/10.1007/s11306-007-0099-6)
