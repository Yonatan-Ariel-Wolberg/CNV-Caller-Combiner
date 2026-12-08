# Analytical Validity & Performance Metrics Evaluation Report

**Run Identifier:** {{RUN_NAME}}  
**Evaluation Regime:** {{EVAL_REGIME}}  
**Target Probe Design:** {{TARGET_BED}} ({{TARGET_PROBES_COUNT}} probes)  
**Gold-Standard Benchmark:** {{TRUTHSET_NAME}} ({{TRUTHSET_VARIANTS_COUNT}} variants, {{TRUTHSET_PROBES_COUNT}} positive probes)  
**Evaluation Engine:** Target-Aware Probe-Level Contingency Mapping ([`evaluate_caller_performance.py`](../bin/evaluate_caller_performance.py))  
**Size Stratification Architecture:** 1) Small CNVs (<10 kb), 2) Mid-Size CNVs (10–100 kb), 3) Large CNVs (>=100 kb), 4) Total CNVs (All Sizes)  
**Generation Timestamp:** {{TIMESTAMP}}  

---

## Executive Analytical Validity Summary

> [!IMPORTANT]
> **Domain Partitioning Standard:** In accordance with clinical validation guidelines, performance metric evaluations against orthogonal gold-standard benchmarks (array-CGH) strictly apply to **Analytical Validity (Pipeline Stages 3–8 & 12; Evaluation Checkpoints 1–7)**. Clinical Utility stages (**Pipeline Stages 13–15; Evaluation Checkpoints 8–10**) intentionally remove common benign variants and are tracked separately via diagnostic attrition funnels. All performance metrics (Recall, Precision, Specificity, FPR, FNR, $F_2$, MCC) are reported on a unified decimal scale of 0 to 1.

* **Top-Performing Single Caller (Total CNV $F_2$):** **{{TOP_CALLER_NAME}}** achieved the highest raw discovery potential with total $F_2 = \mathbf{{{TOP_CALLER_F2}}}$, Recall of **{{TOP_CALLER_SENSITIVITY}}**, Precision of **{{TOP_CALLER_PRECISION}}**, Specificity of **{{TOP_CALLER_SPECIFICITY}}**, FPR of **{{TOP_CALLER_FPR}}**, and FNR of **{{TOP_CALLER_FNR}}**.
* **Size-Dependent Algorithmic Specialization (Scale 0 to 1):**
  * **Small CNVs (<10 kb):** Highest focal sensitivity was delivered by **{{TOP_SMALL_CALLER}}** (Recall: **{{TOP_SMALL_SENSITIVITY}}**, Precision: **{{TOP_SMALL_PRECISION}}**, $F_2$: **{{TOP_SMALL_F2}}**, FPR: **{{TOP_SMALL_FPR}}**, FNR: **{{TOP_SMALL_FNR}}**), confirming depth-ratio beta-binomial/HMM specialization on 1–3 exon events.
  * **Mid-Size CNVs (10–100 kb):** Highest intermediate resolution was delivered by **{{TOP_MID_CALLER}}** (Recall: **{{TOP_MID_SENSITIVITY}}**, Precision: **{{TOP_MID_PRECISION}}**, $F_2$: **{{TOP_MID_F2}}**, FPR: **{{TOP_MID_FPR}}**, FNR: **{{TOP_MID_FNR}}**).
  * **Large CNVs (>=100 kb):** Multigenic and chromosomal events were captured by **{{TOP_LARGE_CALLER}}** (Recall: **{{TOP_LARGE_SENSITIVITY}}**, Precision: **{{TOP_LARGE_PRECISION}}**, $F_2$: **{{TOP_LARGE_F2}}**, FPR: **{{TOP_LARGE_FPR}}**, FNR: **{{TOP_LARGE_FNR}}**).
* **Consensus Noise Suppression:** Enforcing multi-caller concordance ($k \ge 2$) reduced single-caller technical false-positive probes from **{{STAGE_1_FP_PROBES}}** down to **{{STAGE_4_FP_PROBES}}** (a **{{CONSENSUS_FP_REDUCTION}}%** reduction in false-positive probe volume) while preserving truth recovery.
* **In Silico Prioritization Efficiency (CatBoost, Pipeline Stage 12 / Checkpoint 7):** CatBoost Gradient Boosted Decision Trees trained under 5-fold `GroupKFold` patient isolation reached an analytical MCC of **{{CATBOOST_MCC}}** and an $F_2$ score of **{{CATBOOST_F2}}**.

---

## 1. Pipeline Stage 3 (Checkpoint 1): Raw Discovery Performance Stratified by Size

> [!NOTE]
> Pipeline Stage 3 (Evaluation Checkpoint 1) evaluates raw, unconstrained variant discovery from each caller prior to quality filtering, alongside the Illumina DRAGEN Germline Enrichment v4.4.6 un-gated baseline.

### 1.1 Small CNVs (< 10 kb, Focal Exonic Alterations)
{{TABLE_1_1_STAGE_1_SMALL_CALLERS}}

### 1.2 Mid-Size CNVs (10 kb – 100 kb, Intermediate Multi-Exonic Alterations)
{{TABLE_1_2_STAGE_1_MID_CALLERS}}

### 1.3 Large CNVs (>= 100 kb, Contiguous Gene & Chromosomal Alterations)
{{TABLE_1_3_STAGE_1_LARGE_CALLERS}}

### 1.4 Total CNVs (All Sizes Combined)
{{TABLE_1_4_STAGE_1_TOTAL_CALLERS}}

---

## 2. Pipeline Stage 4 (Checkpoint 2): Quality Score Filtered Performance Stratified by Size

> [!NOTE]
> Pipeline Stage 4 (Evaluation Checkpoint 2) applies caller-native quality score thresholds (e.g., Phred-scaled score gating, Bayes Factor $>10$, log2-ratio gating) to suppress low-confidence artifacts.

### 2.1 Small CNVs (< 10 kb, Focal Exonic Alterations)
{{TABLE_2_1_STAGE_2_SMALL_CALLERS}}

### 2.2 Mid-Size CNVs (10 kb – 100 kb, Intermediate Multi-Exonic Alterations)
{{TABLE_2_2_STAGE_2_MID_CALLERS}}

### 2.3 Large CNVs (>= 100 kb, Contiguous Gene & Chromosomal Alterations)
{{TABLE_2_3_STAGE_2_LARGE_CALLERS}}

### 2.4 Total CNVs (All Sizes Combined)
{{TABLE_2_4_STAGE_2_TOTAL_CALLERS}}

---

## 3. Pipeline Stage 5 (Checkpoint 3): Quality Score Normalised Performance Stratified by Size

> [!NOTE]
> Pipeline Stage 5 (Evaluation Checkpoint 3) applies Lander-Waterman Probe-Length Harmonisation:
> $$\Phi(N_{\text{probes}}, L) = \sqrt{N_{\text{probes}}} \cdot \text{clip}\left(\sqrt{\frac{L / N_{\text{probes}}}{L_{\text{ref}}}}, 0.5, 2.0\right)$$
> evaluating probe-adjusted calibrated quality scores across all six callers.

### 3.1 Small CNVs (< 10 kb, Focal Exonic Alterations)
{{TABLE_3_1_STAGE_3_SMALL_CALLERS}}

### 3.2 Mid-Size CNVs (10 kb – 100 kb, Intermediate Multi-Exonic Alterations)
{{TABLE_3_2_STAGE_3_MID_CALLERS}}

### 3.3 Large CNVs (>= 100 kb, Contiguous Gene & Chromosomal Alterations)
{{TABLE_3_3_STAGE_3_LARGE_CALLERS}}

### 3.4 Total CNVs (All Sizes Combined)
{{TABLE_3_4_STAGE_3_TOTAL_CALLERS}}

---

## 4. Analytical Progression Across Pipeline Stages 3–15 (Checkpoints 1–10) Stratified by Size

### 4.1 Small CNVs (< 10 kb) Progression
{{TABLE_4_1_SMALL_STAGE_PROGRESSION}}

### 4.2 Mid-Size CNVs (10 kb – 100 kb) Progression
{{TABLE_4_2_MID_STAGE_PROGRESSION}}

### 4.3 Large CNVs (>= 100 kb) Progression
{{TABLE_4_3_LARGE_STAGE_PROGRESSION}}

### 4.4 Total CNVs (All Sizes Combined) Progression
{{TABLE_4_4_TOTAL_STAGE_PROGRESSION}}

---

## 5. Multi-Caller Support Concordance & Parametric Threshold Sweep ($k = 1 \dots 6$) Stratified by Size

> [!NOTE]
> Evaluates the mathematical impact of caller support threshold $k \in \{1, 2, 3, 4, 5, 6\}$ across the ensemble $\mathcal{C} = \{\text{CANOES}, \text{CLAMMS}, \text{CNVkit}, \text{ExomeDepth}, \text{GATK-gCNV}, \text{XHMM}\}$.
> A probe is called if $\sum_{c \in \mathcal{C}} I_c \ge k$.

### 5.1 Small CNVs (< 10 kb)
{{TABLE_5_1_CONCORDANCE_SMALL}}

### 5.2 Mid-Size CNVs (10 kb – 100 kb)
{{TABLE_5_2_CONCORDANCE_MID}}

### 5.3 Large CNVs (>= 100 kb)
{{TABLE_5_3_CONCORDANCE_LARGE}}

### 5.4 Total CNVs (All Sizes Combined)
{{TABLE_5_4_CONCORDANCE_TOTAL}}

* **Page's Monotonic Trend Test:** $L = \mathbf{{{PAGE_L_STAT}}}$, $p = \mathbf{{{PAGE_L_PVAL}}}$ (confirms significant monotonic increase in analytical precision as caller support increases from $k=1$ to $k=6$).

---

## 6. Combinatorial Category 1: Intersections ($k=1, 2, 3, 4, 5, 6$) Stratified by Size

> [!NOTE]
> Evaluates caller intersection and consensus combinations where calls are retained if supported by at least $k$ callers among the $M$ callers in the evaluated combination ($k \le M$):
> - **$k=1$ (Single Callers):** Single callers ($M=1$, 6 combinations)
> - **$k=2$ (Dual Agreement):** 2 to 6 callers where calls are supported by $\ge 2$ callers ($M=2$: 15 pairs, $M=3$: 20 triplets, $M=4$: 15 quads, $M=5$: 6 quints, $M=6$: 1 ensemble; 57 combinations)
> - **$k=3$ (Triple Agreement):** 3 to 6 callers where calls are supported by $\ge 3$ callers ($M=3$: 20 triplets, $M=4$: 15 quads, $M=5$: 6 quints, $M=6$: 1 ensemble; 42 combinations)
> - **$k=4$ (Quadruple Agreement):** 4 to 6 callers where calls are supported by $\ge 4$ callers ($M=4$: 15 quads, $M=5$: 6 quints, $M=6$: 1 ensemble; 22 combinations)
> - **$k=5$ (Quintuple Agreement):** 5 to 6 callers where calls are supported by $\ge 5$ callers ($M=5$: 6 quints, $M=6$: 1 ensemble; 7 combinations)
> - **$k=6$ (Full Unanimity):** 6 callers where calls are supported unanimously by all 6 callers ($M=6$: 1 combination)
> Total: 135 distinct intersection/consensus evaluations across each size stratum.

### 6.1 Small CNVs (< 10 kb, Focal Exonic Alterations) - Intersections
{{TABLE_6_1_INTERSECTIONS_SMALL}}

### 6.2 Mid-Size CNVs (10 kb – 100 kb, Intermediate Multi-Exonic Alterations) - Intersections
{{TABLE_6_2_INTERSECTIONS_MID}}

### 6.3 Large CNVs (>= 100 kb, Contiguous Gene & Chromosomal Alterations) - Intersections
{{TABLE_6_3_INTERSECTIONS_LARGE}}

### 6.4 Total CNVs (All Sizes Combined) - Intersections
{{TABLE_6_4_INTERSECTIONS_TOTAL}}

---

## 7. Combinatorial Category 2: Unions ($k \ge 1$) Stratified by Size

> [!NOTE]
> Evaluates all $2^6 - 1 = 63$ non-empty subsets under raw union ($k \ge 1$, retaining all calls across all callers in the subset, ensuring $\text{Recall}_{\text{union}} \ge \max_{c \in S} \text{Recall}_c$) alongside Illumina DRAGEN Germline Enrichment v4.4.6 standalone and the DRAGEN + Exome Consensus ($k \ge 2$) hybrid.

### 7.1 Small CNVs (< 10 kb, Focal Exonic Alterations) - Unions
{{TABLE_7_1_UNIONS_SMALL}}

### 7.2 Mid-Size CNVs (10 kb – 100 kb, Intermediate Multi-Exonic Alterations) - Unions
{{TABLE_7_2_UNIONS_MID}}

### 7.3 Large CNVs (>= 100 kb, Contiguous Gene & Chromosomal Alterations) - Unions
{{TABLE_7_3_UNIONS_LARGE}}

### 7.4 Total CNVs (All Sizes Combined) - Unions
{{TABLE_7_4_UNIONS_TOTAL}}

---

## 8. Pairwise Caller Discordance & Omnibus Testing

* **Omnibus Detection Rate (Cochran's $Q$):** $Q = \mathbf{{{COCHRAN_Q_STAT}}}$, $p = \mathbf{{{COCHRAN_Q_PVAL}}}$ (statistically significant inter-caller discordance).
* **McNemar Pairwise Tests (Certified Benchmark Truthset, $N = 43$):**

{{TABLE_8_MCNEMAR_PAIRWISE}}

---

## 9. Non-Parametric Bootstrap Resampling (1,000 Iterations, 95% Confidence Intervals)

| Metric | Empirical Mean | Lower Bound (95% CI) | Upper Bound (95% CI) | Standard Error (SE) |
| :--- | :---: | :---: | :---: | :---: |
| **Sensitivity (Recall)** | {{BOOT_SENS_MEAN}} | {{BOOT_SENS_LOWER}} | {{BOOT_SENS_UPPER}} | {{BOOT_SENS_SE}} |
| **Precision (PPV)** | {{BOOT_PREC_MEAN}} | {{BOOT_PREC_LOWER}} | {{BOOT_PREC_UPPER}} | {{BOOT_PREC_SE}} |
| **Specificity (TNR)** | {{BOOT_SPEC_MEAN}} | {{BOOT_SPEC_LOWER}} | {{BOOT_SPEC_UPPER}} | {{BOOT_SPEC_SE}} |
| **$F_2$ Score ($\beta = 2$)** | {{BOOT_F2_MEAN}} | {{BOOT_F2_LOWER}} | {{BOOT_F2_UPPER}} | {{BOOT_F2_SE}} |
| **Matthews Correlation (MCC)** | {{BOOT_MCC_MEAN}} | {{BOOT_MCC_LOWER}} | {{BOOT_MCC_UPPER}} | {{BOOT_MCC_SE}} |

---
*Generated by the CNV-Caller-Combiner Performance Metric Evaluation Engine.*
