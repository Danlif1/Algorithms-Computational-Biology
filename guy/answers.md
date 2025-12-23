# Homework 3 - Answers

## Problem 3: HMM Paths for Sequence Annotations

**Sequence:** `CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA`

### Valid Genes Found (5 total)

| Gene | Positions | Sequence | Stop Codon |
|------|-----------|----------|------------|
| 1 | [5-20] | GCTCAAGCGACGCTAG | AG |
| 2 | [11-20] | GCGACGCTAG | AG |
| 3 | [16-37] | GCTAGGATCGCATTGCTAGTAC | AC |
| 4 | [25-34] | GCATTGCTAG | AG |
| 5 | [30-37] | GCTAGTAC | AC |

**Why only 10 annotations?**

The key constraint is that stop codons (AC/AG) **always terminate** a gene when in-phase. A gene cannot "skip" an in-phase stop codon to reach a later one. This eliminates genes [5-34] and [11-34] because AG at positions 19-20 is in-phase with both starts and would force termination there.

### The 10 Annotations and Their HMM Paths

**Annotation 1:** No genes (all intergenic)
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111111111111111111111111111111111111111111111
```

**Annotation 2:** gene[5-20] (stop=AG, 8 codons)
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111123574657575757481111111111111111111111111
```

**Annotation 3:** gene[11-20] (stop=AG, 5 codons)
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111111111123575757481111111111111111111111111
```

**Annotation 4:** gene[16-37] (stop=AC, 11 codons)
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111111111111111235757465757575757574811111111
```

**Annotation 5:** gene[25-34] (stop=AG, 5 codons)
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111111111111111111111111234657574811111111111
```

**Annotation 6:** gene[30-37] (stop=AC, 4 codons)
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111111111111111111111111111112357574811111111
```

**Annotation 7:** genes [5-20] + [25-34]
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111123574657575757481111234657574811111111111
```

**Annotation 8:** genes [5-20] + [30-37]
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111123574657575757481111111112357574811111111
```

**Annotation 9:** genes [11-20] + [25-34]
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111111111123575757481111234657574811111111111
```

**Annotation 10:** genes [11-20] + [30-37]
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111111111123575757481111111112357574811111111
```

---

## Problem 4: Viterbi Algorithm

See `problem4_viterbi.py` for implementation.

**Algorithm:** Following lecture notation:
```
V[i,j] = max_l { V[i-1,l] + log(t(l→j)) } + log(e(j→X_i))
```

Uses log probabilities throughout to avoid numerical underflow.

---

## Problem 5: Viterbi Results

**Input:** `CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA`

**Most likely path:**
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111111111111111111111111111111111111111111111
```

**Log probability:** ln(P(X,S|HMM)) = **-65.606530**

**Interpretation:** The all-intergenic annotation (Annotation 1) is the most probable.

### Comparison of All 10 Paths

| Annotation | Description | Log P(X,S|HMM) |
|------------|-------------|----------------|
| 1 | All intergenic | **-65.6065** |
| 5 | Gene [25-34] | -66.0545 |
| 6 | Gene [30-37] | -66.4726 |
| 4 | Gene [16-37] | -67.9500 |
| 3 | Gene [11-20] | -69.0990 |
| 2 | Gene [5-20] | -69.0817 |
| 9 | Genes [11-20]+[25-34] | -69.5470 |
| 7 | Genes [5-20]+[25-34] | -69.5297 |
| 10 | Genes [11-20]+[30-37] | -69.9651 |
| 8 | Genes [5-20]+[30-37] | -69.9478 |

---

## Problem 6: Posterior Decoding

See `problem6_posterior.py` for implementation.

**Algorithm:** Forward-Backward with log-sum-exp trick:
```
Forward:  f[i,j] = log(Σ_l exp{f[i-1,l] + log(t(l→j))}) + log(e(j→X_i))
Backward: b[i,j] = log(Σ_l exp{b[i+1,l] + log(t(j→l)) + log(e(l→X_{i+1}))})
Posterior: P(S_i=j | X) = exp(f[i,j] + b[i,j] - log_likelihood)
```

---

## Problem 7: Posterior Decoding Results

**Input:** `CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA`

**Log-likelihood:** ln(P(X|HMM)) = **-64.827553**

**Most likely state at each position:**
```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
1111111111111111111111111111111111111111111111
```

**Result:** Same as Viterbi - all positions most likely intergenic (S1).

### Comparison with Viterbi (Problem 5)

| Aspect | Viterbi | Posterior Decoding |
|--------|---------|-------------------|
| Result | All S1 | All S1 |
| Log value | -65.61 (path prob) | -64.78 (likelihood) |
| Interpretation | Single best path | Most likely state per position |

**Key difference:** Posterior decoding reveals uncertainty that Viterbi hides:
- Positions 0-4, 38-45: P(S1) = 100% (definitely intergenic)
- Positions 30-34: P(S1) = 46% (substantial uncertainty!)

The posterior probabilities show that while S1 is most likely everywhere, positions 25-37 have significant probability of being in a gene.

---

## Problem 8: Probability of Being in a Gene

See `problem8_gene_probability.py` for implementation.

**Modification from Problem 6:**
```python
P(gene at position i) = Σ P(S_i = s | X) for s ∈ {S2, S3, S4, S5, S6, S7, S8}
                      = 1 - P(S_i = S1 | X)
```

### Results

**Highest P(gene):** 53.49% at positions 30-34
**Lowest P(gene):** 0.00% at positions 0-4 and 38-45

### Gene Probability by Position

```
CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA
.........................#####@@@@@OOO........

Legend: . (<10%)  o (10-20%)  O (20-30%)  # (30-40%)  @ (>40%)
```

| Region | Positions | P(gene) | Interpretation |
|--------|-----------|---------|----------------|
| Definitely intergenic | 0-4 | 0.0% | No chance of gene |
| Likely intergenic | 5-24 | 2-4.21% | Very unlikely gene |
| Possible gene | 25-29 | 33.92% | Corresponds to gene [25-34] |
| **Highest probability** | 30-34 | **53.49%** | Overlap of genes [25-34] and [30-37] |
| Moderate | 35-37 | 23.77% | End of gene [30-37] |
| Definitely intergenic | 38-45 | 0.0% | No chance of gene |

### Explanation

The region with highest gene probability (positions 25-37) corresponds exactly to the overlap of potential genes [25-34] and [30-37] identified in Problem 3. Even though the Viterbi algorithm chose the all-intergenic path, the posterior analysis reveals that there is approximately 50% probability that positions 30-34 are actually part of a gene.

This demonstrates the value of posterior decoding over Viterbi: it quantifies uncertainty rather than just giving a single best answer.
