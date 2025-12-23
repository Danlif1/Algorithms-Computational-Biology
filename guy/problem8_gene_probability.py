"""
Problem 8 - Probability of Being in a Gene

For each position, compute P(position is in a gene | X, HMM).

This is simply: P(gene) = 1 - P(S1) = Σ P(S_i = s | X) for s in {2,3,4,5,6,7,8}

Gene states: S2, S3 (start codon), S4, S5, S6, S7 (internal), S8 (stop codon)
Intergenic: S1

Usage:
    python problem8_gene_probability.py [sequence]
"""

import math
import sys

# HMM Parameters (same as Problem 6)
NUM_STATES = 8
STATES = list(range(1, NUM_STATES + 1))
GENE_STATES = [2, 3, 4, 5, 6, 7, 8]  # All states except S1

p1 = 0.04
p2 = 0.40
p3 = 0.125 

transition = {
    1: {1: 1 - p1, 2: p1},
    2: {3: 1.0},
    3: {4: p2, 5: 1 - p2},
    4: {6: 1 - p3, 8: p3},
    5: {7: 1.0},
    6: {4: p2, 5: 1 - p2},
    7: {4: p2, 5: 1 - p2},
    8: {1: 1.0}
}

emission = {
    1: {'A': 0.25, 'C': 0.25, 'G': 0.25, 'T': 0.25},
    2: {'A': 0.0,  'C': 0.0,  'G': 1.0,  'T': 0.0},
    3: {'A': 0.0,  'C': 1.0,  'G': 0.0,  'T': 0.0},
    4: {'A': 1.0,  'C': 0.0,  'G': 0.0,  'T': 0.0},
    5: {'A': 0.0,  'C': 1/6,  'G': 1/6,  'T': 2/3},
    6: {'A': 0.5,  'C': 0.0,  'G': 0.0,  'T': 0.5},
    7: {'A': 1/3,  'C': 1/6,  'G': 1/6,  'T': 1/3},
    8: {'A': 0.0,  'C': 0.5,  'G': 0.5,  'T': 0.0}
}

initial = {state: (1.0 if state == 1 else 0.0) for state in STATES}

NEG_INF = float('-inf')


def log_safe(x: int | float) -> float:
    """Return log(x), or -inf if x is 0."""
    return math.log(x) if x > 0 else NEG_INF


def log_sum_exp(log_values: list[float]) -> float:
    """
    Compute log(Σ exp(a_i)) using the log-sum-exp trick.

    From lecture: shift by max to avoid underflow.
    log(Σ exp(a_i)) = a_max + log(Σ exp(a_i - a_max))
    """
    # Filter out -inf values
    valid = [value for value in log_values if value != NEG_INF]
    if not valid:
        return NEG_INF

    a_max = max(valid)
    # sum of exp(a_i - a_max)
    total = sum(math.exp(a - a_max) for a in valid)

    return a_max + math.log(total)

def forward(sequence: str) -> list[list[float]]:
    """
    Forward algorithm with log probabilities.

    forward_matrix[i][state] = log P(X_1...X_i, S_i = state | HMM)

    Returns forward_matrix (n x NUM_STATES+1, using 1-indexing for states)
    """
    sequence_length = len(sequence)
    forward_matrix = [[NEG_INF] * (NUM_STATES + 1) for _ in range(sequence_length)]

    # Initialization (i = 0)
    x_0 = sequence[0]
    for state in STATES:
        forward_matrix[0][state] = log_safe(initial[state]) + log_safe(emission[state][x_0])

    # Recursion (i = 1 to n-1)
    for i in range(1, sequence_length):
        x_i = sequence[i]

        for next_state in STATES:
            # Collect all terms: f[i-1,state] + log(t(state→next_state))
            terms = []
            for state in STATES:
                if state in transition and next_state in transition[state]:
                    term = forward_matrix[i-1][state] + log_safe(transition[state][next_state])
                    terms.append(term)

            if terms:
                forward_matrix[i][next_state] = log_sum_exp(terms) + log_safe(emission[next_state][x_i])

    return forward_matrix

def backward(sequence: str) -> list[list[float]]:
    """
    Backward algorithm with log probabilities.

    backward_matrix[i][state] = log P(X_{i+1}...X_n | S_i = state, HMM)

    Returns backward_matrix (n x NUM_STATES+1)
    """
    sequence_length = len(sequence)
    backward_matrix = [[NEG_INF] * (NUM_STATES + 1) for _ in range(sequence_length)]

    # Initialization (i = n-1): b[n, state] = log(1) = 0
    for state in STATES:
        backward_matrix[sequence_length-1][state] = 0.0

    # Recursion (i = n-2 down to 0)
    for i in range(sequence_length - 2, -1, -1):
        x_next = sequence[i + 1]

        for state in STATES:
            # Collect all terms: b[i+1, next_state] + log(t(state→next_state)) + log(e(next_state→X_{i+1}))
            terms = []
            for next_state in STATES:
                if state in transition and next_state in transition[state]:
                    term = backward_matrix[i+1][next_state] + log_safe(transition[state][next_state]) + log_safe(emission[next_state][x_next])
                    terms.append(term)

            if terms:
                backward_matrix[i][state] = log_sum_exp(terms)

    return backward_matrix

def compute_gene_probabilities(sequence: str) -> tuple[list[float], float]:
    """
    Compute P(position i is in a gene | X, HMM) for each position.

    P(gene at i) = Σ P(S_i = s | X) for s in gene states
                 = 1 - P(S_i = 1 | X)
    """
    forward_matrix = forward(sequence)
    backward_matrix = backward(sequence)

    sequence_length = len(sequence)
    log_likelihood = log_sum_exp([forward_matrix[sequence_length-1][j] + backward_matrix[sequence_length-1][j] for j in STATES])

    gene_probs = []
    for i in range(sequence_length):
        # P(S_i = s | X) = exp(f[i,s] + b[i,s] - log_likelihood)
        prob_gene = 0.0
        for state in GENE_STATES:
            log_post = forward_matrix[i][state] + backward_matrix[i][state] - log_likelihood
            if log_post != NEG_INF:
                prob_gene += math.exp(log_post)
        gene_probs.append(prob_gene)

    return gene_probs, log_likelihood


def main():
    if len(sys.argv) > 1:
        sequence = sys.argv[1].upper()
    else:
        sequence = "CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA"

    print("Problem 8: Probability of Being in a Gene")
    print("=" * 70)
    print(f"Sequence: {sequence}")
    print(f"Length: {len(sequence)}")
    print()

    gene_probs, log_likelihood = compute_gene_probabilities(sequence)

    print(f"Log-likelihood: {log_likelihood:.6f}")
    print()

    # Find regions with highest and lowest gene probability
    max_prob = max(gene_probs)
    min_prob = min(gene_probs)
    max_pos = gene_probs.index(max_prob)
    min_pos = gene_probs.index(min_prob)

    print(f"Highest P(gene): {max_prob:.4f} at position {max_pos}")
    print(f"Lowest P(gene):  {min_prob:.4f} at position {min_pos}")
    print()

    # Visual representation
    print("Gene probability for each position:")
    print("-" * 70)
    print(sequence)

    # Create visual bar using characters
    bar = ""
    for prob in gene_probs:
        if prob < 0.1:
            bar += "."
        elif prob < 0.2:
            bar += "o"
        elif prob < 0.3:
            bar += "O"
        elif prob < 0.4:
            bar += "#"
        else:
            bar += "@"
    print(bar)
    print("Legend: . (<10%)  o (10-20%)  O (20-30%)  # (30-40%)  @ (>40%)")
    print()

    # Detailed table
    print("Position-by-position probabilities:")
    print("-" * 70)
    print(f"{'Pos':>3} {'Base':>4} {'P(gene)':>8} {'P(intergenic)':>13}  Visual")
    print("-" * 70)

    for i, (base, prob_gene) in enumerate(zip(sequence, gene_probs)):
        p_inter = 1 - prob_gene
        visual = "*" * int(prob_gene * 20)  # up to 20 stars
        print(f"{i:3d} {base:>4} {prob_gene:>8.4f} {p_inter:>13.4f}  {visual}")

    # Summary by region
    print()
    print("=" * 70)
    print("Summary: Regions by gene probability")
    print("=" * 70)

    # Find contiguous regions
    threshold = 0.1
    in_region = False
    regions = []

    for i, prob in enumerate(gene_probs):
        if prob >= threshold and not in_region:
            start = i
            in_region = True
        elif prob < threshold and in_region:
            regions.append((start, i - 1, max(gene_probs[start:i])))
            in_region = False

    if in_region:
        regions.append((start, len(gene_probs) - 1, max(gene_probs[start:])))

    if regions:
        print(f"Regions with P(gene) >= {threshold}:")
        for start, end, max_p in regions:
            print(f"  Positions {start}-{end}: max P(gene) = {max_p:.4f}")
            print(f"    Sequence: {sequence[start:end+1]}")
    else:
        print(f"No regions with P(gene) >= {threshold}")


if __name__ == "__main__":
    main()
