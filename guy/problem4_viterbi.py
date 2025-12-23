"""
HMM States:
    S1 - intergenic base
    S2 - first base of start codon (emits G)
    S3 - second base of start codon (emits C)
    S4 - first base of codon that is 'A'
    S5 - first base of internal codon that is not 'A'
    S6 - second base of internal codon (when first was A)
    S7 - second base of internal codon (when first was not A)
    S8 - second base of stop codon (emits C or G)

Problem 4 - Viterbi Algorithm for HMM

Finds the most probable sequence of hidden states given an observed DNA sequence.
Uses log probabilities to avoid numerical underflow.

Based on lecture slides:
    V[i,j] = max_l { V[i-1,l] * t(s_l -> s_j) } * e(s_j -> X_i)

In log space:
    V[i,j] = max_l { V[i-1,l] + log(t(s_l -> s_j)) } + log(e(s_j -> X_i))

Usage:
    python problem4_viterbi.py [sequence]
"""

import math
import sys

# HMM Parameters
# ==============

NUM_STATES = 8
STATES = list(range(1, NUM_STATES + 1))  # 1, 2, ..., 8

# Transition parameters
p1 = 0.04        # 1/25, intergenic self-loop
p2 = 0.40        # probability of A in first codon position
p3 = 0.125       # probability of stop codon

# Transition matrix: t[i][j] = P(state j | state i)
# Only non-zero transitions are stored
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

# Emission matrix: e[state][base] = P(base | state)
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

# Initial state probabilities (first base is intergenic)
initial = {state: (1.0 if state == 1 else 0.0) for state in STATES}


def log_safe(x: int | float) -> float:
    """Return log(x), or -inf if x is 0."""
    return math.log(x) if x > 0 else float('-inf')


def viterbi(sequence: str) -> tuple[list[int], float]:
    """
    Viterbi algorithm following lecture notation.

    V[i][j] = log of max probability of path ending in state j at position i

    Returns:
        path: list of states (1-8)
        log_prob: log P(X, S | HMM) for the best path
    """
    sequence_length = len(sequence)

    # Initialize matrices
    viterbi_matrix = [[float('-inf')] * (NUM_STATES + 1) for _ in range(sequence_length)]
    backpointer = [[0] * (NUM_STATES + 1) for _ in range(sequence_length)]

    # Initialization (i = 0)
    # viterbi_matrix[0][j] = log(initial[state]) + log(e(state -> X_0))
    x_0 = sequence[0]
    for state in STATES:
        viterbi_matrix[0][state] = log_safe(initial[state]) + log_safe(emission[state][x_0])
        backpointer[0][state] = 0  # no previous state

    # Recursion (i = 1 to n-1)
    for i in range(1, sequence_length):
        x_i = sequence[i]

        for state in STATES:
            best_score = float('-inf')
            best_prev = 0

            # Find max over all previous states l
            for next_state in STATES:
                # Check if transition l -> state exists
                if next_state not in transition or state not in transition[next_state]:
                    continue

                score = viterbi_matrix[i-1][next_state] + log_safe(transition[next_state][state])
                if score > best_score:
                    best_score = score
                    best_prev = next_state

            # Add emission probability
            viterbi_matrix[i][state] = best_score + log_safe(emission[state][x_i])
            backpointer[i][state] = best_prev

    # Termination: find best final state
    best_final = max(STATES, key=lambda j: viterbi_matrix[sequence_length-1][j])
    log_prob = viterbi_matrix[sequence_length-1][best_final]

    # Backtrack to reconstruct path
    path = [0] * sequence_length
    path[sequence_length-1] = best_final
    for i in range(sequence_length-2, -1, -1):
        path[i] = backpointer[i+1][path[i+1]]

    return path, log_prob


def format_path(path: list[int]) -> str:
    """Convert path to string."""
    return ''.join(str(s) for s in path)


def compute_path_probability(sequence: str, path: list[int]) -> float:
    """
    Compute log P(X, S | HMM) for a given path.
    Useful for verifying Viterbi result.
    """
    sequence_length = len(sequence)
    log_prob = 0.0

    # Initial probability
    log_prob += log_safe(initial[path[0]])
    log_prob += log_safe(emission[path[0]][sequence[0]])

    # Rest of sequence
    for i in range(1, sequence_length):
        prev_state = path[i-1]
        curr_state = path[i]
        base = sequence[i]

        # Transition probability
        if prev_state in transition and curr_state in transition[prev_state]:
            log_prob += log_safe(transition[prev_state][curr_state])
        else:
            return float('-inf')  # impossible transition

        # Emission probability
        log_prob += log_safe(emission[curr_state][base])

    return log_prob


def main():
    # Get sequence
    if len(sys.argv) > 1:
        sequence = sys.argv[1].upper()
    else:
        sequence = "CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA"

    print("Problem 4: Viterbi Algorithm")
    print("=" * 60)
    print(f"Input sequence: {sequence}")
    print(f"Length: {len(sequence)}")
    print()

    # Run Viterbi
    path, log_prob = viterbi(sequence)

    print("Most likely state sequence:")
    print(sequence)
    print(format_path(path))
    print()
    print(f"Log probability: ln(P(X,S|HMM)) = {log_prob:.6f}")

    # Compare with Problem 3 paths (for the default sequence)
    if sequence == "CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA":
        print()
        print("=" * 60)
        print("Comparison with Problem 3 paths:")
        print("=" * 60)

        # The 10 paths from Problem 3
        paths_from_p3 = [
            ("All intergenic",           "1111111111111111111111111111111111111111111111"),
            ("Gene [5-20]",              "1111123574657575757481111111111111111111111111"),
            ("Gene [11-20]",             "1111111111123575757481111111111111111111111111"),
            ("Gene [16-37]",             "1111111111111111235757465757575757574811111111"),
            ("Gene [25-34]",             "1111111111111111111111111234657574811111111111"),
            ("Gene [30-37]",             "1111111111111111111111111111112357574811111111"),
            ("Genes [5-20]+[25-34]",     "1111123574657575757481111234657574811111111111"),
            ("Genes [5-20]+[30-37]",     "1111123574657575757481111111112357574811111111"),
            ("Genes [11-20]+[25-34]",    "1111111111123575757481111234657574811111111111"),
            ("Genes [11-20]+[30-37]",    "1111111111123575757481111111112357574811111111"),
        ]

        for desc, path_str in paths_from_p3:
            path_list = [int(c) for c in path_str]
            lp = compute_path_probability(sequence, path_list)
            print(f"{desc:25s}  log P = {lp:.4f}")


if __name__ == "__main__":
    main()
