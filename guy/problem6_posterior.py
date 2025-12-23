"""
Problem 6 - Posterior Decoding using Forward-Backward Algorithm

Computes the posterior probability P(S_i = s | X, HMM) for each position.

Based on lecture slides:
    Forward:  f[i,j] = log(Σ_l exp{f[i-1,l] + log(t(l→j))}) + log(e(j→X_i))
    Backward: b[i,j] = log(Σ_l exp{b[i+1,l] + log(t(j→l)) + log(e(l→X_{i+1}))})
    Posterior: P(S_i=j | X) = exp(f[i,j] + b[i,j] - log_likelihood)

Usage:
    python problem6_posterior.py [sequence]
"""

import math
import sys

# HMM Parameters (same as Problem 4)
# ==================================

NUM_STATES = 8
STATES = list(range(1, NUM_STATES + 1))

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


def compute_log_likelihood(forward: list[list[float]], backward: list[list[float]]) -> float:
    """
    Compute log P(X | HMM) using any column.

    log P(X) = log(Σ_j exp(f[i,j] + b[i,j])) for any i
    """
    # Use the last column (i = n-1), where b[n-1][j] = 0
    n = len(forward)
    terms = [forward[n-1][state] + backward[n-1][state] for state in STATES]
    return log_sum_exp(terms)


def posterior_decoding(sequence: str):
    """
    Compute posterior probabilities for each position.

    P(S_i = j | X, HMM) = exp(f[i,j] + b[i,j] - log_likelihood)

    Returns:
        posteriors: list of dicts, posteriors[i][j] = P(S_i = j | X)
        log_likelihood: log P(X | HMM)
        best_states: list of most probable state at each position
    """
    forward_matrix = forward(sequence)
    backward_matrix = backward(sequence)
    log_likelihood = compute_log_likelihood(forward_matrix, backward_matrix)

    sequence_length = len(sequence)
    posteriors = []
    best_states = []

    for i in range(sequence_length):
        post_i = {}
        for state in STATES:
            # P(S_i = state | X) = exp(f[i,state] + b[i,state] - log_likelihood)
            log_post = forward_matrix[i][state] + backward_matrix[i][state] - log_likelihood
            post_i[state] = math.exp(log_post) if log_post != NEG_INF else 0.0

        posteriors.append(post_i)
        best_states.append(max(STATES, key=lambda s: post_i[s]))

    return posteriors, log_likelihood, best_states


def main():
    if len(sys.argv) > 1:
        sequence = sys.argv[1].upper()
    else:
        sequence = "CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA"

    print("Problem 6: Posterior Decoding")
    print("=" * 70)
    print(f"Sequence: {sequence}")
    print(f"Length: {len(sequence)}")
    print()

    posteriors, log_likelihood, best_states = posterior_decoding(sequence)

    print(f"Log-likelihood: ln(P(X|HMM)) = {log_likelihood:.6f}")
    print()

    print("Most likely state at each position (posterior decoding):")
    print(sequence)
    print(''.join(str(state) for state in best_states))
    print()

    print("Posterior probabilities for each position:")
    print("-" * 70)
    print(f"{'Pos':>3} {'Base':>4}  {'Best':>4} {'P(best)':>8}  State probabilities")
    print("-" * 70)

    for i, (base, post, best) in enumerate(zip(sequence, posteriors, best_states)):
        prob_best = post[best]
        # Show probabilities for states with P > 0.01
        probs_str = "  ".join(f"S{state}:{post[state]:.3f}" for state in STATES if post[state] > 0.001)
        print(f"{i:3d} {base:>4}  S{best:>3} {prob_best:>8.4f}  {probs_str}")


if __name__ == "__main__":
    main()
