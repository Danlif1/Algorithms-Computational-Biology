"""
Problem 3 - HMM Paths for DNA Sequence Annotations

Given the sequence from Problem 1, find all possible HMM paths.

HMM States:
    S1 - intergenic base
    S2 - first base of start codon (emits G)
    S3 - second base of start codon (emits C)
    S4 - first base of codon that is 'A'
    S5 - first base of internal codon that is not 'A'
    S6 - second base of internal codon (when first was A)
    S7 - second base of internal codon (when first was not A)
    S8 - second base of stop codon (emits C or G)
"""

SEQUENCE = "CCATCGCTCAAGCGACGCTAGGATCGCATTGCTAGTACTGGATCAA"


def find_genes(sequence: str) -> list[tuple[int, int]]:
    """
    Find all valid genes in the sequence.

    Rules:
    - Gene starts with GC (start codon)
    - Gene ends with AC or AG (stop codon) that is in-phase
    - In-phase means: even number of bases between the A and the start codon
    - IMPORTANT: stop codons ALWAYS terminate - can't skip to a later stop
    """
    genes = []

    # Find all GC positions (potential start codons)
    for i in range(len(sequence) - 1):
        if sequence[i:i+2] != "GC":
            continue

        start = i

        # Look for the FIRST in-phase stop codon (AC or AG)
        # Codons start at positions: start+2, start+4, start+6, ...
        pos = start + 2
        while pos < len(sequence) - 1:
            codon = sequence[pos:pos+2]
            if codon == "AC" or codon == "AG":
                # Found stop codon - gene MUST end here
                end = pos + 1
                genes.append((start, end))
                break
            pos += 2

    return genes


def get_hmm_path(sequence: str, genes: list[tuple[int, int]]) -> str:
    """
    Generate the HMM state sequence for a given annotation.

    For each position, determine which state it's in based on the genes.
    """
    path = [1] * len(sequence)  # default: all intergenic

    for start, end in genes:
        # Start codon: S2, S3
        path[start] = 2
        path[start + 1] = 3

        # Internal codons and stop codon
        pos = start + 2
        while pos <= end:
            first_base = sequence[pos]
            is_last_codon = (pos + 1 == end)

            if first_base == 'A':
                path[pos] = 4
                path[pos + 1] = 8 if is_last_codon else 6
            else:
                path[pos] = 5
                path[pos + 1] = 7

            pos += 2

    return ''.join(str(s) for s in path)


def can_combine(gene1: tuple[int, int], gene2: tuple[int, int]) -> bool:
    """Check if two genes can appear in the same annotation (no overlap, gap >= 1)."""
    _, end1 = gene1
    start2, _ = gene2
    return end1 + 1 < start2  # at least 1 intergenic base between


def find_all_annotations(genes: list[tuple[int, int]], seq_len: int) -> list[list[tuple[int, int]]]:
    """
    Find all valid ways to annotate the sequence.

    Constraints:
    - First and last base must be intergenic
    - Genes can't overlap
    - At least 1 intergenic base between genes
    """
    annotations = []

    # Filter genes that leave first/last base intergenic
    valid_genes = [(start, end) for start, end in genes if start > 0 and end < seq_len - 1]

    # No genes - all intergenic
    annotations.append([])

    # Single gene
    for gene in valid_genes:
        annotations.append([gene])

    # Two genes
    for i, gene1 in enumerate(valid_genes):
        for gene2 in valid_genes[i+1:]:
            if can_combine(gene1, gene2):
                annotations.append([gene1, gene2])

    return annotations


def describe_annotation(sequence: str, genes: list[tuple[int, int]]) -> str:
    """Create readable description of an annotation."""
    if not genes:
        return "No genes (all intergenic)"

    parts = []
    for start, end in genes:
        stop_codon = sequence[end-1:end+1]
        num_codons = (end - start + 1) // 2
        parts.append(f"gene[{start}-{end}] (stop={stop_codon}, {num_codons} codons)")

    return ", ".join(parts)


def main():
    print("Problem 3: HMM Paths")
    print("=" * 60)
    print(f"Sequence: {SEQUENCE}")
    print(f"Length: {len(SEQUENCE)}")
    print()

    # Find all possible genes
    genes = find_genes(SEQUENCE)
    print(f"Possible genes: {len(genes)}")
    for start, end in genes:
        print(f"  [{start}-{end}]: {SEQUENCE[start:end+1]}")
    print()

    # Find all annotations
    annotations = find_all_annotations(genes, len(SEQUENCE))
    print(f"Total annotations: {len(annotations)}")
    print()

    # Print each annotation with its HMM path
    print("=" * 60)
    print("The 10 Annotations and Their HMM Paths")
    print("=" * 60)

    for i, gene_list in enumerate(annotations, 1):
        path = get_hmm_path(SEQUENCE, gene_list)
        desc = describe_annotation(SEQUENCE, gene_list)

        print(f"\nAnnotation {i}: {desc}")
        print(SEQUENCE)
        print(path)


if __name__ == "__main__":
    main()
