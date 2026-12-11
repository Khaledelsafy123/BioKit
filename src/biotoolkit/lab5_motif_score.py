from collections import Counter
from itertools import product
from math import log2


ALPHABET = "ACGT"


# Validate motif sequences
def validate_motifs(motifs: list[str]) -> None:
    if not motifs:
        raise ValueError("Motif collection cannot be empty")

    if any(not motif for motif in motifs):
        raise ValueError("Motifs cannot be empty")

    length = len(motifs[0])

    if any(len(motif) != length for motif in motifs):
        raise ValueError("All motifs must have the same length")

    if any(base not in ALPHABET for motif in motifs for base in motif):
        raise ValueError("Invalid DNA character")


# Build a profile matrix from aligned motifs
def profile(motifs: list[str]) -> dict[str, list[int]]:
    validate_motifs(motifs)

    result = {base: [] for base in ALPHABET}

    for column in zip(*motifs):
        counts = Counter(column)

        for base in ALPHABET:
            result[base].append(counts[base])

    return result


# Find the most frequent base in each column
def consensus(motifs: list[str]) -> str:
    validate_motifs(motifs)

    return "".join(
        Counter(column).most_common(1)[0][0]
        for column in zip(*motifs)
    )


# Calculate the consensus score of aligned motifs
def score(motifs: list[str]) -> int:
    p = profile(motifs)

    return sum(
        max(p[base][i] for base in ALPHABET)
        for i in range(len(motifs[0]))
    )


# Calculate the information content of one column
def info_content(counts: list[int]) -> float:
    if not counts or any(c < 0 for c in counts):
        raise ValueError("Counts must be non-negative and non-empty")

    total = sum(counts)

    if total == 0:
        return 0.0

    return 2 + sum(
        (c / total) * log2(c / total)
        for c in counts if c > 0
    )


# Score motifs extracted using 1-based start positions
def consensus_score(
    dna: list[str],
    starts: tuple[int, ...] | list[int],
    l: int
) -> int:
    if not dna or len(dna) != len(starts):
        raise ValueError("DNA sequences and starts must have equal non-zero lengths")

    if l <= 0:
        raise ValueError("Motif length must be positive")

    motifs = []

    for seq, position in zip(dna, starts):
        if position < 1 or position + l - 1 > len(seq):
            raise ValueError("Start position is out of range")

        motifs.append(seq[position - 1:position - 1 + l])

    return score(motifs)


# Return all consecutive windows of a given length
def windows(sequence: str, l: int) -> list[str]:
    if l <= 0 or l > len(sequence):
        raise ValueError("Invalid window length")

    return [
        sequence[i:i + l]
        for i in range(len(sequence) - l + 1)
    ]


# Find motifs using the greedy motif search algorithm
def greedy_motif_search(dna: list[str], l: int) -> list[str]:
    if len(dna) < 2:
        raise ValueError("At least two DNA sequences are required")

    all_windows = [windows(seq, l) for seq in dna]

    best_pair = max(
        (
            (a, b)
            for a in all_windows[0]
            for b in all_windows[1]
        ),
        key=lambda pair: score(list(pair))
    )

    chosen = list(best_pair)

    for sequence_windows in all_windows[2:]:
        best_motif = max(
            sequence_windows,
            key=lambda motif: score(chosen + [motif])
        )

        chosen.append(best_motif)

    return chosen


# Find the optimal motif positions using brute force
def brute_force_motif(
    dna: list[str],
    l: int
) -> tuple[tuple[int, ...], int]:

    if not dna:
        raise ValueError("DNA collection cannot be empty")

    if l <= 0 or any(l > len(seq) for seq in dna):
        raise ValueError("Invalid motif length")

    best_starts = None
    best_score = -1

    start_ranges = [
        range(1, len(seq) - l + 2)
        for seq in dna
    ]

    for starts in product(*start_ranges):
        current_score = consensus_score(dna, starts, l)

        if current_score > best_score:
            best_starts = starts
            best_score = current_score

    return best_starts, best_score
