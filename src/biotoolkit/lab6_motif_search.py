from itertools import product

ALPHABET = "ACGT"

# Calculate the Hamming distance between two strings
def hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        raise ValueError("Strings must have equal length")

    return sum(x != y for x, y in zip(a, b))


# Calculate the total distance between a pattern and DNA sequences
def total_distance(w: str, dna: list[str]) -> int:
    if not dna:
        raise ValueError("DNA collection cannot be empty")

    if not w:
        raise ValueError("Pattern cannot be empty")

    if any(len(seq) < len(w) for seq in dna):
        raise ValueError("Pattern is longer than a DNA sequence")

    return sum(
        min(
            hamming(w, seq[i:i + len(w)])
            for i in range(len(seq) - len(w) + 1)
        )
        for seq in dna
    )


# Find the median string using exhaustive search
def brute_force_median(
    dna: list[str],
    l: int
) -> tuple[str, int]:

    if not dna or l <= 0 or any(l > len(seq) for seq in dna):
        raise ValueError("Invalid DNA collection or motif length")

    best = min(
        ("".join(pattern) for pattern in product(ALPHABET, repeat=l)),
        key=lambda pattern: total_distance(pattern, dna)
    )

    return best, total_distance(best, dna)


# Find the 1-based start of the nearest window in each sequence
def nearest_windows(v: str, dna: list[str]) -> list[int]:
    if not v or not dna:
        raise ValueError("Pattern and DNA collection cannot be empty")

    if any(len(seq) < len(v) for seq in dna):
        raise ValueError("Pattern is longer than a DNA sequence")

    positions = []

    for seq in dna:
        best_position = min(
            range(len(seq) - len(v) + 1),
            key=lambda i: hamming(v, seq[i:i + len(v)])
        )

        positions.append(best_position + 1)

    return positions


# Find the median string using branch and bound
def median_string_bb(
    dna: list[str],
    l: int
) -> tuple[str, int, int, int]:

    if not dna or l <= 0 or any(l > len(seq) for seq in dna):
        raise ValueError("Invalid DNA collection or motif length")

    best_pattern = None
    best_distance = float("inf")

    vertices_visited = 0
    leaves_examined = 0

    def search(prefix: str) -> None:
        nonlocal best_pattern
        nonlocal best_distance
        nonlocal vertices_visited
        nonlocal leaves_examined

        vertices_visited += 1

        if prefix:
            lower_bound = total_distance(prefix, dna)
        else:
            lower_bound = 0

        if lower_bound >= best_distance:
            return

        if len(prefix) == l:
            leaves_examined += 1
            best_pattern = prefix
            best_distance = lower_bound
            return

        for base in ALPHABET:
            search(prefix + base)

    search("")

    return (
        best_pattern,
        int(best_distance),
        vertices_visited,
        leaves_examined
    )
