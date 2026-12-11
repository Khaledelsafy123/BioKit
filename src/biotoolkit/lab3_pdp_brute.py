from collections import Counter
from itertools import combinations
from math import isqrt


# Calculate all pairwise absolute distances between points
def delta_multiset(X: list[int]) -> Counter[int]:
    return Counter(abs(a - b) for a, b in combinations(X, 2))


# Find the number of points from the number of pairwise distances
def n_from_len(m: int) -> int | None:
    if not isinstance(m, int) or m < 0:
        return None

    n = (1 + isqrt(1 + 8 * m)) // 2

    if n * (n - 1) // 2 == m:
        return n

    return None


# Solve the Partial Digest Problem using brute force
def brute_force_pdp(L: list[int] | Counter[int]) -> list[list[int]]:
    distances = Counter(L)

    if not distances:
        return []

    if any(not isinstance(d, int) or d <= 0 for d in distances):
        raise ValueError("Distances must be positive integers")

    m = sum(distances.values())
    n = n_from_len(m)

    if n is None:
        return []

    width = max(distances)
    candidates = sorted(d for d in distances if d < width)

    solutions = []

    for interior in combinations(candidates, n - 2):
        X = [0, *interior, width]

        if delta_multiset(X) == distances:
            solutions.append(X)

    return sorted(solutions)


# Return the mirror image of a point set
def mirror(X: list[int]) -> list[int]:
    if not X:
        return []

    width = max(X)
    return sorted(width - x for x in X)
