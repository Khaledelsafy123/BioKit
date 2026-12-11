from collections import Counter
from itertools import product


# Calculate distances between a new point and existing points
def distances(y: int, X: list[int]) -> Counter[int]:
    return Counter(abs(y - x) for x in X)


# Place points recursively using the branch and bound algorithm
def place(
    L: Counter[int],
    X: list[int],
    w: int,
    sols: list[list[int]],
    stats: dict[str, int]
) -> None:
    stats["calls"] += 1

    if not L:
        solution = sorted(X)

        if solution not in sols:
            sols.append(solution)

        return

    y = max(L)

    candidates = [y] if y == w - y else [y, w - y]

    for candidate in candidates:
        stats["tested"] += 1

        d = distances(candidate, X)

        if d <= L:
            remaining = L - d
            new_X = X + [candidate]

            place(remaining, new_X, w, sols, stats)


# Solve the Partial Digest Problem using backtracking
def partial_digest(
    L: list[int] | Counter[int]
) -> tuple[list[list[int]], dict[str, int]]:

    stats = {"calls": 0, "tested": 0}
    solutions = []

    L = Counter(L)

    if not L:
        return solutions, stats

    if any(not isinstance(d, int) or d <= 0 for d in L):
        raise ValueError("Distances must be positive integers")

    if any(count <= 0 for count in L.values()):
        raise ValueError("Distance counts must be positive")

    w = max(L)

    L[w] -= 1

    if L[w] == 0:
        del L[w]

    place(L, [0, w], w, solutions, stats)

    return sorted(solutions), stats


# Solve the Simplified Partial Digest Problem
def spdp(
    gamma: list[int],
    lam: list[int]
) -> tuple[int, list[tuple[int, int]], list[list[int]]]:

    if not gamma:
        raise ValueError("Gamma cannot be empty")

    if not lam:
        raise ValueError("Lambda cannot be empty")

    gamma = sorted(set(gamma))
    lam = sorted(lam)

    w = max(gamma) + min(gamma)

    pairs = []

    for i, a in enumerate(gamma):
        for b in gamma[i + 1:]:
            if a + b == w:
                pairs.append((a, b))

    pairs = sorted(set(pairs))

    valid_maps = []

    for choices in product(*[(a, b) for a, b in pairs]):
        X = sorted([0, w, *choices])

        fragments = Counter(
            X[i + 1] - X[i]
            for i in range(len(X) - 1)
        )

        if fragments == Counter(lam):
            if X not in valid_maps:
                valid_maps.append(X)

    return w, pairs, sorted(valid_maps)
