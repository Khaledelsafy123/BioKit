from collections import deque


# Validate that the input is a permutation of 1 to n
def validate_permutation(p: tuple[int, ...]) -> None:
    if not isinstance(p, tuple):
        p = tuple(p)

    if sorted(p) != list(range(1, len(p) + 1)):
        raise ValueError("Input must be a permutation of 1 to n")


# Reverse a segment using 1-based inclusive positions
def reverse(
    p: tuple[int, ...],
    i: int,
    j: int
) -> tuple[int, ...]:

    if i < 1 or j > len(p) or i >= j:
        raise ValueError("Invalid reversal positions")

    return p[:i - 1] + p[i - 1:j][::-1] + p[j:]


# Sort a permutation using simple greedy reversals
def simple_reversal_sort(
    p: tuple[int, ...]
) -> list[tuple[tuple[int, int], tuple[int, ...]]]:

    validate_permutation(p)

    current = tuple(p)
    steps = []

    for k in range(1, len(current) + 1):
        if current[k - 1] == k:
            continue

        j = current.index(k, k - 1) + 1
        current = reverse(current, k, j)

        steps.append(((k, j), current))

    return steps


# Calculate exact reversal distances using breadth-first search
def bfs_distances(
    n: int,
    prefix_only: bool = False
) -> dict[tuple[int, ...], int]:

    if not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer")

    identity = tuple(range(1, n + 1))

    distances = {identity: 0}
    queue = deque([identity])

    while queue:
        current = queue.popleft()

        if prefix_only:
            moves = [(1, j) for j in range(2, n + 1)]
        else:
            moves = [
                (i, j)
                for i in range(1, n)
                for j in range(i + 1, n + 1)
            ]

        for i, j in moves:
            neighbor = reverse(current, i, j)

            if neighbor not in distances:
                distances[neighbor] = distances[current] + 1
                queue.append(neighbor)

    return distances


# Sort a permutation using prefix reversals
def pancake_sort(p: tuple[int, ...]) -> list[int]:
    validate_permutation(p)

    current = list(p)
    flips = []

    for size in range(len(current), 1, -1):
        largest_index = current.index(size, 0, size)

        if largest_index == size - 1:
            continue

        if largest_index != 0:
            current[:largest_index + 1] = reversed(
                current[:largest_index + 1]
            )
            flips.append(largest_index + 1)

        current[:size] = reversed(current[:size])
        flips.append(size)

    return flips
