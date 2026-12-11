# Return the complementary DNA strand (A <-> T |C <-> G )
def complement(sequence: str) -> str:
    sequence = sequence.upper()

    if any(base not in "ATCG" for base in sequence):
        raise ValueError("Invalid DNA sequence")

    translation_table = str.maketrans("ATCG", "TAGC")
    return sequence.translate(translation_table)


# Return the reverse complement of a DNA sequence
def reverse_complement(sequence: str) -> str:
    return complement(sequence)[::-1]


# Calculate the percentage of G and C bases in a DNA sequence
def gc_content(sequence: str) -> float:
    sequence = sequence.upper()

    if any(base not in "ATCG" for base in sequence):
        raise ValueError("Invalid DNA sequence")

    if not sequence:
        return 0.0

    gc_count = sequence.count("G") + sequence.count("C")
    return gc_count / len(sequence)


# Calculate the number of hydrogen bonds in a DNA sequence
def hydrogen_bonds(sequence: str) -> int:
    sequence = sequence.upper()

    if any(base not in "ATCG" for base in sequence):
        raise ValueError("Invalid DNA sequence")

    a_t_bonds = sequence.count("A") + sequence.count("T")
    g_c_bonds = sequence.count("G") + sequence.count("C")

    return a_t_bonds * 2 + g_c_bonds * 3


# Check whether a DNA sequence is a palindromic site
def is_palindromic_site(sequence: str) -> bool:
    sequence = sequence.upper()

    if any(base not in "ATCG" for base in sequence):
        raise ValueError("Invalid DNA sequence")

    return sequence == reverse_complement(sequence)


# Find all occurrences of a pattern in a DNA sequence (1-based positions)
def find_sites(sequence: str, pattern: str) -> list[int]:
    sequence = sequence.upper()
    pattern = pattern.upper()

    if any(base not in "ATCG" for base in sequence + pattern):
        raise ValueError("Invalid DNA sequence")

    if not pattern:
        raise ValueError("Pattern cannot be empty")

    positions = []
    start = 0

    while True:
        index = sequence.find(pattern, start)

        if index == -1:
            break

        positions.append(index + 1)
        start = index + 1

    return positions


# Find the window with the highest GC fraction
def most_gc_rich_window(sequence: str, window_size: int = 20) -> tuple[int, str, float]:
    sequence = sequence.upper()

    if any(base not in "ATCG" for base in sequence):
        raise ValueError("Invalid DNA sequence")

    if window_size <= 0 or window_size > len(sequence):
        raise ValueError("Invalid window size")

    best_position = 0
    best_window = ""
    best_gc = -1.0

    for i in range(len(sequence) - window_size + 1):
        window = sequence[i:i + window_size]
        current_gc = gc_content(window)

        if current_gc > best_gc:
            best_gc = current_gc
            best_position = i
            best_window = window

    return best_position, best_window, best_gc


# Parse FASTA text and return a dictionary of sequence IDs and DNA sequences
def parse_fasta(text: str) -> dict[str, str]:
    sequences = {}
    current_id = None

    for line in text.splitlines():
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            header = line[1:].strip()

            if not header:
                raise ValueError("Missing FASTA sequence ID")

            current_id = header.split()[0]

            if current_id in sequences:
                raise ValueError("Duplicate FASTA sequence ID")

            sequences[current_id] = ""

        else:
            if current_id is None:
                raise ValueError("Sequence data found before FASTA header")

            sequences[current_id] += line.upper()

    return sequences


# Calculate the storage size of a DNA sequence in megabytes
def storage_mb(n_bases: int, bits: int = 2) -> float:
    if n_bases < 0 or bits <= 0:
        raise ValueError("Invalid input")

    return (n_bases * bits) / 8 / 1_000_000
