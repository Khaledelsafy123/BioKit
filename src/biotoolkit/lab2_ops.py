
# Genetic code table
BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"

CODON_TABLE = {
    a + b + c: AMINO[16 * i + 4 * j + k]
    for i, a in enumerate(BASES)
    for j, b in enumerate(BASES)
    for k, c in enumerate(BASES)
}


# Convert a DNA sequence into mRNA
def transcribe(dna: str) -> str:
    dna = dna.upper()

    if any(base not in "ATCG" for base in dna):
        raise ValueError("Invalid DNA sequence")

    return dna.replace("T", "U")


# Translate an mRNA sequence into a protein
def translate(mrna: str) -> str:
    mrna = mrna.upper()

    if any(base not in "AUCGT" for base in mrna):
        raise ValueError("Invalid RNA sequence")

    dna = mrna.replace("U", "T")
    start = dna.find("ATG")

    if start == -1:
        return ""

    protein = []

    for i in range(start, len(dna) - 2, 3):
        codon = dna[i:i + 3]
        amino_acid = CODON_TABLE[codon]

        if amino_acid == "*":
            break

        protein.append(amino_acid)

    return "".join(protein)


# Classify the effect of a DNA or mRNA mutation
def classify(orig: str, mut: str) -> str:
    original_protein = translate(orig)
    mutated_protein = translate(mut)

    if len(mut) != len(orig) and (len(mut) - len(orig)) % 3 != 0:
        return "Frameshift"

    if original_protein == mutated_protein:
        return "Silent"

    if len(mutated_protein) < len(original_protein) and original_protein.startswith(mutated_protein):
        return "Nonsense"

    return "Missense"


# Calculate the number of PCR copies
def pcr_copies(cycles: int, efficiency: float = 1.0) -> float:
    if cycles < 0 or not isinstance(cycles, int):
        raise ValueError("Invalid number of cycles")

    if not 0 <= efficiency <= 1:
        raise ValueError("Efficiency must be between 0 and 1")

    return (1 + efficiency) ** cycles


# Calculate the minimum PCR cycles needed to reach a target
def cycles_needed(target: float, efficiency: float = 1.0) -> int:
    if target <= 0:
        raise ValueError("Target must be positive")

    if not 0 <= efficiency <= 1:
        raise ValueError("Efficiency must be between 0 and 1")

    if efficiency == 0 and target > 1:
        raise ValueError("Target cannot be reached")

    cycles = 0

    while pcr_copies(cycles, efficiency) < target:
        cycles += 1

    return cycles


# Digest a DNA sequence using a restriction enzyme
def digest(seq: str, site: str, cut_offset: int) -> list[str]:
    seq = seq.upper()
    site = site.upper()

    if any(base not in "ATCG" for base in seq + site):
        raise ValueError("Invalid DNA sequence")

    if not site:
        raise ValueError("Restriction site cannot be empty")

    if not isinstance(cut_offset, int) or not 1 <= cut_offset <= len(site):
        raise ValueError("Invalid cut offset")

    if not seq:
        return []

    cuts = []
    start = 0

    while True:
        index = seq.find(site, start)

        if index == -1:
            break

        cuts.append(index + cut_offset)
        start = index + 1

    if not cuts:
        return [seq]

    fragments = []
    previous = 0

    for cut in cuts:
        fragments.append(seq[previous:cut])
        previous = cut

    if previous < len(seq):
        fragments.append(seq[previous:])

    return fragments


# Create 2^n copies using sequential operations
def copy_sequential(s: str, n: int) -> tuple[list[str], int]:
    if n < 0:
        raise ValueError("n must be non-negative")

    operations = 2 ** n
    return [s for _ in range(operations)], operations


# Create 2^n copies using doubling operations
def copy_doubling(s: str, n: int) -> tuple[list[str], int]:
    if n < 0:
        raise ValueError("n must be non-negative")

    pool = [s]

    for _ in range(n):
        pool = pool + pool

    return pool, n
