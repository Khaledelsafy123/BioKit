from pathlib import Path
from math import comb

from biotoolkit import lab1_dna as lab1
from biotoolkit import lab2_ops as lab2
from biotoolkit import lab3_pdp_brute as lab3
from biotoolkit import lab4_pdp_bb as lab4
from biotoolkit import lab5_motif_score as lab5
from biotoolkit import lab6_motif_search as lab6
from biotoolkit import lab7_rearrangements as lab7


# Return the project data directory.
def _data_dir():
    return Path(__file__).resolve().parents[2] / "data"


# Read a project data file.
def _read_data(filename):
    path = _data_dir() / filename

    if not path.is_file():
        raise FileNotFoundError(f"Required data file not found: {filename}")

    return path.read_text(encoding="utf-8").strip()


# Validate the report input label.
def _validate_input_label(input_label):
    if not isinstance(input_label, str) or not input_label.strip():
        raise ValueError("input_label must be a non-empty string")

    if Path(input_label).is_absolute():
        raise ValueError("input_label must not be an absolute path")

    return input_label


# Build the FASTA summary section.
def _fasta_summary(records):
    lines = [
        "[1] FASTA summary",
        "    name length GC"
    ]

    for name, sequence in records.items():
        gc = lab1.gc_content(sequence)
        lines.append(f"    {name:<8} {len(sequence):>3} {gc:.3f}")

    return "\n".join(lines)


# Find restriction sites in the first FASTA sequence.
def _restriction_sites(sequence, enzyme):
    positions = lab1.find_sites(sequence, enzyme)

    lines = [
        "[2] Restriction sites (1-based)",
        f"    enzyme:    {enzyme}",
        f"    positions: {positions}"
    ]

    return positions, "\n".join(lines)


# Simulate digestion and return fragment lengths.
def _digest_fragments(sequence, enzyme, cut_offset):
    fragments = lab2.digest(sequence, enzyme, cut_offset)
    lengths = [len(fragment) for fragment in fragments]

    lines = [
        "[3] Digest fragments",
        f"    lengths: {lengths}"
    ]

    return lengths, "\n".join(lines)


# Reconstruct restriction sites using both PDP algorithms.
def _pdp_analysis(sequence, positions, cut_offset):
    cuts = sorted({
        position + cut_offset - 1
        for position in positions
    })

    sites = sorted([0, *cuts, len(sequence)])
    distances = lab3.delta_multiset(sites)
    distance_list = sorted(distances.elements())

    n = lab3.n_from_len(sum(distances.values()))
    width = max(distances) if distances else 0
    candidates = [d for d in distances if d < width]

    tested = (
        comb(len(candidates), n - 2)
        if n is not None and n >= 2
        else 0
    )

    brute_solutions = lab3.brute_force_pdp(distances)
    bb_solutions, stats = lab4.partial_digest(distances)

    brute_solutions = sorted(brute_solutions)
    bb_solutions = sorted(bb_solutions)

    mirrors = sorted({
        tuple(lab3.mirror(solution))
        for solution in brute_solutions
    })

    reconstructed = (
        sites in brute_solutions or sites in bb_solutions
    )

    lines = [
        "[4] Partial digest reconstruction",
        f"    sites X (from [2]): {sites}",
        f"    L = sorted Delta X: {distance_list}",
        "    brute_force_pdp",
        f"        candidates tested: {tested}",
        f"        solutions:         {brute_solutions}",
        f"        mirror solutions:  {mirrors}",
        "    partial_digest",
        f"        recursive calls:   {stats['calls']}",
        f"        candidates tested: {stats['tested']}",
        f"        solutions:         {bb_solutions}",
        (
            "    reconstructed: "
            + (
                "yes (X is among the solutions)"
                if reconstructed
                else "no (X was not recovered)"
            )
        )
    ]

    return "\n".join(lines)


# Load motif sequences from FASTA or plain text.
def _load_motif_sequences(text):
    if text.lstrip().startswith(">"):
        return list(lab1.parse_fasta(text).values())

    return [
        line.strip().upper()
        for line in text.splitlines()
        if line.strip()
    ]


# Run motif scoring and search algorithms.
def _motif_analysis(records, motif_len, window):
    if len(records) >= 2:
        dna = list(records.values())
        source = "input FASTA"
    else:
        motif_text = _read_data("motif_example.txt")
        dna = _load_motif_sequences(motif_text)
        source = f"data/motif_example.txt ({len(dna)} sequences)"

    if len(dna) < 2:
        raise ValueError("Motif analysis requires at least two sequences")

    if any(len(sequence) < motif_len for sequence in dna):
        raise ValueError("motif_len is longer than one of the motif sequences")

    starts = tuple(
        lab1.most_gc_rich_window(sequence, window)[0] + 1
        for sequence in dna
    )

    selected_motifs = [
        sequence[start - 1:start - 1 + motif_len]
        for sequence, start in zip(dna, starts)
    ]

    consensus_value = lab5.consensus(selected_motifs)

    consensus_value_score = lab5.consensus_score(
        dna, starts, motif_len
    )

    greedy_motifs = lab5.greedy_motif_search(dna, motif_len)
    greedy_score = lab5.score(greedy_motifs)

    brute_starts, brute_score = lab5.brute_force_motif(
        dna, motif_len
    )

    median, median_distance, vertices, leaves = (
        lab6.median_string_bb(dna, motif_len)
    )

    total_vertices = sum(
        4 ** depth for depth in range(motif_len + 1)
    )

    total_leaves = 4 ** motif_len

    lines = [
        "[5] Motif analysis",
        f"    source: {source}",
        f"    start vector:       {starts}",
        f"    consensus:          {consensus_value}",
        f"    consensus score:    {consensus_value_score}",
        f"    greedy score:       {greedy_score}",
        f"    brute-force score:  {brute_score}",
        f"    median string:      {median}",
        f"    total distance:     {median_distance}",
        f"    vertices visited:   {vertices} / {total_vertices}",
        f"    leaves examined:    {leaves} / {total_leaves}"
    ]

    return "\n".join(lines)


# Run the rearrangement algorithms.
def _rearrangement_analysis(permutation):
    permutation = tuple(permutation)

    distances = lab7.bfs_distances(len(permutation))
    exact_distance = distances.get(permutation)

    if exact_distance is None:
        raise ValueError("Invalid permutation")

    reversal_steps = lab7.simple_reversal_sort(permutation)
    step_count = len(reversal_steps)

    moves = " ".join(
        f"p({move[0]},{move[1]})"
        for move, _ in reversal_steps
    )

    ratio = (
        step_count / exact_distance
        if exact_distance
        else 1.0
    )

    pancake_result = lab7.pancake_sort((3, 1, 4, 2))

    lines = [
        "[6] Rearrangement demo",
        f"    source: data/permutation.txt",
        f"    permutation:        {permutation}",
        f"    BFS exact distance: {exact_distance}",
        "    simple_reversal_sort:",
        f"        {moves}",
        f"        steps: {step_count}",
        (
            f"    approximation ratio: "
            f"{step_count} / {exact_distance} = {ratio:.1f}"
            if exact_distance
            else "    approximation ratio: undefined (already sorted)"
        ),
        f"    pancake_sort((3,1,4,2)): {pancake_result}"
    ]

    return "\n".join(lines)


# Generate the complete deterministic BioKit report.
def run_pipeline(
    fasta_text: str,
    enzyme: str,
    cut_offset: int = 1,
    motif_len: int = 4,
    window: int = 20,
    permutation: tuple[int, ...] | None = None,
    input_label: str = "input.fasta"
) -> str:

    input_label = _validate_input_label(input_label)

    records = lab1.parse_fasta(fasta_text)

    if not records:
        raise ValueError("FASTA input contains no sequences")

    enzyme = enzyme.upper()

    if not enzyme:
        raise ValueError("enzyme must not be empty")

    if motif_len < 1:
        raise ValueError("motif_len must be positive")

    if window < 1:
        raise ValueError("window must be positive")

    first_sequence = next(iter(records.values()))

    if not 1 <= cut_offset <= len(enzyme):
        raise ValueError("cut_offset must be between 1 and enzyme length")

    positions, restriction_report = _restriction_sites(
        first_sequence, enzyme
    )

    _, digest_report = _digest_fragments(
        first_sequence, enzyme, cut_offset
    )

    pdp_report = _pdp_analysis(
        first_sequence, positions, cut_offset
    )

    motif_report = _motif_analysis(
        records, motif_len, window
    )

    if permutation is None:
        permutation_text = _read_data("permutation.txt")

        permutation = tuple(
            int(value)
            for value in permutation_text.replace(",", " ").split()
        )

    rearrangement_report = _rearrangement_analysis(permutation)

    header = [
        "BioKit report",
        "=============",
        f"input: {input_label}",
        (
            f"        enzyme={enzyme} cut_offset={cut_offset}   "
            f"motif_len={motif_len}   window={window}"
        ),
        f"records: {len(records)}"
    ]

    sections = [
        _fasta_summary(records),
        restriction_report,
        digest_report,
        pdp_report,
        motif_report,
        rearrangement_report
    ]

    return (
        "\n".join(header)
        + "\n\n"
        + "\n\n".join(sections)
        + "\n\nend of report\n"
    )