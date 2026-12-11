import argparse
from pathlib import Path

from .lab1_dna import parse_fasta, gc_content
from .lab2_ops import translate, classify, digest
from .lab3_pdp_brute import brute_force_pdp
from .lab4_pdp_bb import partial_digest
from .lab5_motif_score import score, greedy_motif_search
from .lab6_motif_search import median_string_bb
from .lab7_rearrangements import simple_reversal_sort, pancake_sort
from .pipeline import run_pipeline


# Display FASTA records with their lengths and GC content
def run_fasta(args):
    fasta_text = Path(args.file).read_text(encoding="utf-8")
    records = parse_fasta(fasta_text)

    print("FASTA Summary")
    print("-------------")
    print(f"{'Name':<15} {'Length':<10} {'GC':<10}")

    for name, sequence in records.items():
        print(f"{name:<15} {len(sequence):<10} {gc_content(sequence):.3f}")


# Translate a DNA sequence into a protein
def run_translate(args):
    print(translate(args.sequence.upper()))


# Classify the mutation between two sequences
def run_mutate(args):
    print(classify(args.original.upper(), args.mutated.upper()))


# Digest a DNA sequence using a restriction enzyme
def run_digest(args):
    fragments = digest(args.sequence.upper(), args.enzyme.upper(), args.cut_offset)

    for index, fragment in enumerate(fragments, start=1):
        print(f"Fragment {index}: {fragment} ({len(fragment)} bp)")


# Solve the Partial Digest Problem using brute force
def run_pdp_brute(args):
    distances = [int(value) for value in args.distances.split(",")]
    print(brute_force_pdp(distances))


# Solve the Partial Digest Problem using branch and bound
def run_pdp_bb(args):
    distances = [int(value) for value in args.distances.split(",")]
    solutions, stats = partial_digest(distances)

    print("Solutions:", solutions)
    print("Statistics:", stats)


# Calculate the score of a set of motifs
def run_motif_score(args):
    motifs = args.motifs
    print("Score:", score(motifs))


# Search for motifs using the greedy algorithm
def run_motif_search(args):
    dna = Path(args.file).read_text(encoding="utf-8").splitlines()
    dna = [line.strip().upper() for line in dna if line.strip()]

    motifs = greedy_motif_search(dna, args.length)
    print("Motifs:", motifs)


# Sort a permutation using reversal operations
def run_reversals(args):
    permutation = tuple(int(value) for value in args.permutation.split(","))
    steps = simple_reversal_sort(permutation)

    for index, (reversal, result) in enumerate(steps, start=1):
        print(f"Step {index}: reverse {reversal} -> {result}")


# Sort a permutation using pancake sorting
def run_pancake(args):
    permutation = tuple(int(value) for value in args.permutation.split(","))
    print("Flips:", pancake_sort(permutation))


# Run the complete BioKit analysis pipeline
def run_pipeline_command(args):
    fasta_text = Path(args.fasta).read_text(encoding="utf-8")

    report = run_pipeline(
        fasta_text=fasta_text,
        enzyme=args.enzyme,
        cut_offset=args.cut_offset,
        motif_len=args.motif_len,
        window=args.window,
        input_label=Path(args.fasta).as_posix()
    )

    Path("report.txt").write_text(report, encoding="utf-8")
    print(report)
    print("\nReport saved to report.txt")


# Build the command-line interface
def main():
    parser = argparse.ArgumentParser(
        prog="toolkit",
        description="BioKit Command-Line Toolkit"
    )

    subparsers = parser.add_subparsers(
        dest="command",
        required=True
    )

    fasta_parser = subparsers.add_parser("fasta", help="Summarize a FASTA file")
    fasta_parser.add_argument("file")
    fasta_parser.set_defaults(func=run_fasta)

    translate_parser = subparsers.add_parser("translate", help="Translate DNA")
    translate_parser.add_argument("sequence")
    translate_parser.set_defaults(func=run_translate)

    mutate_parser = subparsers.add_parser("mutate", help="Classify a mutation")
    mutate_parser.add_argument("original")
    mutate_parser.add_argument("mutated")
    mutate_parser.set_defaults(func=run_mutate)

    digest_parser = subparsers.add_parser("digest", help="Digest DNA")
    digest_parser.add_argument("sequence")
    digest_parser.add_argument("enzyme")
    digest_parser.add_argument("--cut-offset", type=int, default=1)
    digest_parser.set_defaults(func=run_digest)

    pdp_brute_parser = subparsers.add_parser("pdp-brute", help="Solve PDP using brute force")
    pdp_brute_parser.add_argument("distances")
    pdp_brute_parser.set_defaults(func=run_pdp_brute)

    pdp_bb_parser = subparsers.add_parser("pdp-bb", help="Solve PDP using branch and bound")
    pdp_bb_parser.add_argument("distances")
    pdp_bb_parser.set_defaults(func=run_pdp_bb)

    motif_score_parser = subparsers.add_parser("motif-score", help="Calculate motif score")
    motif_score_parser.add_argument("motifs", nargs="+")
    motif_score_parser.set_defaults(func=run_motif_score)

    motif_search_parser = subparsers.add_parser("motif-search", help="Search for motifs")
    motif_search_parser.add_argument("file")
    motif_search_parser.add_argument("--length", type=int, required=True)
    motif_search_parser.set_defaults(func=run_motif_search)

    reversals_parser = subparsers.add_parser("reversals", help="Sort using reversals")
    reversals_parser.add_argument("permutation")
    reversals_parser.set_defaults(func=run_reversals)

    pancake_parser = subparsers.add_parser("pancake", help="Sort using pancake sorting")
    pancake_parser.add_argument("permutation")
    pancake_parser.set_defaults(func=run_pancake)

    pipeline_parser = subparsers.add_parser("pipeline", help="Run the complete pipeline")
    pipeline_parser.add_argument("--fasta", required=True)
    pipeline_parser.add_argument("--enzyme", required=True)
    pipeline_parser.add_argument("--cut-offset", type=int, default=1)
    pipeline_parser.add_argument("--motif-len", type=int, default=4)
    pipeline_parser.add_argument("--window", type=int, default=20)
    pipeline_parser.set_defaults(func=run_pipeline_command)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
