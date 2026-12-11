import ast
import inspect
import io
import re
import tokenize
from pathlib import Path

from biotoolkit import lab1_dna as lab1
from biotoolkit import lab2_ops as lab2
from biotoolkit import lab3_pdp_brute as lab3
from biotoolkit import lab4_pdp_bb as lab4
from biotoolkit import lab5_motif_score as lab5
from biotoolkit import lab6_motif_search as lab6
from biotoolkit import lab7_rearrangements as lab7
from biotoolkit.pipeline import run_pipeline


# Convert comma-separated or space-separated values into integers
def parse_ints(values):
    return [
        int(value)
        for value in " ".join(values).replace(",", " ").split()
    ]


# Register the functions available to the REPL
FUNCTIONS = {
    "complement": lab1.complement,
    "reverse complement": lab1.reverse_complement,
    "gc content": lab1.gc_content,
    "hydrogen bonds": lab1.hydrogen_bonds,
    "is palindromic site": lab1.is_palindromic_site,
    "find sites": lab1.find_sites,
    "most gc rich window": lab1.most_gc_rich_window,
    "parse fasta": lab1.parse_fasta,
    "storage mb": lab1.storage_mb,

    "transcribe": lab2.transcribe,
    "translate": lab2.translate,
    "classify": lab2.classify,
    "pcr copies": lab2.pcr_copies,
    "cycles needed": lab2.cycles_needed,
    "digest": lab2.digest,
    "copy sequential": lab2.copy_sequential,
    "copy doubling": lab2.copy_doubling,

    "delta multiset": lab3.delta_multiset,
    "n from len": lab3.n_from_len,
    "pdp brute": lab3.brute_force_pdp,
    "mirror": lab3.mirror,

    "distances": lab4.distances,
    "partial digest": lab4.partial_digest,
    "spdp": lab4.spdp,

    "validate motifs": lab5.validate_motifs,
    "profile": lab5.profile,
    "consensus": lab5.consensus,
    "score": lab5.score,
    "info content": lab5.info_content,
    "consensus score": lab5.consensus_score,
    "windows": lab5.windows,
    "greedy motif search": lab5.greedy_motif_search,
    "brute force motif": lab5.brute_force_motif,

    "hamming": lab6.hamming,
    "total distance": lab6.total_distance,
    "brute force median": lab6.brute_force_median,
    "nearest windows": lab6.nearest_windows,
    "median string bb": lab6.median_string_bb,

    "validate permutation": lab7.validate_permutation,
    "reverse": lab7.reverse,
    "simple reversal sort": lab7.simple_reversal_sort,
    "bfs distances": lab7.bfs_distances,
    "pancake sort": lab7.pancake_sort,

    "run pipeline": run_pipeline,
}


# Build an internal allowlist for safe function dispatch
FUNCTION_IDS = {}
FUNCTION_ALIASES = {}

for index, (name, function) in enumerate(FUNCTIONS.items()):
    function_id = f"_biokit_function_{index}"
    FUNCTION_IDS[function_id] = function

    aliases = {
        name.lower(),
        function.__name__.lower(),
        function.__name__.replace("_", " ").lower()
    }

    for alias in aliases:
        FUNCTION_ALIASES[alias] = function_id


# Convert registered multi-word function names into valid Python identifiers
def normalize_function_names(expression):
    tokens = list(tokenize.generate_tokens(io.StringIO(expression).readline))
    aliases = sorted(
        FUNCTION_ALIASES.items(),
        key=lambda item: len(item[0].split()),
        reverse=True
    )

    normalized = []
    index = 0

    while index < len(tokens):
        matched = None

        if tokens[index].type == tokenize.NAME:
            for alias, function_id in aliases:
                words = alias.split()
                count = len(words)

                if index + count > len(tokens):
                    continue

                candidate = tokens[index:index + count]

                if not all(
                    token.type == tokenize.NAME
                    and token.string.lower() == word
                    for token, word in zip(candidate, words)
                ):
                    continue

                if any(
                    candidate[i].start[0] != candidate[i - 1].end[0]
                    or candidate[i].start[1] <= candidate[i - 1].end[1]
                    for i in range(1, count)
                ):
                    continue

                matched = (function_id, count)
                break

        if matched:
            function_id, count = matched
            first = tokens[index]
            last = tokens[index + count - 1]

            normalized.append(
                first._replace(
                    string=function_id,
                    end=last.end
                )
            )

            index += count
        else:
            normalized.append(tokens[index])
            index += 1

    return tokenize.untokenize(normalized)


# Evaluate only safe literals, session variables, and registered function calls
def safe_evaluate(node, session):
    if isinstance(node, ast.Constant):
        if type(node.value) in (str, int, float):
            return node.value

        raise ValueError("Unsupported literal type.")

    if isinstance(node, ast.Name):
        if node.id in session:
            return session[node.id]

        raise NameError(f"Unknown name: {node.id}")

    if isinstance(node, ast.List):
        return [safe_evaluate(item, session) for item in node.elts]

    if isinstance(node, ast.Tuple):
        return tuple(safe_evaluate(item, session) for item in node.elts)

    if isinstance(node, ast.UnaryOp) and isinstance(
        node.op, (ast.USub, ast.UAdd)
    ):
        value = safe_evaluate(node.operand, session)

        if type(value) not in (int, float):
            raise ValueError("Unary signs require a number.")

        return -value if isinstance(node.op, ast.USub) else value

    if isinstance(node, ast.Call):
        if not isinstance(node.func, ast.Name):
            raise ValueError("Only registered functions can be called.")

        function = FUNCTION_IDS.get(node.func.id)

        if function is None:
            raise NameError(f"Unknown function: {node.func.id}")

        if node.keywords:
            raise ValueError("Only positional arguments are supported.")

        arguments = [
            safe_evaluate(argument, session)
            for argument in node.args
        ]

        return function(*arguments)

    raise ValueError("Unsupported expression.")


# Evaluate an expression using the registered functions and session variables
def evaluate_expression(expression, session):
    normalized = normalize_function_names(expression)
    tree = ast.parse(normalized, mode="eval")
    return safe_evaluate(tree.body, session)


# Display registered functions and built-in commands
def show_help(name=None):
    if name:
        key = name.lower().replace("_", " ")
        function_id = FUNCTION_ALIASES.get(key)

        if function_id is not None:
            function = FUNCTION_IDS[function_id]
            print(f"{name}{inspect.signature(function)}")
            print(inspect.getdoc(function) or "No docstring available.")
            return

        descriptions = {
            "help": "Display available commands or function documentation.",
            "ls": "List session variables.",
            "set": "Assign an expression to a session variable.",
            "quit": "Exit the REPL.",
            "fasta": "Summarize a FASTA file.",
            "translate": "Translate a DNA sequence.",
            "digest": "Digest DNA using a restriction enzyme.",
            "pdp-brute": "Solve PDP using brute force.",
            "pdp-bb": "Solve PDP using branch and bound.",
            "motif-score": "Calculate motif profile, consensus, and score.",
            "greedy-motif": "Search for motifs using the greedy algorithm.",
            "brute-motif": "Search for motifs using brute force.",
            "median-brute": "Find a median string using brute force.",
            "median-bb": "Find a median string using branch and bound.",
            "nearest-windows": "Find nearest DNA windows.",
            "reverse": "Reverse a section of a permutation.",
            "reversal-sort": "Sort a permutation using reversals.",
            "bfs-distance": "Calculate exact reversal distance using BFS.",
            "pancake-sort": "Sort a permutation using pancake sorting.",
            "report": "Run the complete BioKit pipeline."
        }

        description = descriptions.get(key)

        if description:
            print(f"{name}: {description}")
        else:
            print(f"Unknown command or function: {name}")

        return

    print("Built-in commands:")
    print("  help                 List all registered commands")
    print("  help <name>          Show function signature and documentation")
    print("  ls                   List session variables")
    print("  set name = expr      Assign an expression to a variable")
    print("  quit                 Exit the REPL")

    print("\nDirect function calls:")
    for name, function in FUNCTIONS.items():
        print(f"  {name}{inspect.signature(function)}")

    print("\nExisting BioKit commands:")
    print("  fasta <file_path>")
    print("  translate <DNA_sequence>")
    print("  digest <DNA_sequence> <enzyme> [cut_offset]")
    print("  pdp-brute <distances>")
    print("  pdp-bb <distances>")
    print("  motif-score <motif1> <motif2> ...")
    print("  greedy-motif <l> <DNA1> <DNA2> ...")
    print("  brute-motif <l> <DNA1> <DNA2> ...")
    print("  median-brute <l> <DNA1> <DNA2> ...")
    print("  median-bb <l> <DNA1> <DNA2> ...")
    print("  nearest-windows <pattern> <DNA1> <DNA2> ...")
    print("  reverse <p1> <p2> ... <i> <j>")
    print("  reversal-sort <permutation>")
    print("  bfs-distance <permutation>")
    print("  pancake-sort <permutation>")
    print("  report <fasta_file> <enzyme> [cut_offset] [motif_len] [window]")


# Run the interactive BioKit command loop
def main():
    session = {}

    print("BioKit Interactive REPL")
    print("-----------------------")
    print("Available commands:")
    print("1 - fasta <file_path>")
    print("2 - translate <DNA_sequence>")
    print("3 - digest <DNA_sequence> <enzyme> [cut_offset]")
    print("4 - pdp-brute <distances>")
    print("5 - pdp-bb <distances>")
    print("6 - motif-score <motif1> <motif2> ...")
    print("7 - greedy-motif <l> <DNA1> <DNA2> ...")
    print("8 - brute-motif <l> <DNA1> <DNA2> ...")
    print("9 - median-brute <l> <DNA1> <DNA2> ...")
    print("10 - median-bb <l> <DNA1> <DNA2> ...")
    print("11 - nearest-windows <pattern> <DNA1> <DNA2> ...")
    print("12 - reverse <p1> <p2> ... <i> <j>")
    print("13 - reversal-sort <permutation>")
    print("14 - bfs-distance <permutation>")
    print("15 - pancake-sort <permutation>")
    print("16 - report <fasta_file> <enzyme> [cut_offset] [motif_len] [window]")
    print("17 - exit")
    print("-----------------------")

    while True:
        try:
            command = input("BioKit> ").strip()

            if not command:
                continue

            if command.lower() in ("exit", "quit"):
                print("Goodbye!")
                break

            parts = command.split()
            action = parts[0].lower()

            if action == "help":
                if len(parts) == 1:
                    show_help()
                else:
                    show_help(" ".join(parts[1:]))
                continue

            if action == "ls":
                if session:
                    for variable in sorted(session):
                        print(variable)
                else:
                    print("No session variables.")
                continue

            assignment = re.fullmatch(
                r"(?:set\s+)?([A-Za-z_]\w*)\s*=\s*(.+)",
                command
            )

            if assignment:
                variable = assignment.group(1)
                expression = assignment.group(2)

                try:
                    value = evaluate_expression(expression, session)
                    session[variable] = value
                    print(f"{variable} = {value!r}")
                except (ValueError, TypeError, NameError, SyntaxError) as error:
                    print(f"Error: {error}")

                continue

            # Try a registered function call before legacy commands
            try:
                normalized = normalize_function_names(command)
                tree = ast.parse(normalized, mode="eval")

                if isinstance(tree.body, ast.Call):
                    try:
                        result = safe_evaluate(tree.body, session)
                        print(result)
                    except NameError as error:
                        message = str(error)

                        if message.startswith("Unknown function:"):
                            function_name = message.split(":", 1)[1].strip()
                            print(
                                f"error: unknown command '{function_name}'. "
                                "try 'help'."
                            )
                        else:
                            print(f"Error: {error}")
                    except (ValueError, TypeError, KeyError) as error:
                        print(f"Error: {error}")

                    continue

            except SyntaxError:
                pass

            if action == "fasta":
                if len(parts) != 2:
                    print("Usage: fasta <file_path>")
                    continue

                path = Path(parts[1])

                if not path.is_file():
                    print("File not found.")
                    continue

                records = lab1.parse_fasta(
                    path.read_text(encoding="utf-8")
                )

                for name, sequence in records.items():
                    gc = lab1.gc_content(sequence)
                    print(f"{name}: length={len(sequence)}, GC={gc:.3f}")

                continue

            if action == "translate":
                if len(parts) != 2:
                    print("Usage: translate <DNA_sequence>")
                    continue

                protein = lab2.translate(parts[1])
                print(f"Protein: {protein}")
                continue

            if action == "digest":
                if len(parts) not in (3, 4):
                    print("Usage: digest <DNA_sequence> <enzyme> [cut_offset]")
                    continue

                sequence = parts[1]
                enzyme = parts[2].upper()
                cut_offset = int(parts[3]) if len(parts) == 4 else 1

                fragments = lab2.digest(sequence, enzyme, cut_offset)

                print(f"Fragments: {fragments}")
                print(f"Fragment lengths: {[len(f) for f in fragments]}")
                continue

            if action == "pdp-brute":
                if len(parts) < 2:
                    print("Usage: pdp-brute <distances>")
                    continue

                distances = parse_ints(parts[1:])
                solutions = lab3.brute_force_pdp(distances)

                mirrors = sorted({
                    tuple(lab3.mirror(solution))
                    for solution in solutions
                })

                print(f"Distances: {sorted(distances)}")
                print(f"Solutions: {solutions}")
                print(f"Mirror solutions: {mirrors}")
                continue

            if action == "pdp-bb":
                if len(parts) < 2:
                    print("Usage: pdp-bb <distances>")
                    continue

                distances = parse_ints(parts[1:])
                solutions, stats = lab4.partial_digest(distances)

                print(f"Distances: {sorted(distances)}")
                print(f"Solutions: {solutions}")
                print(f"Recursive calls: {stats['calls']}")
                print(f"Candidates tested: {stats['tested']}")
                continue

            if action == "motif-score":
                if len(parts) < 3:
                    print("Usage: motif-score <motif1> <motif2> ...")
                    continue

                motifs = [motif.upper() for motif in parts[1:]]

                motif_profile = lab5.profile(motifs)
                motif_consensus = lab5.consensus(motifs)
                motif_score = lab5.score(motifs)

                information = [
                    lab5.info_content([
                        sum(1 for motif in motifs if motif[i] == base)
                        for base in "ACGT"
                    ])
                    for i in range(len(motifs[0]))
                ]

                print(f"Motifs: {motifs}")
                print(f"Profile: {motif_profile}")
                print(f"Consensus: {motif_consensus}")
                print(f"Score: {motif_score}")
                print(f"Information content: {information}")
                continue

            if action == "greedy-motif":
                if len(parts) < 4:
                    print("Usage: greedy-motif <l> <DNA1> <DNA2> ...")
                    continue

                motif_length = int(parts[1])
                dna = [sequence.upper() for sequence in parts[2:]]

                motifs = lab5.greedy_motif_search(dna, motif_length)

                print(f"Motifs: {motifs}")
                print(f"Consensus: {lab5.consensus(motifs)}")
                print(f"Score: {lab5.score(motifs)}")
                continue

            if action == "brute-motif":
                if len(parts) < 4:
                    print("Usage: brute-motif <l> <DNA1> <DNA2> ...")
                    continue

                motif_length = int(parts[1])
                dna = [sequence.upper() for sequence in parts[2:]]

                starts, best_score = lab5.brute_force_motif(dna, motif_length)

                motifs = [
                    sequence[start:start + motif_length]
                    for sequence, start in zip(dna, starts)
                ]

                print(f"Start positions: {starts}")
                print(f"Motifs: {motifs}")
                print(f"Consensus: {lab5.consensus(motifs)}")
                print(f"Score: {best_score}")
                continue

            if action == "median-brute":
                if len(parts) < 4:
                    print("Usage: median-brute <l> <DNA1> <DNA2> ...")
                    continue

                motif_length = int(parts[1])
                dna = [sequence.upper() for sequence in parts[2:]]

                pattern, distance = lab6.brute_force_median(dna, motif_length)

                print(f"Median string: {pattern}")
                print(f"Total distance: {distance}")
                continue

            if action == "median-bb":
                if len(parts) < 4:
                    print("Usage: median-bb <l> <DNA1> <DNA2> ...")
                    continue

                motif_length = int(parts[1])
                dna = [sequence.upper() for sequence in parts[2:]]

                pattern, distance, vertices, leaves = lab6.median_string_bb(
                    dna, motif_length
                )

                print(f"Median string: {pattern}")
                print(f"Total distance: {distance}")
                print(f"Vertices visited: {vertices}")
                print(f"Leaves examined: {leaves}")
                continue

            if action == "nearest-windows":
                if len(parts) < 3:
                    print("Usage: nearest-windows <pattern> <DNA1> <DNA2> ...")
                    continue

                pattern = parts[1].upper()
                dna = [sequence.upper() for sequence in parts[2:]]

                positions = lab6.nearest_windows(pattern, dna)

                print(f"Pattern: {pattern}")
                print(f"Nearest window positions: {positions}")
                continue

            if action == "reverse":
                if len(parts) < 5:
                    print("Usage: reverse <p1> <p2> ... <i> <j>")
                    continue

                permutation = tuple(parse_ints(parts[1:-2]))
                i = int(parts[-2])
                j = int(parts[-1])

                result = lab7.reverse(permutation, i, j)

                print(f"Original: {permutation}")
                print(f"Reversed: {result}")
                continue

            if action == "reversal-sort":
                if len(parts) < 2:
                    print("Usage: reversal-sort <permutation>")
                    continue

                permutation = tuple(parse_ints(parts[1:]))
                steps = lab7.simple_reversal_sort(permutation)

                print(f"Original: {permutation}")

                for number, (positions, result) in enumerate(steps, 1):
                    print(f"Step {number}: reverse{positions} -> {result}")

                print(f"Total steps: {len(steps)}")
                continue

            if action == "bfs-distance":
                if len(parts) < 2:
                    print("Usage: bfs-distance <permutation>")
                    continue

                permutation = tuple(parse_ints(parts[1:]))

                if len(permutation) > 8:
                    print("BFS is limited to permutations of size 8.")
                    continue

                distances = lab7.bfs_distances(len(permutation))
                distance = distances.get(permutation)

                if distance is None:
                    print("Permutation not found.")
                else:
                    print(f"Permutation: {permutation}")
                    print(f"BFS distance: {distance}")

                continue

            if action == "pancake-sort":
                if len(parts) < 2:
                    print("Usage: pancake-sort <permutation>")
                    continue

                permutation = tuple(parse_ints(parts[1:]))
                flips = lab7.pancake_sort(permutation)

                print(f"Original: {permutation}")
                print(f"Flips: {flips}")
                print(f"Number of flips: {len(flips)}")
                continue

            if action == "report":
                if len(parts) < 3 or len(parts) > 6:
                    print(
                        "Usage: report "
                        "<fasta_file> <enzyme> [cut_offset] [motif_len] [window]"
                    )
                    continue

                path = Path(parts[1])

                if not path.is_file():
                    print("File not found.")
                    continue

                fasta_text = path.read_text(encoding="utf-8")
                enzyme = parts[2].upper()
                cut_offset = int(parts[3]) if len(parts) >= 4 else 1
                motif_len = int(parts[4]) if len(parts) >= 5 else 4
                window = int(parts[5]) if len(parts) >= 6 else 20

                report_text = run_pipeline(
                    fasta_text,
                    enzyme,
                    cut_offset=cut_offset,
                    motif_len=motif_len,
                    window=window,
                    input_label=path.as_posix()
                )

                Path("report.txt").write_text(report_text, encoding="utf-8")

                print(report_text)
                print("\nReport saved to report.txt")
                continue

            print(
                f"error: unknown command '{action}'. try 'help'."
            )

        except (ValueError, TypeError, KeyError, IndexError) as error:
            print(f"Error: {error}")

        except (KeyboardInterrupt, EOFError):
            print("\nGoodbye!")
            break


if __name__ == "__main__":
    main()
