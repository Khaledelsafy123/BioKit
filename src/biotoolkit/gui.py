
"""Modern Tkinter desktop interface for the BioKit toolkit."""

from pathlib import Path
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from . import lab1_dna as lab1
from . import lab2_ops as lab2
from . import lab3_pdp_brute as lab3
from . import lab4_pdp_bb as lab4
from . import lab5_motif_score as lab5
from . import lab6_motif_search as lab6
from . import lab7_rearrangements as lab7
from .pipeline import run_pipeline


# Application theme.
BG = "#0B1120"
SIDEBAR = "#0F192B"
PANEL = "#142239"
PANEL_LIGHT = "#1A2B45"
INPUT_BG = "#091321"
BLUE = "#3B82F6"
BLUE_HOVER = "#2563EB"
TEXT = "#F1F5F9"
MUTED = "#94A3B8"
BORDER = "#263954"
SUCCESS = "#34D399"
DANGER = "#F87171"


# Each field is (label, key, type, default).
OPERATIONS = {
    "1 - DNA": {
        "Complement": (lab1.complement, [
            ("DNA sequence", "sequence", "text", "ATGCGT")]),
        "Reverse complement": (lab1.reverse_complement, [
            ("DNA sequence", "sequence", "text", "ATGCGT")]),
        "GC content": (lab1.gc_content, [
            ("DNA sequence", "sequence", "text", "ATGCGT")]),
        "Hydrogen bonds": (lab1.hydrogen_bonds, [
            ("DNA sequence", "sequence", "text", "ATGCGT")]),
        "Palindromic site": (lab1.is_palindromic_site, [
            ("DNA sequence", "sequence", "text", "GAATTC")]),
        "Find restriction sites": (lab1.find_sites, [
            ("DNA sequence", "sequence", "text", "AAGAATTCTT"),
            ("Pattern", "pattern", "text", "GAATTC")]),
        "Most GC-rich window": (lab1.most_gc_rich_window, [
            ("DNA sequence", "sequence", "text", "ATGCGCGTAA"),
            ("Window size", "window_size", "int", "4")]),
        "Parse FASTA text": (lab1.parse_fasta, [
            ("FASTA text", "text", "multiline",
             ">seq1\nATGCGT\n>seq2\nGGCCTA")]),
        "Storage estimate": (lab1.storage_mb, [
            ("Number of bases", "n_bases", "int", "1000000"),
            ("Bits per base", "bits", "int", "2")]),
    },

    "2 - DNA Processing": {
        "Transcribe DNA": (lab2.transcribe, [
            ("DNA sequence", "dna", "text", "ATGCGT")]),
        "Translate RNA": (lab2.translate, [
            ("mRNA sequence", "mrna", "text", "AUGGCCUAA")]),
        "Classify mutation": (lab2.classify, [
            ("Original sequence", "orig", "text", "ATGGCC"),
            ("Mutated sequence", "mut", "text", "ATGGCT")]),
        "PCR copies": (lab2.pcr_copies, [
            ("Cycles", "cycles", "int", "10"),
            ("Efficiency (0–1)", "efficiency", "float", "1.0")]),
        "Cycles needed": (lab2.cycles_needed, [
            ("Target copies", "target", "float", "1000"),
            ("Efficiency (0–1)", "efficiency", "float", "1.0")]),
        "Restriction digest": (lab2.digest, [
            ("DNA sequence", "seq", "text", "AAGAATTCTT"),
            ("Enzyme site", "site", "text", "GAATTC"),
            ("Cut offset", "cut_offset", "int", "1")]),
        "Sequential copying": (lab2.copy_sequential, [
            ("Sequence", "s", "text", "ATGC"),
            ("Cycles", "n", "int", "3")]),
        "Doubling copying": (lab2.copy_doubling, [
            ("Sequence", "s", "text", "ATGC"),
            ("Cycles", "n", "int", "3")]),
    },

    "3 - Brute Force PDP": {
        "Brute-force PDP": (lab3.brute_force_pdp, [
            ("Distance multiset", "L", "ints", "2, 4, 7, 2, 5, 3")]),
        "Pairwise distance multiset": (lab3.delta_multiset, [
            ("Point positions", "X", "ints", "0, 2, 4, 7")]),
        "Number of points": (lab3.n_from_len, [
            ("Number of distances", "m", "int", "6")]),
        "Mirror point set": (lab3.mirror, [
            ("Point positions", "X", "ints", "0, 2, 4, 7")]),
    },

    "4 - Branch & Bound PDP": {
        "Partial digest": (lab4.partial_digest, [
            ("Distance multiset", "L", "ints", "2, 4, 7, 2, 5, 3")]),
        "Simplified PDP": (lab4.spdp, [
            ("Gamma values", "gamma", "ints", "1, 2, 3, 4"),
            ("Lambda values", "lam", "ints", "1, 1, 1, 1, 1")]),
    },

    "5 - Motif Scoring": {
        "Profile matrix": (lab5.profile, [
            ("Motifs (one per line)", "motifs", "strings",
             "ATG\nAAG\nACG")]),
        "Consensus sequence": (lab5.consensus, [
            ("Motifs (one per line)", "motifs", "strings",
             "ATG\nAAG\nACG")]),
        "Motif score": (lab5.score, [
            ("Motifs (one per line)", "motifs", "strings",
             "ATG\nAAG\nACG")]),
        "Greedy motif search": (lab5.greedy_motif_search, [
            ("DNA sequences (one per line)", "dna", "strings",
             "AAATTG\nAATTTG\nACGTTG"),
            ("Motif length", "l", "int", "3")]),
        "Brute-force motif search": (lab5.brute_force_motif, [
            ("DNA sequences (one per line)", "dna", "strings",
             "AAATTG\nAATTTG\nACGTTG"),
            ("Motif length", "l", "int", "3")]),
        "Consensus score at positions": (lab5.consensus_score, [
            ("DNA sequences (one per line)", "dna", "strings",
             "AAATTG\nAATTTG"),
            ("1-based start positions", "starts", "ints", "1, 2"),
            ("Motif length", "l", "int", "3")]),
        "Information content": (lab5.info_content, [
            ("A, C, G, T counts", "counts", "ints", "3, 1, 0, 0")]),
    },

    "6 - Motif Search": {
        "Hamming distance": (lab6.hamming, [
            ("First string", "a", "text", "ATGC"),
            ("Second string", "b", "text", "ATCC")]),
        "Total distance": (lab6.total_distance, [
            ("Pattern", "w", "text", "ATG"),
            ("DNA sequences (one per line)", "dna", "strings",
             "AAATGC\nCCATGA\nTTATGT")]),
        "Brute-force median string": (lab6.brute_force_median, [
            ("DNA sequences (one per line)", "dna", "strings",
             "AAATGC\nCCATGA\nTTATGT"),
            ("Pattern length", "l", "int", "2")]),
        "Nearest windows": (lab6.nearest_windows, [
            ("Pattern", "v", "text", "ATG"),
            ("DNA sequences (one per line)", "dna", "strings",
             "AAATGC\nCCATGA\nTTATGT")]),
        "Median string (branch and bound)": (lab6.median_string_bb, [
            ("DNA sequences (one per line)", "dna", "strings",
             "AAATGC\nCCATGA\nTTATGT"),
            ("Pattern length", "l", "int", "2")]),
    },

    "7 - Genome Rearrangements": {
        "Validate permutation": (lab7.validate_permutation, [
            ("Permutation", "p", "ints", "3, 1, 4, 2")]),
        "Reverse segment": (lab7.reverse, [
            ("Permutation", "p", "ints", "3, 1, 4, 2"),
            ("Start position (1-based)", "i", "int", "1"),
            ("End position (1-based)", "j", "int", "3")]),
        "Simple reversal sort": (lab7.simple_reversal_sort, [
            ("Permutation", "p", "ints", "3, 1, 4, 2")]),
        "BFS reversal distances": (lab7.bfs_distances, [
            ("Permutation size n", "n", "int", "4"),
            ("Prefix reversals only", "prefix_only", "bool", "false")]),
        "Pancake sort": (lab7.pancake_sort, [
            ("Permutation", "p", "ints", "3, 1, 4, 2")]),
    },
}


# Convert input text into the argument type expected by an algorithm.
def parse_value(raw, field_type):
    value = raw.strip()

    if field_type == "int":
        return int(value)
    if field_type == "float":
        return float(value)
    if field_type == "bool":
        return value.lower() in {"true", "1", "yes", "y"}
    if field_type in {"ints", "strings"}:
        parts = [
            part.strip()
            for part in value.replace(",", "\n").splitlines()
            if part.strip()
        ]
        return [int(part) for part in parts] if field_type == "ints" else parts

    return raw if field_type == "multiline" else value


class BioKitGUI:
    """Main BioKit desktop application."""

    def __init__(self, root):
        self.root = root
        self.root.title("BioKit | Bioinformatics Toolkit")
        self.root.geometry("1250x820")
        self.root.minsize(1050, 700)
        self.root.configure(bg=BG)

        self.current_page = None
        self.nav_buttons = {}
        self.current_report = ""

        self._configure_styles()
        self._build_layout()
        self.show_dashboard()

    # Configure the application styles.
    def _configure_styles(self):
        style = ttk.Style()
        style.theme_use("clam")

        style.configure(
            "Bio.TCombobox",
            fieldbackground=INPUT_BG,
            background=PANEL_LIGHT,
            foreground=TEXT,
            arrowcolor=MUTED,
            borderwidth=0,
            padding=10
        )
        style.map(
            "Bio.TCombobox",
            fieldbackground=[("readonly", INPUT_BG)],
            foreground=[("readonly", TEXT)]
        )

        style.configure(
            "Bio.Vertical.TScrollbar",
            background=PANEL_LIGHT,
            troughcolor=BG,
            bordercolor=BG,
            arrowcolor=MUTED
        )

    # Build the persistent sidebar and main content area.
    def _build_layout(self):
        self.sidebar = tk.Frame(self.root, bg=SIDEBAR, width=245)
        self.sidebar.pack(side="left", fill="y")
        self.sidebar.pack_propagate(False)

        self.content = tk.Frame(self.root, bg=BG)
        self.content.pack(side="left", fill="both", expand=True)

        self._build_sidebar()

    # Build sidebar navigation.
    def _build_sidebar(self):
        brand = tk.Frame(self.sidebar, bg=SIDEBAR, padx=22, pady=25)
        brand.pack(fill="x")

        logo = tk.Label(
            brand,
            text="B",
            bg=BLUE,
            fg="white",
            font=("Segoe UI", 19, "bold"),
            width=2,
            height=1
        )
        logo.pack(side="left", padx=(0, 11))

        brand_text = tk.Frame(brand, bg=SIDEBAR)
        brand_text.pack(side="left")

        tk.Label(
            brand_text,
            text="BioKit",
            bg=SIDEBAR,
            fg=TEXT,
            font=("Segoe UI", 19, "bold")
        ).pack(anchor="w")

        tk.Label(
            brand_text,
            text="BIOINFORMATICS TOOLKIT",
            bg=SIDEBAR,
            fg=MUTED,
            font=("Segoe UI", 7, "bold")
        ).pack(anchor="w")

        self._sidebar_section("WORKSPACE")

        self._add_nav_button(
            "Overview",
            "dashboard",
            self.show_dashboard
        )

        self._sidebar_section("ALGORITHMS")

        for section in OPERATIONS:
            self._add_nav_button(
                section,
                section,
                lambda name=section: self.show_lab(name)
            )

        self._sidebar_section("TOOLS")

        self._add_nav_button(
            "Analysis Pipeline",
            "pipeline",
            self.show_pipeline
        )

        spacer = tk.Frame(self.sidebar, bg=SIDEBAR)
        spacer.pack(fill="both", expand=True)

        tk.Frame(
            self.sidebar,
            bg=BORDER,
            height=1
        ).pack(fill="x", padx=18)

        footer = tk.Frame(self.sidebar, bg=SIDEBAR, padx=20, pady=18)
        footer.pack(fill="x")

        tk.Label(
            footer,
            text="BIOKIT DESKTOP",
            bg=SIDEBAR,
            fg=MUTED,
            font=("Segoe UI", 8, "bold")
        ).pack(anchor="w")

        tk.Label(
            footer,
            text="Python Standard Library",
            bg=SIDEBAR,
            fg="#64748B",
            font=("Segoe UI", 8)
        ).pack(anchor="w", pady=(4, 0))

    # Add a sidebar section label.
    def _sidebar_section(self, title):
        tk.Label(
            self.sidebar,
            text=title,
            bg=SIDEBAR,
            fg="#64748B",
            font=("Segoe UI", 8, "bold")
        ).pack(anchor="w", padx=23, pady=(19, 8))

    # Add a navigation button.
    def _add_nav_button(self, label, key, command):
        button = tk.Button(
            self.sidebar,
            text="   " + label,
            command=command,
            anchor="w",
            bg=SIDEBAR,
            fg=MUTED,
            activebackground=PANEL_LIGHT,
            activeforeground=TEXT,
            relief="flat",
            bd=0,
            cursor="hand2",
            font=("Segoe UI", 9),
            padx=12,
            pady=11
        )
        button.pack(fill="x", padx=11, pady=2)
        self.nav_buttons[key] = button

    # Highlight the active sidebar item.
    def _set_active(self, key):
        for name, button in self.nav_buttons.items():
            if name == key:
                button.configure(
                    bg="#1D3A64",
                    fg="#93C5FD",
                    font=("Segoe UI", 9, "bold")
                )
            else:
                button.configure(
                    bg=SIDEBAR,
                    fg=MUTED,
                    font=("Segoe UI", 9)
                )

    # Clear the main content area.
    def _clear_content(self):
        for widget in self.content.winfo_children():
            widget.destroy()

    # Create a standard page heading.
    def _page_header(self, title, subtitle):
        header = tk.Frame(self.content, bg=BG)
        header.pack(fill="x", padx=34, pady=(28, 22))

        tk.Label(
            header,
            text=title,
            bg=BG,
            fg=TEXT,
            font=("Segoe UI", 22, "bold")
        ).pack(anchor="w")

        tk.Label(
            header,
            text=subtitle,
            bg=BG,
            fg=MUTED,
            font=("Segoe UI", 10)
        ).pack(anchor="w", pady=(5, 0))

    # Create a styled panel.
    def _panel(self, parent, padding=20):
        return tk.Frame(
            parent,
            bg=PANEL,
            padx=padding,
            pady=padding,
            highlightthickness=1,
            highlightbackground=BORDER
        )

    # Create a styled button.
    def _button(self, parent, text, command, primary=True):
        return tk.Button(
            parent,
            text=text,
            command=command,
            bg=BLUE if primary else PANEL_LIGHT,
            fg="white" if primary else "#CBD5E1",
            activebackground=BLUE_HOVER if primary else "#263954",
            activeforeground="white",
            relief="flat",
            bd=0,
            cursor="hand2",
            font=("Segoe UI", 9, "bold"),
            padx=18,
            pady=10
        )

    # Create a dashboard statistic card.
    def _stat_card(self, parent, title, value, description):
        card = self._panel(parent, 17)
        card.pack(side="left", fill="both", expand=True, padx=(0, 12))

        tk.Label(
            card,
            text=title.upper(),
            bg=PANEL,
            fg=MUTED,
            font=("Segoe UI", 8, "bold")
        ).pack(anchor="w")

        tk.Label(
            card,
            text=value,
            bg=PANEL,
            fg=TEXT,
            font=("Segoe UI", 25, "bold")
        ).pack(anchor="w", pady=(8, 2))

        tk.Label(
            card,
            text=description,
            bg=PANEL,
            fg=MUTED,
            font=("Segoe UI", 8)
        ).pack(anchor="w")

    # Display the main dashboard.
    def show_dashboard(self):
        self._set_active("dashboard")
        self._clear_content()
        self._page_header(
            "Dashboard",
            "Welcome to BioKit — your bioinformatics algorithms workspace."
        )

        stats = tk.Frame(self.content, bg=BG)
        stats.pack(fill="x", padx=34)

        total_operations = sum(len(items) for items in OPERATIONS.values())

        self._stat_card(
            stats, "Algorithms", str(total_operations),
            "Available operations"
        )
        self._stat_card(
            stats, "Laboratories", str(len(OPERATIONS)),
            "Algorithm categories"
        )
        self._stat_card(
            stats, "Tools", "3",
            "GUI, CLI and REPL"
        )

        section_header = tk.Frame(self.content, bg=BG)
        section_header.pack(fill="x", padx=34, pady=(30, 15))

        tk.Label(
            section_header,
            text="Explore Algorithms",
            bg=BG,
            fg=TEXT,
            font=("Segoe UI", 14, "bold")
        ).pack(side="left")

        tk.Label(
            section_header,
            text="SELECT A CATEGORY",
            bg=BG,
            fg=MUTED,
            font=("Segoe UI", 8, "bold")
        ).pack(side="right")

        cards_container = tk.Frame(self.content, bg=BG)
        cards_container.pack(fill="both", expand=True, padx=34, pady=(0, 25))

        descriptions = {
            "1 - DNA": "Sequence analysis and DNA operations.",
            "2 - DNA Processing": "Transcription, translation and PCR.",
            "3 - Brute Force PDP": "Brute-force partial digest problem.",
            "4 - Branch & Bound PDP": "Optimized partial digest algorithms.",
            "5 - Motif Scoring": "Profiles, consensus and motif scoring.",
            "6 - Motif Search": "Search and identify DNA motifs.",
            "7 - Genome Rearrangements": "Permutation and reversal algorithms."
        }

        sections = list(OPERATIONS.items())

        for index, (name, operations) in enumerate(sections):
            row = index // 2
            column = index % 2

            card = tk.Frame(
                cards_container,
                bg=PANEL,
                padx=19,
                pady=16,
                highlightthickness=1,
                highlightbackground=BORDER,
                cursor="hand2"
            )
            card.grid(
                row=row,
                column=column,
                sticky="nsew",
                padx=(0, 12) if column == 0 else (0, 0),
                pady=(0, 12)
            )

            tk.Label(
                card,
                text=f"{index + 1:02d}",
                bg=PANEL_LIGHT,
                fg="#60A5FA",
                font=("Segoe UI", 10, "bold"),
                padx=10,
                pady=6
            ).pack(anchor="w")

            tk.Label(
                card,
                text=name,
                bg=PANEL,
                fg=TEXT,
                font=("Segoe UI", 12, "bold")
            ).pack(anchor="w", pady=(12, 4))

            tk.Label(
                card,
                text=descriptions[name],
                bg=PANEL,
                fg=MUTED,
                font=("Segoe UI", 9),
                wraplength=360,
                justify="left"
            ).pack(anchor="w")

            tk.Label(
                card,
                text=f"{len(operations)} algorithms   →",
                bg=PANEL,
                fg="#60A5FA",
                font=("Segoe UI", 9, "bold")
            ).pack(anchor="w", pady=(13, 0))

            callback = lambda n=name: self.show_lab(n)

            for widget in card.winfo_children():
                widget.bind("<Button-1>", lambda event, cb=callback: cb())

            card.bind("<Button-1>", lambda event, cb=callback: cb())

        cards_container.grid_columnconfigure(0, weight=1)
        cards_container.grid_columnconfigure(1, weight=1)

    # Display one algorithm category and its operations.
    def show_lab(self, section):
        self._set_active(section)
        self._clear_content()

        operations = OPERATIONS[section]

        self._page_header(
            section,
            f"Explore and execute algorithms in {section}."
        )

        body = tk.Frame(self.content, bg=BG)
        body.pack(fill="both", expand=True, padx=34, pady=(0, 25))

        selector_panel = self._panel(body)
        selector_panel.pack(fill="x")

        tk.Label(
            selector_panel,
            text="SELECT ALGORITHM",
            bg=PANEL,
            fg=MUTED,
            font=("Segoe UI", 8, "bold")
        ).pack(anchor="w", pady=(0, 9))

        selector = ttk.Combobox(
            selector_panel,
            values=list(operations.keys()),
            state="readonly",
            style="Bio.TCombobox",
            font=("Segoe UI", 10)
        )
        selector.pack(fill="x")
        selector.current(0)

        workspace = tk.Frame(body, bg=BG)
        workspace.pack(fill="both", expand=True, pady=(15, 0))

        input_panel = self._panel(workspace)
        input_panel.pack(side="left", fill="both", expand=True, padx=(0, 12))

        output_panel = self._panel(workspace)
        output_panel.pack(side="left", fill="both", expand=True)

        tk.Label(
            input_panel,
            text="Algorithm Inputs",
            bg=PANEL,
            fg=TEXT,
            font=("Segoe UI", 13, "bold")
        ).pack(anchor="w")

        tk.Label(
            input_panel,
            text="Enter the required values below.",
            bg=PANEL,
            fg=MUTED,
            font=("Segoe UI", 9)
        ).pack(anchor="w", pady=(4, 15))

        fields_frame = tk.Frame(input_panel, bg=PANEL)
        fields_frame.pack(fill="both", expand=True)

        field_widgets = {}

        def render_fields(_event=None):
            for child in fields_frame.winfo_children():
                child.destroy()

            field_widgets.clear()
            _, fields = operations[selector.get()]

            for label, key, field_type, default in fields:
                field_box = tk.Frame(fields_frame, bg=PANEL)
                field_box.pack(fill="x", pady=(0, 12))

                tk.Label(
                    field_box,
                    text=label,
                    bg=PANEL,
                    fg="#CBD5E1",
                    font=("Segoe UI", 9, "bold")
                ).pack(anchor="w", pady=(0, 6))

                if field_type == "multiline":
                    widget = tk.Text(
                        field_box,
                        height=5,
                        bg=INPUT_BG,
                        fg=TEXT,
                        insertbackground="white",
                        relief="flat",
                        wrap="word",
                        font=("Consolas", 10),
                        padx=10,
                        pady=9
                    )
                    widget.insert("1.0", default)
                else:
                    widget = tk.Entry(
                        field_box,
                        bg=INPUT_BG,
                        fg=TEXT,
                        insertbackground="white",
                        relief="flat",
                        font=("Segoe UI", 10)
                    )
                    widget.insert(0, default)

                widget.pack(fill="x", ipady=9)
                field_widgets[key] = (widget, field_type)

            fields_frame.update_idletasks()

        tk.Label(
            output_panel,
            text="Execution Results",
            bg=PANEL,
            fg=TEXT,
            font=("Segoe UI", 13, "bold")
        ).pack(anchor="w")

        tk.Label(
            output_panel,
            text="Algorithm output will appear here.",
            bg=PANEL,
            fg=MUTED,
            font=("Segoe UI", 9)
        ).pack(anchor="w", pady=(4, 15))

        output = tk.Text(
            output_panel,
            bg=INPUT_BG,
            fg=TEXT,
            insertbackground="white",
            relief="flat",
            wrap="word",
            font=("Consolas", 10),
            padx=12,
            pady=12
        )
        output.pack(fill="both", expand=True)
        output.insert("1.0", "Waiting for execution...")
        output.configure(state="disabled")

        def run_operation():
            try:
                function, fields = operations[selector.get()]
                arguments = []

                for _label, key, field_type, _default in fields:
                    widget, actual_type = field_widgets[key]

                    raw = (
                        widget.get("1.0", "end-1c")
                        if isinstance(widget, tk.Text)
                        else widget.get()
                    )

                    arguments.append(parse_value(raw, actual_type))

                result = function(*arguments)
                self._show_output(output, result)

            except Exception as error:
                self._show_output(
                    output,
                    f"{type(error).__name__}: {error}",
                    is_error=True
                )

        def clear_inputs():
            render_fields()
            self._show_output(output, "Waiting for execution...")

        selector.bind("<<ComboboxSelected>>", render_fields)
        render_fields()

        actions = tk.Frame(input_panel, bg=PANEL)
        actions.pack(fill="x", pady=(15, 0))

        self._button(
            actions,
            "Run Algorithm",
            run_operation
        ).pack(side="left")

        self._button(
            actions,
            "Reset",
            clear_inputs,
            primary=False
        ).pack(side="left", padx=(9, 0))

        output_actions = tk.Frame(output_panel, bg=PANEL)
        output_actions.pack(fill="x", pady=(12, 0))

        self._button(
            output_actions,
            "Copy Results",
            lambda: self._copy_output(output),
            primary=False
        ).pack(side="left")

        self._button(
            output_actions,
            "Clear",
            lambda: self._show_output(output, ""),
            primary=False
        ).pack(side="left", padx=(9, 0))

    # Copy output text to the clipboard.
    def _copy_output(self, widget):
        value = widget.get("1.0", "end-1c")

        if not value.strip():
            return

        self.root.clipboard_clear()
        self.root.clipboard_append(value)
        self.root.update()

    # Build the integrated pipeline page.
    def show_pipeline(self):
        self._set_active("pipeline")
        self._clear_content()

        self._page_header(
            "Analysis Pipeline",
            "Generate an integrated bioinformatics analysis report."
        )

        body = tk.Frame(self.content, bg=BG)
        body.pack(fill="both", expand=True, padx=34, pady=(0, 25))

        settings = self._panel(body)
        settings.pack(fill="x")

        tk.Label(
            settings,
            text="Pipeline Configuration",
            bg=PANEL,
            fg=TEXT,
            font=("Segoe UI", 13, "bold")
        ).pack(anchor="w")

        tk.Label(
            settings,
            text="Choose a FASTA file and configure your analysis.",
            bg=PANEL,
            fg=MUTED,
            font=("Segoe UI", 9)
        ).pack(anchor="w", pady=(4, 16))

        self.pipeline_path = tk.StringVar()
        self.pipeline_enzyme = tk.StringVar(value="GAATTC")
        self.pipeline_offset = tk.StringVar(value="1")
        self.pipeline_motif = tk.StringVar(value="4")
        self.pipeline_window = tk.StringVar(value="20")

        self._add_file_field(settings, "FASTA File", self.pipeline_path)
        self._add_entry_field(settings, "Restriction Enzyme", self.pipeline_enzyme)
        self._add_entry_field(settings, "Cut Offset", self.pipeline_offset)
        self._add_entry_field(settings, "Motif Length", self.pipeline_motif)
        self._add_entry_field(settings, "Window Size", self.pipeline_window)

        actions = tk.Frame(settings, bg=PANEL)
        actions.pack(fill="x", pady=(16, 0))

        self._button(
            actions,
            "Generate Report",
            self._run_pipeline
        ).pack(side="left")

        self._button(
            actions,
            "Export Report",
            self._save_report,
            primary=False
        ).pack(side="left", padx=(9, 0))

        report_panel = self._panel(body)
        report_panel.pack(fill="both", expand=True, pady=(16, 0))

        tk.Label(
            report_panel,
            text="Analysis Report",
            bg=PANEL,
            fg=TEXT,
            font=("Segoe UI", 13, "bold")
        ).pack(anchor="w", pady=(0, 12))

        self.pipeline_output = tk.Text(
            report_panel,
            bg=INPUT_BG,
            fg=TEXT,
            insertbackground="white",
            relief="flat",
            wrap="word",
            font=("Consolas", 9),
            padx=12,
            pady=12
        )
        self.pipeline_output.pack(fill="both", expand=True)

        self._show_output(
            self.pipeline_output,
            "Select a FASTA file and generate a report."
        )

        self.current_report = ""

    # Add a labeled entry field to the pipeline.
    def _add_entry_field(self, parent, label, variable):
        row = tk.Frame(parent, bg=PANEL)
        row.pack(fill="x", pady=5)

        tk.Label(
            row,
            text=label,
            width=21,
            anchor="w",
            bg=PANEL,
            fg="#CBD5E1",
            font=("Segoe UI", 9, "bold")
        ).pack(side="left")

        tk.Entry(
            row,
            textvariable=variable,
            bg=INPUT_BG,
            fg=TEXT,
            insertbackground="white",
            relief="flat",
            font=("Segoe UI", 10)
        ).pack(side="left", fill="x", expand=True, ipady=9)

    # Add a FASTA file selector.
    def _add_file_field(self, parent, label, variable):
        row = tk.Frame(parent, bg=PANEL)
        row.pack(fill="x", pady=5)

        tk.Label(
            row,
            text=label,
            width=21,
            anchor="w",
            bg=PANEL,
            fg="#CBD5E1",
            font=("Segoe UI", 9, "bold")
        ).pack(side="left")

        tk.Entry(
            row,
            textvariable=variable,
            bg=INPUT_BG,
            fg=TEXT,
            insertbackground="white",
            relief="flat",
            font=("Segoe UI", 10)
        ).pack(side="left", fill="x", expand=True, ipady=9)

        self._button(
            row,
            "Browse",
            self._browse_fasta,
            primary=False
        ).pack(side="left", padx=(9, 0))

    # Select a FASTA file.
    def _browse_fasta(self):
        path = filedialog.askopenfilename(
            title="Select FASTA file",
            filetypes=[
                ("FASTA files", "*.fasta *.fa *.fna *.txt"),
                ("All files", "*.*")
            ]
        )

        if path:
            self.pipeline_path.set(path)

    # Execute the integrated analysis pipeline.
    def _run_pipeline(self):
        try:
            path = Path(self.pipeline_path.get()).expanduser()

            if not path.is_file():
                raise FileNotFoundError(
                    "Please select a valid FASTA file."
                )

            report = run_pipeline(
                fasta_text=path.read_text(encoding="utf-8"),
                enzyme=self.pipeline_enzyme.get().strip(),
                cut_offset=int(self.pipeline_offset.get()),
                motif_len=int(self.pipeline_motif.get()),
                window=int(self.pipeline_window.get()),
                input_label=path.name
            )

            self.current_report = str(report)
            self._show_output(self.pipeline_output, report)

        except Exception as error:
            self.current_report = ""
            self._show_output(
                self.pipeline_output,
                f"{type(error).__name__}: {error}",
                is_error=True
            )

    # Export the generated report.
    def _save_report(self):
        if not self.current_report:
            messagebox.showinfo(
                "No Report",
                "Generate a report before exporting it."
            )
            return

        path = filedialog.asksaveasfilename(
            title="Export BioKit Report",
            defaultextension=".txt",
            initialfile="biokit_report.txt",
            filetypes=[
                ("Text files", "*.txt"),
                ("All files", "*.*")
            ]
        )

        if not path:
            return

        try:
            Path(path).write_text(
                self.current_report,
                encoding="utf-8"
            )

            messagebox.showinfo(
                "Export Successful",
                "Your report has been saved successfully."
            )

        except OSError as error:
            messagebox.showerror(
                "Export Failed",
                str(error)
            )

    # Display text in an output widget.
    @staticmethod
    def _show_output(widget, value, is_error=False):
        widget.configure(
            state="normal",
            fg=DANGER if is_error else TEXT
        )
        widget.delete("1.0", "end")
        widget.insert("1.0", str(value))
        widget.configure(state="disabled")


# Launch the desktop application.
def main():
    root = tk.Tk()
    BioKitGUI(root)
    root.mainloop()


if __name__ == "__main__":
    main()
