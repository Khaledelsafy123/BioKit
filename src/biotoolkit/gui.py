"""Modern Tkinter desktop interface for the BioKit toolkit."""

import queue
import threading
import tkinter as tk
from collections import namedtuple
from pathlib import Path
from pprint import pformat
from tkinter import filedialog, messagebox, ttk

from . import lab1_dna as lab1
from . import lab2_ops as lab2
from . import lab3_pdp_brute as lab3
from . import lab4_pdp_bb as lab4
from . import lab5_motif_score as lab5
from . import lab6_motif_search as lab6
from . import lab7_rearrangements as lab7
from .pipeline import run_pipeline


# --------------------------------------------------------------------------
# Theme
# --------------------------------------------------------------------------
BG = "#0B1120"
SIDEBAR = "#0F192B"
PANEL = "#142239"
PANEL_LIGHT = "#1A2B45"
INPUT_BG = "#091321"
BLUE = "#3B82F6"
BLUE_HOVER = "#2563EB"
TEXT = "#F1F5F9"
SUBTLE = "#CBD5E1"
MUTED = "#94A3B8"
DIM = "#64748B"
ACCENT = "#60A5FA"
BORDER = "#263954"
ACTIVE_BG = "#1D3A64"
ACTIVE_FG = "#93C5FD"
DANGER = "#F87171"

FONT = "Segoe UI"
MONO = "Consolas"

TRUE_VALUES = {"true", "1", "yes", "y"}
CARD_COLUMNS = 3
SIDEBAR_WIDTH = 350
SIDEBAR_COLLAPSED = 76


# --------------------------------------------------------------------------
# Operation catalogue
# --------------------------------------------------------------------------
Field = namedtuple("Field", "label key type default")

# Each field is (label, key, type, default).
_RAW_OPERATIONS = {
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

OPERATIONS = {
    section: {
        name: (function, [Field(*field) for field in fields])
        for name, (function, fields) in operations.items()
    }
    for section, operations in _RAW_OPERATIONS.items()
}

SECTION_DESCRIPTIONS = {
    "1 - DNA": "Sequence analysis and DNA operations.",
    "2 - DNA Processing": "Transcription, translation and PCR.",
    "3 - Brute Force PDP": "Brute-force partial digest problem.",
    "4 - Branch & Bound PDP": "Optimized partial digest algorithms.",
    "5 - Motif Scoring": "Profiles, consensus and motif scoring.",
    "6 - Motif Search": "Search and identify DNA motifs.",
    "7 - Genome Rearrangements": "Permutation and reversal algorithms.",
}

PIPELINE_FIELDS = [
    ("Restriction Enzyme", "enzyme", "GAATTC"),
    ("Cut Offset", "cut_offset", "1"),
    ("Motif Length", "motif_len", "4"),
    ("Window Size", "window", "20"),
]


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------
def parse_value(raw, field_type):
    """Convert input text into the argument type an algorithm expects."""
    value = raw.strip()

    try:
        if field_type == "int":
            return int(value)
        if field_type == "float":
            return float(value)
        if field_type == "bool":
            return value.lower() in TRUE_VALUES
        if field_type in {"ints", "strings"}:
            parts = [
                part.strip()
                for part in value.replace(",", "\n").splitlines()
                if part.strip()
            ]
            return [int(p) for p in parts] if field_type == "ints" else parts
    except ValueError:
        kind = {"int": "a whole number", "float": "a number",
                "ints": "whole numbers"}[field_type]
        raise ValueError(f"expected {kind}, got {value!r}") from None

    return raw if field_type == "multiline" else value


def format_result(value):
    """Turn an algorithm's return value into readable text."""
    if value is None:
        return "Completed (no return value)."
    if isinstance(value, str):
        return value
    return pformat(value, width=60)


def make_label(parent, text, *, fg=TEXT, size=9, bold=False, **kwargs):
    """Create a label that inherits its parent's background."""
    return tk.Label(
        parent,
        text=text,
        bg=kwargs.pop("bg", parent.cget("bg")),
        fg=fg,
        font=(FONT, size, "bold" if bold else "normal"),
        **kwargs,
    )


def scrolled_text(parent, font_size=10):
    """Return (frame, text) — a read/write Text with a themed scrollbar."""
    frame = tk.Frame(parent, bg=INPUT_BG)
    text = tk.Text(
        frame, bg=INPUT_BG, fg=TEXT, insertbackground="white",
        relief="flat", wrap="word", font=(MONO, font_size),
        padx=12, pady=12,
    )
    bar = ttk.Scrollbar(
        frame, orient="vertical", command=text.yview,
        style="Bio.Vertical.TScrollbar",
    )
    text.configure(yscrollcommand=bar.set)
    bar.pack(side="right", fill="y")
    text.pack(side="left", fill="both", expand=True)
    return frame, text


def bind_recursive(widget, sequence, callback):
    """Bind an event on a widget and all of its descendants."""
    widget.bind(sequence, callback, add="+")
    for child in widget.winfo_children():
        bind_recursive(child, sequence, callback)


class Tooltip:
    """Small hover label shown to the right of a widget."""

    def __init__(self, widget, text):
        self.widget, self.text = widget, text
        self.tip = None
        self._job = None
        widget.bind("<Enter>", self._schedule, add="+")
        widget.bind("<Leave>", self._hide, add="+")
        widget.bind("<Destroy>", self._hide, add="+")
        widget.bind("<Button-1>", self._hide, add="+")

    def _schedule(self, _event=None):
        self._job = self.widget.after(350, self._show)

    def _show(self):
        if self.tip or not self.widget.winfo_exists():
            return
        self.tip = tk.Toplevel(self.widget)
        self.tip.wm_overrideredirect(True)
        tk.Label(
            self.tip, text=self.text, bg=PANEL_LIGHT, fg=TEXT,
            font=(FONT, 9), padx=10, pady=5,
            highlightthickness=1, highlightbackground=BORDER,
        ).pack()
        x = self.widget.winfo_rootx() + self.widget.winfo_width() + 8
        y = self.widget.winfo_rooty() + self.widget.winfo_height() // 2 - 14
        self.tip.wm_geometry(f"+{x}+{y}")

    def _hide(self, _event=None):
        if self._job:
            try:
                self.widget.after_cancel(self._job)
            except tk.TclError:
                pass
            self._job = None
        if self.tip:
            self.tip.destroy()
            self.tip = None


class ScrollableFrame(tk.Frame):
    """A vertically scrollable container; put children in `.inner`."""

    def __init__(self, parent):
        super().__init__(parent, bg=BG)
        self.canvas = tk.Canvas(self, bg=BG, highlightthickness=0, bd=0)
        bar = ttk.Scrollbar(
            self, orient="vertical", command=self.canvas.yview,
            style="Bio.Vertical.TScrollbar")
        self.canvas.configure(yscrollcommand=bar.set)
        bar.pack(side="right", fill="y")
        self.canvas.pack(side="left", fill="both", expand=True)

        self.inner = tk.Frame(self.canvas, bg=BG)
        self._window = self.canvas.create_window(
            (0, 0), window=self.inner, anchor="nw")
        self.inner.bind(
            "<Configure>",
            lambda _e: self.canvas.configure(
                scrollregion=self.canvas.bbox("all")))
        self.canvas.bind(
            "<Configure>",
            lambda e: self.canvas.itemconfigure(self._window, width=e.width))

        # Mouse wheel (Windows/macOS use <MouseWheel>, Linux uses Button-4/5).
        self.bind_all("<MouseWheel>", self._on_wheel)
        self.bind_all("<Button-4>", lambda e: self._scroll(-1))
        self.bind_all("<Button-5>", lambda e: self._scroll(1))
        self.bind("<Destroy>", self._on_destroy)

    def _scroll(self, units):
        if self.inner.winfo_reqheight() > self.canvas.winfo_height():
            self.canvas.yview_scroll(units, "units")

    def _on_wheel(self, event):
        self._scroll(-1 if event.delta > 0 else 1)

    def _on_destroy(self, event):
        if event.widget is self:
            for sequence in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
                self.unbind_all(sequence)


def set_output(widget, value, is_error=False):
    """Display text in a read-only output widget (safe if destroyed)."""
    if not widget.winfo_exists():
        return
    widget.configure(state="normal", fg=DANGER if is_error else TEXT)
    widget.delete("1.0", "end")
    widget.insert("1.0", str(value))
    widget.configure(state="disabled")


# --------------------------------------------------------------------------
# Lab page
# --------------------------------------------------------------------------
class LabPage:
    """One algorithm category: selector, input form and result view."""

    def __init__(self, app, parent, section):
        self.app = app
        self.operations = OPERATIONS[section]
        self.getters = {}  # field key -> callable returning raw text
        self._build(parent)

    # -- layout ------------------------------------------------------------
    def _build(self, parent):
        app = self.app

        selector_panel = app.panel(parent)
        selector_panel.pack(fill="x")
        make_label(selector_panel, "SELECT ALGORITHM", fg=MUTED, size=8,
                   bold=True).pack(anchor="w", pady=(0, 9))

        self.selector = ttk.Combobox(
            selector_panel, values=list(self.operations), state="readonly",
            style="Bio.TCombobox", font=(FONT, 10),
        )
        self.selector.pack(fill="x")
        self.selector.current(0)
        self.selector.bind("<<ComboboxSelected>>", lambda _e: self.render_fields())

        workspace = tk.Frame(parent, bg=BG)
        workspace.pack(fill="both", expand=True, pady=(15, 0))

        input_panel = app.panel(workspace)
        input_panel.pack(side="left", fill="both", expand=True, padx=(0, 12))
        output_panel = app.panel(workspace)
        output_panel.pack(side="left", fill="both", expand=True)

        make_label(input_panel, "Algorithm Inputs", size=13,
                   bold=True).pack(anchor="w")
        make_label(input_panel, "Enter the required values below.",
                   fg=MUTED).pack(anchor="w", pady=(4, 15))

        self.fields_frame = tk.Frame(input_panel, bg=PANEL)
        self.fields_frame.pack(fill="both", expand=True)

        actions = tk.Frame(input_panel, bg=PANEL)
        actions.pack(fill="x", pady=(15, 0))
        self.run_button = app.button(actions, "Run Algorithm", self.run)
        self.run_button.pack(side="left")
        app.button(actions, "Reset", self.reset,
                   primary=False).pack(side="left", padx=(9, 0))

        make_label(output_panel, "Execution Results", size=13,
                   bold=True).pack(anchor="w")
        make_label(output_panel, "Algorithm output will appear here.",
                   fg=MUTED).pack(anchor="w", pady=(4, 15))

        frame, self.output = scrolled_text(output_panel)
        frame.pack(fill="both", expand=True)
        set_output(self.output, "Waiting for execution...")

        output_actions = tk.Frame(output_panel, bg=PANEL)
        output_actions.pack(fill="x", pady=(12, 0))
        app.button(output_actions, "Copy Results", self.copy,
                   primary=False).pack(side="left")
        app.button(output_actions, "Clear",
                   lambda: set_output(self.output, ""),
                   primary=False).pack(side="left", padx=(9, 0))

        self.render_fields()

    def render_fields(self):
        for child in self.fields_frame.winfo_children():
            child.destroy()
        self.getters.clear()

        _, fields = self.operations[self.selector.get()]
        first_widget = None

        for field in fields:
            box = tk.Frame(self.fields_frame, bg=PANEL)
            box.pack(fill="x", pady=(0, 12))

            if field.type == "bool":
                var = tk.BooleanVar(value=field.default.lower() in TRUE_VALUES)
                widget = tk.Checkbutton(
                    box, text=field.label, variable=var, bg=PANEL,
                    fg=SUBTLE, selectcolor=INPUT_BG, activebackground=PANEL,
                    activeforeground=TEXT, font=(FONT, 9, "bold"),
                    cursor="hand2", bd=0, highlightthickness=0,
                )
                widget.pack(anchor="w")
                self.getters[field.key] = lambda v=var: str(v.get())
            else:
                make_label(box, field.label, fg=SUBTLE, bold=True).pack(
                    anchor="w", pady=(0, 6))

                if field.type in {"multiline", "strings"}:
                    widget = tk.Text(
                        box, height=5, bg=INPUT_BG, fg=TEXT,
                        insertbackground="white", relief="flat", wrap="word",
                        font=(MONO, 10), padx=10, pady=9,
                    )
                    widget.insert("1.0", field.default)
                    widget.bind("<Control-Return>",
                                lambda _e: self.run() or "break")
                    self.getters[field.key] = (
                        lambda w=widget: w.get("1.0", "end-1c"))
                    widget.pack(fill="x")
                else:
                    widget = tk.Entry(
                        box, bg=INPUT_BG, fg=TEXT, insertbackground="white",
                        relief="flat", font=(FONT, 10),
                    )
                    widget.insert(0, field.default)
                    widget.bind("<Return>", lambda _e: self.run())
                    self.getters[field.key] = widget.get
                    widget.pack(fill="x", ipady=9)

            first_widget = first_widget or widget

        if first_widget is not None:
            first_widget.focus_set()

    # -- actions -----------------------------------------------------------
    def collect_arguments(self, fields):
        arguments = []
        for field in fields:
            try:
                arguments.append(
                    parse_value(self.getters[field.key](), field.type))
            except ValueError as error:
                raise ValueError(f"{field.label}: {error}") from None
        return arguments

    def run(self):
        if str(self.run_button["state"]) == "disabled":
            return

        function, fields = self.operations[self.selector.get()]
        try:
            arguments = self.collect_arguments(fields)
        except ValueError as error:
            set_output(self.output, f"ValueError: {error}", is_error=True)
            return

        self.run_button.configure(state="disabled", text="Running…")
        set_output(self.output, "Running…")

        def done(result):
            self._finish()
            set_output(self.output, format_result(result))

        def failed(error):
            self._finish()
            set_output(self.output, f"{type(error).__name__}: {error}",
                       is_error=True)

        self.app.run_in_background(lambda: function(*arguments), done, failed)

    def _finish(self):
        if self.run_button.winfo_exists():
            self.run_button.configure(state="normal", text="Run Algorithm")

    def reset(self):
        self.render_fields()
        set_output(self.output, "Waiting for execution...")

    def copy(self):
        self.app.copy_to_clipboard(self.output.get("1.0", "end-1c"))


# --------------------------------------------------------------------------
# Main application
# --------------------------------------------------------------------------
class BioKitGUI:
    """Main BioKit desktop application."""

    def __init__(self, root):
        self.root = root
        self.root.title("BioKit | Bioinformatics Toolkit")
        self.root.minsize(1200, 750)
        self.root.configure(bg=BG)
        self._maximize()

        self.nav_buttons = {}
        self.active_key = None
        self.sidebar_collapsed = False
        self.current_report = ""
        self._tasks = queue.Queue()

        self._configure_styles()
        self._build_layout()
        self.show_dashboard()
        self._poll_tasks()

    def _maximize(self):
        try:
            self.root.state("zoomed")  # Windows / some macOS builds
        except tk.TclError:
            try:
                self.root.attributes("-zoomed", True)  # most Linux WMs
            except tk.TclError:
                pass

    # -- background work ---------------------------------------------------
    def run_in_background(self, work, on_done, on_error):
        """Run `work()` in a thread; deliver the result on the Tk thread."""
        def target():
            try:
                result = work()
            except Exception as error:  # noqa: BLE001 - shown to the user
                self._tasks.put((on_error, error))
            else:
                self._tasks.put((on_done, result))

        threading.Thread(target=target, daemon=True).start()

    def _poll_tasks(self):
        try:
            while True:
                callback, payload = self._tasks.get_nowait()
                callback(payload)
        except queue.Empty:
            pass
        self.root.after(50, self._poll_tasks)

    # -- styling -----------------------------------------------------------
    def _configure_styles(self):
        style = ttk.Style()
        style.theme_use("clam")

        style.configure(
            "Bio.TCombobox", fieldbackground=INPUT_BG, background=PANEL_LIGHT,
            foreground=TEXT, arrowcolor=MUTED, borderwidth=0, padding=10)
        style.map(
            "Bio.TCombobox",
            fieldbackground=[("readonly", INPUT_BG)],
            foreground=[("readonly", TEXT)],
            selectbackground=[("readonly", INPUT_BG)],
            selectforeground=[("readonly", TEXT)])
        style.configure(
            "Bio.Vertical.TScrollbar", background=PANEL_LIGHT,
            troughcolor=INPUT_BG, bordercolor=INPUT_BG, arrowcolor=MUTED)

        # Theme the combobox drop-down list.
        self.root.option_add("*TCombobox*Listbox.background", INPUT_BG)
        self.root.option_add("*TCombobox*Listbox.foreground", TEXT)
        self.root.option_add("*TCombobox*Listbox.selectBackground", BLUE)
        self.root.option_add("*TCombobox*Listbox.font", (FONT, 10))

    # -- reusable widgets --------------------------------------------------
    def panel(self, parent, padding=20):
        return tk.Frame(
            parent, bg=PANEL, padx=padding, pady=padding,
            highlightthickness=1, highlightbackground=BORDER)

    def button(self, parent, text, command, primary=True):
        normal = BLUE if primary else PANEL_LIGHT
        return tk.Button(
            parent, text=text, command=command,
            bg=normal, fg="white" if primary else SUBTLE,
            activebackground=BLUE_HOVER if primary else BORDER,
            activeforeground="white", disabledforeground=MUTED,
            relief="flat", bd=0, cursor="hand2",
            font=(FONT, 9, "bold"), padx=18, pady=10)

    def copy_to_clipboard(self, value):
        if value.strip():
            self.root.clipboard_clear()
            self.root.clipboard_append(value)

    # -- layout ------------------------------------------------------------
    def _build_layout(self):
        self.sidebar = tk.Frame(self.root, bg=SIDEBAR, width=SIDEBAR_WIDTH)
        self.sidebar.pack(side="left", fill="y")
        self.sidebar.pack_propagate(False)

        self.content = tk.Frame(self.root, bg=BG)
        self.content.pack(side="left", fill="both", expand=True)

        self._build_sidebar()

    def toggle_sidebar(self):
        self.sidebar_collapsed = not self.sidebar_collapsed
        self._build_sidebar()
        if self.active_key:
            self._set_active(self.active_key)

    def _build_sidebar(self):
        collapsed = self.sidebar_collapsed
        for child in self.sidebar.winfo_children():
            child.destroy()
        self.nav_buttons = {}
        self.sidebar.configure(
            width=SIDEBAR_COLLAPSED if collapsed else SIDEBAR_WIDTH)

        brand = tk.Frame(self.sidebar, bg=SIDEBAR,
                         padx=14 if collapsed else 22, pady=18)
        brand.pack(fill="x")

        logo = tk.Label(
            brand, text="B", bg=BLUE, fg="white",
            font=(FONT, 19, "bold"), width=2, height=1)
        toggle = tk.Button(
            brand, text="»" if collapsed else "«",
            command=self.toggle_sidebar, bg=PANEL_LIGHT, fg=SUBTLE,
            activebackground=BORDER, activeforeground="white",
            relief="flat", bd=0, cursor="hand2",
            font=(FONT, 11, "bold"), width=3, pady=4)
        Tooltip(toggle, "Expand sidebar" if collapsed else "Collapse sidebar")

        if collapsed:
            logo.pack()
            toggle.pack(fill="x", pady=(12, 0))
        else:
            logo.pack(side="left", padx=(0, 11))
            toggle.pack(side="right")
            brand_text = tk.Frame(brand, bg=SIDEBAR)
            brand_text.pack(side="left")
            make_label(brand_text, "BioKit", size=19, bold=True).pack(
                anchor="w")
            make_label(brand_text, "BIOINFORMATICS TOOLKIT", fg=MUTED,
                       size=7, bold=True).pack(anchor="w")

        if not collapsed:
            footer = tk.Frame(self.sidebar, bg=SIDEBAR, padx=20, pady=12)
            footer.pack(side="bottom", fill="x")
            make_label(footer, "BIOKIT DESKTOP", fg=MUTED, size=8,
                       bold=True).pack(anchor="w")
            make_label(footer, "Python Standard Library", fg=DIM,
                       size=8).pack(anchor="w", pady=(4, 0))
            tk.Frame(self.sidebar, bg=BORDER, height=1).pack(
                side="bottom", fill="x", padx=18)

        self._sidebar_section("WORKSPACE")
        self._add_nav_button("Overview", "dashboard", self.show_dashboard,
                             icon="⌂")

        self._sidebar_section("ALGORITHMS")
        for section in OPERATIONS:
            self._add_nav_button(
                section, section, lambda name=section: self.show_lab(name),
                icon=section.split(" - ")[0])

        self._sidebar_section("TOOLS")
        self._add_nav_button("Analysis Pipeline", "pipeline",
                             self.show_pipeline, icon="◆")


    def _sidebar_section(self, title):
        if self.sidebar_collapsed:
            tk.Frame(self.sidebar, bg=BORDER, height=1).pack(
                fill="x", padx=16, pady=(14, 6))
        else:
            make_label(self.sidebar, title, fg=DIM, size=8, bold=True).pack(
                anchor="w", padx=23, pady=(14, 6))

    def _nav_font(self, active):
        size = 11 if self.sidebar_collapsed else 10
        return (FONT, size, "bold" if active else "normal")

    def _add_nav_button(self, label, key, command, icon=""):
        collapsed = self.sidebar_collapsed
        button = tk.Button(
            self.sidebar, text=icon if collapsed else "   " + label,
            command=command, anchor="center" if collapsed else "w",
            bg=SIDEBAR, fg=MUTED, activebackground=PANEL_LIGHT,
            activeforeground=TEXT, relief="flat", bd=0, cursor="hand2",
            font=self._nav_font(False), padx=12, pady=8)
        button.pack(fill="x", padx=11, pady=2)

        button.bind("<Enter>", lambda _e: self._hover_nav(key, True), add="+")
        button.bind("<Leave>", lambda _e: self._hover_nav(key, False), add="+")
        if collapsed:
            Tooltip(button, label)
        self.nav_buttons[key] = button

    def _hover_nav(self, key, entering):
        button = self.nav_buttons.get(key)
        if button is not None and key != self.active_key:
            button.configure(
                bg=PANEL if entering else SIDEBAR,
                fg=TEXT if entering else MUTED)

    def _set_active(self, key):
        self.active_key = key
        for name, button in self.nav_buttons.items():
            if name == key:
                button.configure(bg=ACTIVE_BG, fg=ACTIVE_FG,
                                 font=self._nav_font(True))
            else:
                button.configure(bg=SIDEBAR, fg=MUTED,
                                 font=self._nav_font(False))

    def _new_page(self, key, title, subtitle):
        """Clear the content area and draw a standard page header."""
        self._set_active(key)
        for widget in self.content.winfo_children():
            widget.destroy()

        header = tk.Frame(self.content, bg=BG)
        header.pack(fill="x", padx=34, pady=(28, 22))
        make_label(header, title, size=22, bold=True).pack(anchor="w")
        make_label(header, subtitle, fg=MUTED, size=10).pack(
            anchor="w", pady=(5, 0))

    # -- dashboard ---------------------------------------------------------
    def _stat_card(self, parent, title, value, description):
        card = self.panel(parent, 17)
        card.pack(side="left", fill="both", expand=True, padx=(0, 12))
        make_label(card, title.upper(), fg=MUTED, size=8,
                   bold=True).pack(anchor="w")
        make_label(card, value, size=25, bold=True).pack(
            anchor="w", pady=(8, 2))
        make_label(card, description, fg=MUTED, size=8).pack(anchor="w")

    def show_dashboard(self):
        self._new_page(
            "dashboard", "Dashboard",
            "Welcome to BioKit — your Bioinformatics Algorithms Workspace")

        scroll = ScrollableFrame(self.content)
        scroll.pack(fill="both", expand=True, padx=(34, 12), pady=(0, 10))

        stats = tk.Frame(scroll.inner, bg=BG)
        stats.pack(fill="x")

        total = sum(len(items) for items in OPERATIONS.values())
        self._stat_card(stats, "Algorithms", str(total), "Available operations")
        self._stat_card(stats, "Laboratories", str(len(OPERATIONS)),
                        "Algorithm categories")
        self._stat_card(stats, "Tools", "3", "GUI, CLI and REPL")

        section_header = tk.Frame(scroll.inner, bg=BG)
        section_header.pack(fill="x", pady=(26, 14))
        make_label(section_header, "Explore Algorithms", size=14,
                   bold=True).pack(side="left")
        make_label(section_header, "SELECT A CATEGORY", fg=MUTED, size=8,
                   bold=True).pack(side="right")

        container = tk.Frame(scroll.inner, bg=BG)
        container.pack(fill="both", expand=True, pady=(0, 10))
        for column in range(CARD_COLUMNS):
            container.grid_columnconfigure(column, weight=1, uniform="cards")

        for index, (name, operations) in enumerate(OPERATIONS.items()):
            self._section_card(container, index, name, len(operations))

    def _section_card(self, container, index, name, count):
        card = tk.Frame(
            container, bg=PANEL, padx=19, pady=16,
            highlightthickness=1, highlightbackground=BORDER, cursor="hand2")
        card.grid(
            row=index // CARD_COLUMNS, column=index % CARD_COLUMNS,
            sticky="nsew",
            padx=(0, 12) if index % CARD_COLUMNS < CARD_COLUMNS - 1 else 0,
            pady=(0, 12))

        tk.Label(
            card, text=f"{index + 1:02d}", bg=PANEL_LIGHT, fg=ACCENT,
            font=(FONT, 10, "bold"), padx=10, pady=6).pack(anchor="w")
        make_label(card, name, size=12, bold=True).pack(
            anchor="w", pady=(12, 4))
        make_label(card, SECTION_DESCRIPTIONS.get(name, ""), fg=MUTED,
                   wraplength=230, justify="left").pack(anchor="w")
        make_label(card, f"{count} algorithms   →", fg=ACCENT,
                   bold=True).pack(anchor="w", pady=(13, 0))

        # Make the whole card clickable, with a hover highlight.
        for widget in card.winfo_children():
            widget.configure(cursor="hand2")
        bind_recursive(card, "<Button-1>", lambda _e: self.show_lab(name))
        card.bind("<Enter>", lambda _e: card.configure(
            highlightbackground=BLUE))
        card.bind("<Leave>", lambda _e: card.configure(
            highlightbackground=BORDER))

    # -- lab page ----------------------------------------------------------
    def show_lab(self, section):
        self._new_page(section, section,
                       f"Explore and execute algorithms in {section}.")
        body = tk.Frame(self.content, bg=BG)
        body.pack(fill="both", expand=True, padx=34, pady=(0, 25))
        LabPage(self, body, section)

    # -- pipeline page -----------------------------------------------------
    def show_pipeline(self):
        self._new_page(
            "pipeline", "Analysis Pipeline",
            "Generate an integrated bioinformatics analysis report.")

        body = tk.Frame(self.content, bg=BG)
        body.pack(fill="both", expand=True, padx=34, pady=(0, 25))

        settings = self.panel(body)
        settings.pack(fill="x")
        make_label(settings, "Pipeline Configuration", size=13,
                   bold=True).pack(anchor="w")
        make_label(settings, "Choose a FASTA file and configure your analysis.",
                   fg=MUTED).pack(anchor="w", pady=(4, 16))

        self.pipeline_path = tk.StringVar()
        self.pipeline_vars = {
            key: tk.StringVar(value=default)
            for _label, key, default in PIPELINE_FIELDS
        }

        self._form_row(settings, "FASTA File", self.pipeline_path,
                       browse=self._browse_fasta)
        for label, key, _default in PIPELINE_FIELDS:
            self._form_row(settings, label, self.pipeline_vars[key])

        actions = tk.Frame(settings, bg=PANEL)
        actions.pack(fill="x", pady=(16, 0))
        self.generate_button = self.button(
            actions, "Generate Report", self._run_pipeline)
        self.generate_button.pack(side="left")
        self.button(actions, "Export Report", self._save_report,
                    primary=False).pack(side="left", padx=(9, 0))

        report_panel = self.panel(body)
        report_panel.pack(fill="both", expand=True, pady=(16, 0))
        make_label(report_panel, "Analysis Report", size=13,
                   bold=True).pack(anchor="w", pady=(0, 12))

        frame, self.pipeline_output = scrolled_text(report_panel, font_size=9)
        frame.pack(fill="both", expand=True)
        set_output(self.pipeline_output,
                   "Select a FASTA file and generate a report.")
        self.current_report = ""

    def _form_row(self, parent, label, variable, browse=None):
        row = tk.Frame(parent, bg=PANEL)
        row.pack(fill="x", pady=5)

        make_label(row, label, fg=SUBTLE, bold=True, width=21,
                   anchor="w").pack(side="left")
        tk.Entry(
            row, textvariable=variable, bg=INPUT_BG, fg=TEXT,
            insertbackground="white", relief="flat", font=(FONT, 10),
        ).pack(side="left", fill="x", expand=True, ipady=9)

        if browse:
            self.button(row, "Browse", browse, primary=False).pack(
                side="left", padx=(9, 0))

    def _browse_fasta(self):
        path = filedialog.askopenfilename(
            title="Select FASTA file",
            filetypes=[("FASTA files", "*.fasta *.fa *.fna *.txt"),
                       ("All files", "*.*")])
        if path:
            self.pipeline_path.set(path)

    def _pipeline_int(self, key, label):
        raw = self.pipeline_vars[key].get().strip()
        try:
            return int(raw)
        except ValueError:
            raise ValueError(
                f"{label}: expected a whole number, got {raw!r}") from None

    def _run_pipeline(self):
        if str(self.generate_button["state"]) == "disabled":
            return

        try:
            path = Path(self.pipeline_path.get()).expanduser()
            if not path.is_file():
                raise FileNotFoundError("Please select a valid FASTA file.")

            kwargs = dict(
                fasta_text=path.read_text(encoding="utf-8"),
                enzyme=self.pipeline_vars["enzyme"].get().strip(),
                cut_offset=self._pipeline_int("cut_offset", "Cut Offset"),
                motif_len=self._pipeline_int("motif_len", "Motif Length"),
                window=self._pipeline_int("window", "Window Size"),
                input_label=path.name,
            )
        except UnicodeDecodeError:
            self._pipeline_failed(ValueError(
                "The file is not valid UTF-8 text."))
            return
        except (OSError, ValueError) as error:
            self._pipeline_failed(error)
            return

        self.generate_button.configure(state="disabled", text="Generating…")
        set_output(self.pipeline_output, "Generating report…")
        self.run_in_background(
            lambda: str(run_pipeline(**kwargs)),
            self._pipeline_done, self._pipeline_failed)

    def _pipeline_done(self, report):
        self._pipeline_reset_button()
        self.current_report = report
        set_output(self.pipeline_output, report)

    def _pipeline_failed(self, error):
        self._pipeline_reset_button()
        self.current_report = ""
        set_output(self.pipeline_output,
                   f"{type(error).__name__}: {error}", is_error=True)

    def _pipeline_reset_button(self):
        if self.generate_button.winfo_exists():
            self.generate_button.configure(
                state="normal", text="Generate Report")

    def _save_report(self):
        if not self.current_report:
            messagebox.showinfo(
                "No Report", "Generate a report before exporting it.")
            return

        path = filedialog.asksaveasfilename(
            title="Export BioKit Report", defaultextension=".txt",
            initialfile="biokit_report.txt",
            filetypes=[("Text files", "*.txt"), ("All files", "*.*")])
        if not path:
            return

        try:
            Path(path).write_text(self.current_report, encoding="utf-8")
        except OSError as error:
            messagebox.showerror("Export Failed", str(error))
        else:
            messagebox.showinfo(
                "Export Successful", "Your report has been saved successfully.")


# --------------------------------------------------------------------------
def main():
    """Launch the desktop application."""
    try:  # Crisp text on high-DPI Windows displays.
        from ctypes import windll
        windll.shcore.SetProcessDpiAwareness(1)
    except (ImportError, AttributeError, OSError):
        pass

    root = tk.Tk()
    BioKitGUI(root)
    root.mainloop()


if __name__ == "__main__":
    main()