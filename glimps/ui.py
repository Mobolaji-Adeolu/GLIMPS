#!/usr/bin/env python3

"""GLIMPS desktop interface (Tkinter/ttk; standard library only).

Gupta Lab Integrated Microbial Phylogeny and Supermatrix Pipeline.
Original GUI written by Mobolaji Adeolu (Adeolum@McMaster.ca),
Department of Biochemistry and Biomedical Sciences, McMaster University.

2026-12-17 rewrite. The window is drawn from ``glimps.gui_model``,
which holds the option layout, the rules for when each option applies,
validation, saved settings and the subprocess runner. This module only
draws widgets and wires them to that model:

* ``Theme``    — colours, fonts and ttk styles in one place.
* ``FieldRow`` — the widget(s) for one option, by ``Field.kind``.
* ``App``      — window layout, navigation, run page and event handling.

To add a CLI option to the GUI, add one ``Field`` to ``gui_model.PAGES``;
no code here changes. ``python GLIMPS_UI.py`` and ``glimps-gui`` both
start the window.
"""

import sys

try:
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk
    from tkinter import font as tkfont
except ImportError:  # pragma: no cover - depends on the Python build
    sys.exit("The GLIMPS GUI needs tkinter. Install Python with Tk support (conda: `tk`).")

import os
import time

from glimps import __version__ as GLIMPS_VERSION
from glimps import gui_model as model


# --- Screen scaling -----------------------------------------------------------------
# Tk sizes fonts in points, which follow the screen's DPI, but every other
# size (padding, column widths, the window) is in pixels. On a high-DPI
# screen those pixel sizes stayed small while the text grew, so labels
# were cut off. _px() scales them by the same factor as the fonts.

_SCALE = 1.0


def _ui_scale(root):
    """Pixel scale relative to a 96-DPI screen. GLIMPS_UI_SCALE (e.g. 1.5)
    overrides it, for Linux desktops whose X server reports 96 DPI on a
    high-DPI screen; it also scales the fonts."""
    override = os.environ.get("GLIMPS_UI_SCALE", "").strip()
    if override:
        try:
            value = min(4.0, max(0.75, float(override)))
            root.tk.call("tk", "scaling", 96.0 / 72.0 * value)
            return value
        except (ValueError, tk.TclError):
            pass
    if sys.platform == "darwin":
        return 1.0  # macOS already maps points to Retina pixels
    try:
        return max(1.0, float(root.tk.call("tk", "scaling")) / (96.0 / 72.0))
    except (ValueError, tk.TclError):
        return 1.0


def _px(value):
    """A pixel size (or a tuple of them) at the current screen scale."""
    if isinstance(value, tuple):
        return tuple(int(round(v * _SCALE)) for v in value)
    return int(round(value * _SCALE))


# --- Theme -----------------------------------------------------------------------

class Theme:
    """Palette, fonts and every ttk style. Change the look here only."""

    BG = "#F4F5F7"
    SURFACE = "#FFFFFF"
    BORDER = "#E3E6EB"
    TEXT = "#1D2433"
    MUTED = "#667085"
    FAINT = "#98A2B3"
    ACCENT = "#2563EB"
    ACCENT_HOVER = "#1D4ED8"
    ACCENT_SOFT = "#E8EFFD"
    SIDEBAR = "#111827"
    SIDEBAR_HOVER = "#1F2937"
    SIDEBAR_TEXT = "#C9CED6"
    SUCCESS = "#15803D"
    SUCCESS_SOFT = "#DCFCE7"
    DANGER = "#B91C1C"
    DANGER_SOFT = "#FEE2E2"
    NEUTRAL_SOFT = "#EEF1F5"
    LOG_BG = "#0F172A"
    LOG_TEXT = "#E2E8F0"
    LOG_ERR = "#FCA5A5"
    LOG_HEAD = "#93C5FD"

    UI_FAMILIES = ("Segoe UI", "SF Pro Text", "Helvetica Neue", "Inter", "Roboto", "Open Sans",
                   "Source Sans 3", "DejaVu Sans", "Helvetica")
    MONO_FAMILIES = ("Cascadia Mono", "SF Mono", "Menlo", "Consolas", "JetBrains Mono",
                     "DejaVu Sans Mono", "Liberation Mono", "Courier New")

    def __init__(self, root):
        global _SCALE
        self.root = root
        _SCALE = self.scale = _ui_scale(root)
        available = set(tkfont.families(root))
        ui = next((f for f in self.UI_FAMILIES if f in available), "TkDefaultFont")
        mono = next((f for f in self.MONO_FAMILIES if f in available), "TkFixedFont")
        self.font = (ui, 10)
        self.font_bold = (ui, 10, "bold")
        self.font_small = (ui, 9)
        self.font_title = (ui, 17, "bold")
        self.font_h2 = (ui, 11, "bold")
        self.font_brand = (ui, 15, "bold")
        self.font_mono = (mono, 10)
        for name in ("TkDefaultFont", "TkTextFont", "TkMenuFont"):
            try:
                tkfont.nametofont(name).configure(family=ui, size=10)
            except tk.TclError:
                pass
        root.configure(background=self.BG)
        self.images = {}
        root.option_add("*TCombobox*Listbox.font", self.font)
        root.option_add("*TCombobox*Listbox.selectBackground", self.ACCENT)
        self._styles()

    def _styles(self):
        s = ttk.Style(self.root)
        s.theme_use("clam")
        s.configure(".", background=self.BG, foreground=self.TEXT, font=self.font,
                    bordercolor=self.BORDER, lightcolor=self.BORDER, darkcolor=self.BORDER,
                    focuscolor=self.ACCENT, troughcolor=self.NEUTRAL_SOFT, selectbackground=self.ACCENT)
        s.configure("TFrame", background=self.BG)
        s.configure("Card.TFrame", background=self.SURFACE, relief="solid", borderwidth=1)
        s.configure("Surface.TFrame", background=self.SURFACE)
        s.configure("Sidebar.TFrame", background=self.SIDEBAR)
        s.configure("Footer.TFrame", background=self.SURFACE, relief="solid", borderwidth=1)
        for name, bg in (("TLabel", self.BG), ("Surface.TLabel", self.SURFACE)):
            s.configure(name, background=bg, foreground=self.TEXT)
        s.configure("Title.TLabel", font=self.font_title)
        s.configure("Subtitle.TLabel", foreground=self.MUTED)
        s.configure("H2.TLabel", background=self.SURFACE, font=self.font_h2)
        s.configure("Field.TLabel", background=self.SURFACE, font=self.font_bold)
        s.configure("Note.TLabel", background=self.SURFACE, foreground=self.MUTED, font=self.font_small)
        # Reasons explain a greyed-out option, so they must stay readable:
        # MUTED on white is 4.8:1 (FAINT italic was 2.6:1).
        s.configure("Reason.TLabel", background=self.SURFACE, foreground=self.MUTED, font=self.font_small)
        s.configure("Sep.TLabel", background=self.SURFACE, foreground=self.FAINT, font=self.font_small)
        s.configure("Brand.TLabel", background=self.SIDEBAR, foreground="#FFFFFF", font=self.font_brand)
        s.configure("BrandSub.TLabel", background=self.SIDEBAR, foreground=self.SIDEBAR_TEXT,
                    font=self.font_small)
        s.configure("BrandVersion.TLabel", background=self.SIDEBAR_HOVER, foreground="#FFFFFF",
                    font=self.font_small, padding=_px((8, 2)))
        s.configure("FooterLabel.TLabel", background=self.SURFACE, foreground=self.MUTED, font=self.font_small)
        for name, bg, fg in (("ChipOk.TLabel", self.SUCCESS_SOFT, self.SUCCESS),
                             ("ChipBad.TLabel", self.DANGER_SOFT, self.DANGER),
                             ("ChipOff.TLabel", self.NEUTRAL_SOFT, self.MUTED),
                             ("ChipRun.TLabel", self.ACCENT_SOFT, self.ACCENT)):
            s.configure(name, background=bg, foreground=fg, font=self.font_small, padding=_px((8, 2)))
        for name, fg in (("StepDone.TLabel", self.SUCCESS), ("StepActive.TLabel", self.ACCENT),
                         ("StepTodo.TLabel", self.FAINT), ("StepFail.TLabel", self.DANGER)):
            s.configure(name, background=self.SURFACE, foreground=fg, font=self.font_bold)
        s.configure("Banner.TLabel", background=self.SURFACE, font=self.font_h2)

        # Navigation
        s.configure("Nav.TButton", background=self.SIDEBAR, foreground=self.SIDEBAR_TEXT, anchor="w",
                    padding=_px((18, 9)), borderwidth=0, relief="flat", font=self.font)
        s.map("Nav.TButton", background=[("active", self.SIDEBAR_HOVER)], foreground=[("active", "#FFFFFF")])
        s.configure("NavActive.TButton", background=self.SIDEBAR_HOVER, foreground="#FFFFFF", anchor="w",
                    padding=_px((18, 9)), borderwidth=0, relief="flat", font=self.font_bold)
        s.map("NavActive.TButton", background=[("active", self.SIDEBAR_HOVER)])

        # Buttons
        s.configure("TButton", background=self.SURFACE, foreground=self.TEXT, padding=_px((12, 5)),
                    borderwidth=1, relief="solid", bordercolor=self.BORDER)
        s.map("TButton", background=[("disabled", self.NEUTRAL_SOFT), ("active", self.NEUTRAL_SOFT)],
              foreground=[("disabled", self.FAINT)])
        s.configure("Accent.TButton", background=self.ACCENT, foreground="#FFFFFF", padding=_px((20, 7)),
                    borderwidth=0, font=self.font_bold)
        s.map("Accent.TButton", background=[("disabled", "#93B4F5"), ("active", self.ACCENT_HOVER)],
              foreground=[("disabled", "#F8FAFC")])
        s.configure("Danger.TButton", background=self.SURFACE, foreground=self.DANGER, padding=_px((16, 6)),
                    bordercolor="#F3B4B4", borderwidth=1, relief="solid")
        s.map("Danger.TButton", background=[("active", self.DANGER_SOFT), ("disabled", self.NEUTRAL_SOFT)],
              foreground=[("disabled", self.FAINT)])

        # Inputs
        s.configure("TEntry", fieldbackground=self.SURFACE, padding=_px((6, 4)), bordercolor=self.BORDER)
        s.map("TEntry", bordercolor=[("focus", self.ACCENT)], fieldbackground=[("disabled", self.NEUTRAL_SOFT)],
              foreground=[("disabled", self.FAINT)])
        s.configure("Mono.TEntry", font=self.font_mono)
        s.configure("TCombobox", fieldbackground=self.SURFACE, background=self.SURFACE, padding=_px((6, 4)),
                    arrowcolor=self.MUTED)
        s.map("TCombobox", fieldbackground=[("readonly", self.SURFACE), ("disabled", self.NEUTRAL_SOFT)],
              foreground=[("disabled", self.FAINT)], bordercolor=[("focus", self.ACCENT)])
        s.configure("TSpinbox", fieldbackground=self.SURFACE, padding=_px((6, 4)), arrowcolor=self.MUTED)
        s.map("TSpinbox", fieldbackground=[("disabled", self.NEUTRAL_SOFT)], foreground=[("disabled", self.FAINT)])
        self._indicators(s)
        for name in ("TCheckbutton", "TRadiobutton"):
            s.configure(name, background=self.SURFACE, foreground=self.TEXT, padding=_px((0, 3)), font=self.font_bold)
            s.map(name, foreground=[("disabled", self.FAINT)], background=[("active", self.SURFACE)])
        s.configure("Plain.TRadiobutton", font=self.font)
        s.configure("Segment.TRadiobutton", background=self.SURFACE, foreground=self.MUTED, padding=_px((16, 5)),
                    borderwidth=1, relief="solid", bordercolor=self.BORDER, anchor="center", font=self.font)
        s.layout("Segment.TRadiobutton", s.layout("Toolbutton"))
        s.map("Segment.TRadiobutton", background=[("selected", self.ACCENT), ("active", self.NEUTRAL_SOFT)],
              foreground=[("selected", "#FFFFFF"), ("disabled", self.FAINT)],
              bordercolor=[("selected", self.ACCENT)])
        s.configure("TProgressbar", background=self.ACCENT, troughcolor=self.NEUTRAL_SOFT, borderwidth=0,
                    thickness=_px(6))
        s.configure("Vertical.TScrollbar", background=self.BG, troughcolor=self.BG, borderwidth=0,
                    arrowcolor=self.MUTED)


    # Check box and radio indicators ------------------------------------------------
    def _indicators(self, style):
        """Anti-aliased indicator images drawn in Tk (no image files):
        a rounded box with a white tick, and a ring with a filled centre."""
        size = max(14, int(round(16 * float(self.root.tk.call("tk", "scaling")) / 1.3333)))
        gap = int(round(size * 0.5))
        strong = "#C3C9D2"
        variants = {
            "check_off": ("box", False, self.SURFACE, strong), "check_on": ("box", True, self.ACCENT, self.ACCENT),
            "check_off_dis": ("box", False, self.NEUTRAL_SOFT, self.BORDER),
            "check_on_dis": ("box", True, "#AFC4F2", "#AFC4F2"),
            "radio_off": ("ring", False, self.SURFACE, strong), "radio_on": ("ring", True, self.ACCENT, self.ACCENT),
            "radio_off_dis": ("ring", False, self.NEUTRAL_SOFT, self.BORDER),
            "radio_on_dis": ("ring", True, "#AFC4F2", "#AFC4F2"),
        }
        for name, (shape, on, fill, edge) in variants.items():
            self.images[name] = _draw_indicator(self.root, size, gap, shape, on, fill, edge, self.SURFACE)
        i = self.images
        style.element_create("Glimps.Checkbutton.indicator", "image", i["check_off"],
                             ("disabled", "selected", i["check_on_dis"]), ("disabled", i["check_off_dis"]),
                             ("selected", i["check_on"]))
        style.element_create("Glimps.Radiobutton.indicator", "image", i["radio_off"],
                             ("disabled", "selected", i["radio_on_dis"]), ("disabled", i["radio_off_dis"]),
                             ("selected", i["radio_on"]))
        for widget in ("Checkbutton", "Radiobutton"):
            style.layout("T" + widget, [(widget + ".padding", {"sticky": "nswe", "children": [
                ("Glimps." + widget + ".indicator", {"side": "left", "sticky": ""}),
                (widget + ".focus", {"side": "left", "sticky": "w", "children": [
                    (widget + ".label", {"sticky": "nswe"})]})]})])
        style.layout("Plain.TRadiobutton", style.layout("TRadiobutton"))


def _blend(colours):
    r = sum(int(c[1:3], 16) for c in colours) / len(colours)
    g = sum(int(c[3:5], 16) for c in colours) / len(colours)
    b = sum(int(c[5:7], 16) for c in colours) / len(colours)
    return "#%02x%02x%02x" % (int(round(r)), int(round(g)), int(round(b)))


def _segment_distance(px, py, ax, ay, bx, by):
    dx, dy = bx - ax, by - ay
    t = max(0.0, min(1.0, ((px - ax) * dx + (py - ay) * dy) / float(dx * dx + dy * dy)))
    return ((px - ax - t * dx) ** 2 + (py - ay - t * dy) ** 2) ** 0.5


def _draw_indicator(root, size, gap, shape, on, fill, edge, background):
    """One indicator image, supersampled 4x4 per pixel. ``gap`` pixels of
    background on the right separate it from the label."""
    image = tk.PhotoImage(master=root, width=size + gap, height=size)
    centre = (size - 1) / 2.0
    radius = size / 2.0 - 0.5
    border = max(1.0, size / 16.0)
    tick = [(0.27 * size, 0.53 * size), (0.43 * size, 0.69 * size), (0.74 * size, 0.33 * size)]
    rows = []
    for y in range(size):
        row = []
        for x in range(size):
            samples = []
            for sy in range(4):
                for sx in range(4):
                    px, py = x + (sx + 0.5) / 4.0 - 0.5, y + (sy + 0.5) / 4.0 - 0.5
                    if shape == "ring":
                        d = ((px - centre) ** 2 + (py - centre) ** 2) ** 0.5 - radius
                    else:
                        q = max(abs(px - centre) - (radius - 3), 0), max(abs(py - centre) - (radius - 3), 0)
                        d = (q[0] ** 2 + q[1] ** 2) ** 0.5 - 3 + min(max(abs(px - centre), abs(py - centre))
                                                                     - (radius - 3), 0)
                    if d > 0:
                        samples.append(background)
                    elif on and shape == "ring" and ((px - centre) ** 2 + (py - centre) ** 2) ** 0.5 < size * 0.2:
                        samples.append("#FFFFFF")
                    elif on and shape == "box" and min(_segment_distance(px, py, *tick[0], *tick[1]),
                                                       _segment_distance(px, py, *tick[1], *tick[2])) < size * 0.075:
                        samples.append("#FFFFFF")
                    elif d > -border:
                        samples.append(edge)
                    else:
                        samples.append(fill)
            row.append(_blend(samples))
        row += [background] * gap
        rows.append("{" + " ".join(row) + "}")
    image.put(" ".join(rows))
    return image


# --- Form rows -----------------------------------------------------------------

class FieldRow:
    """The widgets for one ``gui_model.Field`` inside a card.

    Reads and writes the value through Tk variables; ``set_enabled``
    greys the row out and shows the model's reason."""

    LABEL_WIDTH = 210  # pixels at 96 DPI; drawn with _px()

    def __init__(self, app, parent, row, spec):
        self.app, self.spec = app, spec
        self.widgets = []
        self.reason = ttk.Label(parent, style="Reason.TLabel")
        note = spec.note or ""
        kind = spec.kind
        if kind in ("check",):
            self.var = tk.BooleanVar()
            box = ttk.Checkbutton(parent, text=spec.label, variable=self.var)
            box.grid(row=row, column=0, columnspan=3, sticky="w", pady=_px((6, 0)))
            self.widgets.append(box)
            self._note(parent, row + 1, note, column=0, padx=_px((28, 0)))
            self.reason.grid(row=row, column=2, sticky="e")
            return
        label = ttk.Label(parent, text=spec.label, style="Field.TLabel")
        label.grid(row=row, column=0, sticky="nw", pady=_px((9, 0)), padx=_px((0, 16)))
        holder = ttk.Frame(parent, style="Surface.TFrame")
        holder.grid(row=row, column=1, sticky="ew", pady=_px((6, 0)))
        holder.columnconfigure(0, weight=1)
        self.reason.grid(row=row, column=2, sticky="ne", pady=_px((9, 0)))
        builder = getattr(self, "_build_" + kind)
        builder(holder)
        self._note(parent, row + 1, note, column=1)

    def _note(self, parent, row, text, column, padx=_px((0, 0))):
        if text:
            label = ttk.Label(parent, text=text, style="Note.TLabel", wraplength=_px(560), justify="left")
            label.grid(row=row, column=column, columnspan=3 - column, sticky="w", padx=padx, pady=_px((0, 4)))

    # Builders, one per Field.kind ------------------------------------------------
    def _build_folder(self, holder, dialog="folder"):
        self.var = tk.StringVar()
        entry = ttk.Entry(holder, textvariable=self.var)
        entry.grid(row=0, column=0, sticky="ew")
        button = ttk.Button(holder, text="Browse…", command=lambda: self.app.browse(self.var, dialog,
                                                                                 self.spec.label))
        button.grid(row=0, column=1, padx=_px((8, 0)))
        self.widgets += [entry, button]

    def _build_file(self, holder):
        self._build_folder(holder, dialog="file")

    def _build_choice(self, holder):
        self.var = tk.StringVar()
        self.labels = dict(self.spec.choices)
        combo = ttk.Combobox(holder, state="readonly", values=[label for _, label in self.spec.choices],
                             width=22)
        combo.grid(row=0, column=0, sticky="w")
        combo.bind("<<ComboboxSelected>>", lambda _e: self.var.set(
            next(k for k, v in self.spec.choices if v == combo.get())))
        self.var.trace_add("write", lambda *_: combo.set(self.labels.get(self.var.get(), "")))
        self.widgets.append(combo)

    def _build_segmented(self, holder):
        self.var = tk.StringVar()
        bar = ttk.Frame(holder, style="Surface.TFrame")
        bar.grid(row=0, column=0, sticky="w")
        for column, (key, label) in enumerate(self.spec.choices):
            button = ttk.Radiobutton(bar, text=label, value=key, variable=self.var, style="Segment.TRadiobutton",
                                     width=10)
            button.grid(row=0, column=column)
            self.widgets.append(button)

    def _build_percent(self, holder):
        self.var = tk.StringVar()
        frame = ttk.Frame(holder, style="Surface.TFrame")
        frame.grid(row=0, column=0, sticky="w")
        spin = ttk.Spinbox(frame, from_=1, to=100, increment=1, textvariable=self.var, width=6)
        spin.grid(row=0, column=0)
        ttk.Label(frame, text="% of genomes", style="Surface.TLabel").grid(row=0, column=1, padx=_px((8, 0)))
        self.widgets.append(spin)

    def _build_number(self, holder):
        self.var = tk.StringVar()
        frame = ttk.Frame(holder, style="Surface.TFrame")
        frame.grid(row=0, column=0, sticky="w")
        spin = ttk.Spinbox(frame, from_=1, to=max(512, model.cpu_count()), increment=1, textvariable=self.var,
                           width=6)
        spin.grid(row=0, column=0)
        ttk.Label(frame, text="of %d available" % model.cpu_count(), style="Note.TLabel").grid(
            row=0, column=1, padx=_px((8, 0)))
        self.widgets.append(spin)

    def _build_seed(self, holder):
        self.var = tk.StringVar()
        entry = ttk.Entry(holder, textvariable=self.var, width=14)
        entry.grid(row=0, column=0, sticky="w")
        self.widgets.append(entry)

    def _build_text(self, holder):
        self.var = tk.StringVar()
        entry = ttk.Entry(holder, textvariable=self.var, width=14)
        entry.grid(row=0, column=0, sticky="w")
        self.widgets.append(entry)

    def _build_mode(self, holder):
        self.var = tk.StringVar()
        self.target = tk.StringVar()
        self.marker = tk.StringVar()
        options = ((model.CORE, "Core genome", "Find the families shared by your genomes automatically."),
                   (model.TARGET, "Target proteins", "Use families matching proteins in a FASTA file."),
                   (model.MARKER, "GTDB marker set", "Use a predefined set of GTDB marker protein families."))
        self.mode_widgets = {}
        row = 0
        for key, label, note in options:
            radio = ttk.Radiobutton(holder, text=label, value=key, variable=self.var)
            radio.grid(row=row, column=0, sticky="w", pady=(0 if row == 0 else 8, 0))
            ttk.Label(holder, text=note, style="Note.TLabel").grid(row=row + 1, column=0, sticky="w",
                                                                   padx=_px((28, 0)))
            self.widgets.append(radio)
            row += 2
            if key == model.TARGET:
                frame = ttk.Frame(holder, style="Surface.TFrame")
                frame.grid(row=row, column=0, sticky="ew", padx=_px((28, 0)), pady=_px((4, 0)))
                frame.columnconfigure(0, weight=1)
                entry = ttk.Entry(frame, textvariable=self.target)
                entry.grid(row=0, column=0, sticky="ew")
                button = ttk.Button(frame, text="Browse…",
                                    command=lambda: self.app.browse(self.target, "file", "Target proteins"))
                button.grid(row=0, column=1, padx=_px((8, 0)))
                self.mode_widgets[key] = [entry, button]
                row += 1
            elif key == model.MARKER:
                labels = [model.MARKER_LABELS[c] for c in model.ACTIONS["Marker_Proteins"].choices]
                combo = ttk.Combobox(holder, state="readonly", values=labels, width=30)
                combo.grid(row=row, column=0, sticky="w", padx=_px((28, 0)), pady=_px((4, 0)))
                combo.bind("<<ComboboxSelected>>", lambda _e, c=combo: self.marker.set(
                    next(k for k, v in model.MARKER_LABELS.items() if v == c.get())))
                self.marker.trace_add("write", lambda *_, c=combo: c.set(
                    model.MARKER_LABELS.get(self.marker.get(), "")))
                self.mode_widgets[key] = [combo]
                row += 1

    # Values -------------------------------------------------------------------------
    def _show_implied(self, value):
        """Shows a value another option fixes, without losing the user's
        own choice. (No option currently implies another — see
        gui_model.IMPLIED.)"""
        forced = getattr(self, "_own_value", None) is not None
        if value is not None and not forced:
            self._own_value = (self.var.get(),)
            self.var.set((not value) if self.spec.invert else value)
        elif value is None and forced:
            own, self._own_value = self._own_value[0], None
            self.var.set(own)

    def get(self, values):
        kind, dest = self.spec.kind, self.spec.dest
        raw = self.var.get()
        if getattr(self, "_own_value", None) is not None:
            raw = self._own_value[0]  # the displayed value is implied, not chosen
        if kind == "check":
            values[dest] = (not raw) if self.spec.invert else bool(raw)
        elif kind == "percent":
            values[dest] = _clamp_int(raw, 1, 100, values.get(dest, 80))
        elif kind == "number":
            values[dest] = _clamp_int(raw, 1, 4096, values.get(dest, model.cpu_count()))
        elif kind == "seed":
            text = str(raw).strip()
            values[dest] = int(text) if text.lstrip("-").isdigit() else None
        elif kind == "mode":
            values["mode"] = raw or model.CORE
            values["Target_Proteins"] = self.target.get().strip()
            values["Marker_Proteins"] = self.marker.get()
        else:
            values[dest] = str(raw).strip()

    def set(self, values):
        kind, dest = self.spec.kind, self.spec.dest
        if kind == "check":
            value = bool(values.get(dest))
            self.var.set((not value) if self.spec.invert else value)
        elif kind == "mode":
            self.var.set(values.get("mode", model.CORE))
            self.target.set(values.get("Target_Proteins", "") or "")
            self.marker.set(values.get("Marker_Proteins", "") or "")
        else:
            value = values.get(dest)
            self.var.set("" if value is None else str(value))

    def set_enabled(self, reason):
        state = ["disabled"] if reason else ["!disabled"]
        for widget in self.widgets:
            if isinstance(widget, ttk.Combobox):
                widget.configure(state="disabled" if reason else "readonly")
            else:
                widget.state(state)
        self.reason.configure(text=reason or "")
        self._show_implied(model.implied_value(self.spec.dest, self.app.values) if reason else None)
        if self.spec.kind == "mode":
            for key, widgets in self.mode_widgets.items():
                on = self.var.get() == key
                for widget in widgets:
                    if isinstance(widget, ttk.Combobox):
                        widget.configure(state="readonly" if on else "disabled")
                    else:
                        widget.state(["!disabled"] if on else ["disabled"])


def _clamp_int(raw, low, high, fallback):
    try:
        return max(low, min(high, int(float(str(raw).strip()))))
    except ValueError:
        return fallback


class ToolRow:
    """One row of the Tools page: path, Browse, and a live status chip."""

    def __init__(self, app, parent, row, spec):
        self.app, self.spec = app, spec
        self.var = tk.StringVar()
        ttk.Label(parent, text=spec.label, style="Field.TLabel").grid(row=row, column=0, sticky="w",
                                                                      pady=_px((8, 2)), padx=_px((0, 16)))
        entry = ttk.Entry(parent, textvariable=self.var, style="Mono.TEntry")
        entry.grid(row=row, column=1, sticky="ew", pady=_px((8, 2)))
        ttk.Button(parent, text="Browse…", command=lambda: app.browse(self.var, "file", spec.label)).grid(
            row=row, column=2, padx=_px(8))
        self.chip = ttk.Label(parent, style="ChipOff.TLabel", width=11, anchor="center")
        self.chip.grid(row=row, column=3, sticky="w")
        ttk.Label(parent, text=spec.note, style="Note.TLabel").grid(row=row + 1, column=1, columnspan=3,
                                                                    sticky="w", pady=_px((0, 6)))

    def get(self, values):
        values[self.spec.dest] = self.var.get().strip()

    def set(self, values):
        self.var.set(values.get(self.spec.dest, "") or "")

    def show_status(self, needed, resolved):
        if resolved and needed:
            self.chip.configure(text="Found", style="ChipOk.TLabel")
        elif needed:
            self.chip.configure(text="Missing", style="ChipBad.TLabel")
        elif resolved:
            self.chip.configure(text="Not needed", style="ChipOff.TLabel")
        else:
            self.chip.configure(text="Not needed", style="ChipOff.TLabel")

    def set_enabled(self, reason):
        pass


# --- Scrollable page -------------------------------------------------------------

class ScrollPage(ttk.Frame):
    """A vertically scrolling page whose content fills the width."""

    def __init__(self, parent, theme):
        super().__init__(parent)
        self.canvas = tk.Canvas(self, background=theme.BG, highlightthickness=0, borderwidth=0)
        self.scrollbar = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.inner = ttk.Frame(self.canvas, padding=_px((32, 26, 32, 32)))
        self._window = self.canvas.create_window((0, 0), window=self.inner, anchor="nw")
        self.canvas.configure(yscrollcommand=self.scrollbar.set)
        self.canvas.grid(row=0, column=0, sticky="nsew")
        self.scrollbar.grid(row=0, column=1, sticky="ns")
        self.rowconfigure(0, weight=1)
        self.columnconfigure(0, weight=1)
        self.inner.bind("<Configure>", lambda _e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self.canvas.bind("<Configure>", lambda e: self.canvas.itemconfigure(self._window, width=e.width))
        for sequence in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            self.bind_all(sequence, self._wheel, add="+")

    def _wheel(self, event):
        if not self.winfo_ismapped():
            return
        widget = self.winfo_containing(event.x_root, event.y_root)
        if widget is None or not str(widget).startswith(str(self)):
            return
        if event.num == 4:
            delta = -1
        elif event.num == 5:
            delta = 1
        else:
            delta = -1 if event.delta > 0 else 1
        self.canvas.yview_scroll(delta * 3, "units")


# --- Application -------------------------------------------------------------------

class App(ttk.Frame):
    """The GLIMPS window."""

    POLL_MS = 100

    def __init__(self, root, run_mainloop=True, settings_path=None, command=None):
        super().__init__(root)
        self.root = root
        self.settings_path = settings_path
        self.command = command
        self.theme = Theme(root)
        self.values = model.load_settings(settings_path)
        self.rows = {}
        self.run = None
        self.run_state = "idle"
        self.run_stages = []
        self.stage_index = None
        self._carry = ""
        self._refreshing = False

        root.title("GLIMPS")
        self._size_window(root)
        root.protocol("WM_DELETE_WINDOW", self.close)
        self.grid(row=0, column=0, sticky="nsew")
        root.rowconfigure(0, weight=1)
        root.columnconfigure(0, weight=1)
        self.columnconfigure(1, weight=1)
        self.rowconfigure(0, weight=1)

        self._build_sidebar()
        self.content = ttk.Frame(self)
        self.content.grid(row=0, column=1, sticky="nsew")
        self.content.rowconfigure(0, weight=1)
        self.content.columnconfigure(0, weight=1)
        self.pages = {}
        for page in model.PAGES:
            self.pages[page.key] = self._build_form_page(page)
        self.pages["run"] = self._build_run_page()
        self._build_footer()

        for row in self.rows.values():
            row.set(self.values)
            row.var.trace_add("write", self._on_change)
            for extra in ("target", "marker"):
                if hasattr(row, extra):
                    getattr(row, extra).trace_add("write", self._on_change)
        self.show_page("setup")
        self.refresh()
        if run_mainloop:
            root.mainloop()

    # Layout ---------------------------------------------------------------------------
    @staticmethod
    def _size_window(root):
        """1120x780 at 96 DPI, scaled, but never larger than 92% of the screen."""
        screen_w, screen_h = root.winfo_screenwidth(), root.winfo_screenheight()
        width = min(_px(1120), int(screen_w * 0.92))
        height = min(_px(780), int(screen_h * 0.92))
        root.geometry("%dx%d" % (width, height))
        root.minsize(min(_px(900), width), min(_px(600), height))

    def _build_sidebar(self):
        bar = ttk.Frame(self, style="Sidebar.TFrame", width=_px(220))
        bar.grid(row=0, column=0, rowspan=2, sticky="nsw")
        bar.grid_propagate(False)
        bar.columnconfigure(0, weight=1)
        ttk.Label(bar, text="GLIMPS", style="Brand.TLabel").grid(row=0, column=0, sticky="w", padx=_px(18),
                                                                  pady=_px((22, 0)))
        ttk.Label(bar, text="Core-genome phylogenomics", style="BrandSub.TLabel").grid(
            row=1, column=0, sticky="w", padx=_px(18))
        self.version_label = ttk.Label(bar, text="", style="BrandVersion.TLabel")
        self.version_label.grid(row=2, column=0, sticky="w", padx=_px(18), pady=_px((10, 22)))
        self.nav = {}
        for index, page in enumerate(model.PAGES):
            button = ttk.Button(bar, text=page.title, style="Nav.TButton",
                                command=lambda key=page.key: self.show_page(key))
            button.grid(row=3 + index, column=0, sticky="ew")
            self.nav[page.key] = button
        bar.rowconfigure(3 + len(model.PAGES), weight=1)
        run_button = ttk.Button(bar, text="Run", style="Nav.TButton", command=lambda: self.show_page("run"))
        run_button.grid(row=4 + len(model.PAGES), column=0, sticky="ew", pady=_px((0, 18)))
        self.nav["run"] = run_button

    def _card(self, parent, title, description=""):
        card = ttk.Frame(parent, style="Card.TFrame", padding=_px((22, 16, 22, 18)))
        card.pack(fill="x", pady=_px((0, 16)))
        ttk.Label(card, text=title, style="H2.TLabel").grid(row=0, column=0, columnspan=3, sticky="w")
        if description:
            ttk.Label(card, text=description, style="Note.TLabel").grid(row=1, column=0, columnspan=3,
                                                                        sticky="w", pady=_px((2, 0)))
        card.columnconfigure(1, weight=1)
        card.columnconfigure(0, minsize=_px(FieldRow.LABEL_WIDTH))
        return card

    def _page_header(self, parent, title, subtitle):
        ttk.Label(parent, text=title, style="Title.TLabel").pack(anchor="w")
        ttk.Label(parent, text=subtitle, style="Subtitle.TLabel").pack(anchor="w", pady=_px((2, 20)))

    def _build_form_page(self, page):
        frame = ScrollPage(self.content, self.theme)
        frame.grid(row=0, column=0, sticky="nsew")
        self._page_header(frame.inner, page.title, page.subtitle)
        for section in page.sections:
            card = self._card(frame.inner, section.title, section.description)
            if page.key == "tools":
                card.columnconfigure(0, minsize=_px(0))
                card.columnconfigure(1, weight=1, minsize=_px(260))
                for index, spec in enumerate(section.fields):
                    self.rows[spec.dest] = ToolRow(self, card, 2 + index * 2, spec)
                continue
            row = 2
            for spec in section.fields:
                self.rows[spec.dest] = FieldRow(self, card, row, spec)
                row += 2
        return frame

    def _build_run_page(self):
        page = ttk.Frame(self.content, padding=_px((32, 26, 32, 24)))
        page.grid(row=0, column=0, sticky="nsew")
        page.columnconfigure(0, weight=1)
        page.rowconfigure(3, weight=1)
        header = ttk.Frame(page)
        header.grid(row=0, column=0, sticky="ew")
        header.columnconfigure(0, weight=1)
        ttk.Label(header, text="Run", style="Title.TLabel").grid(row=0, column=0, sticky="w")
        self.status_chip = ttk.Label(header, text="Not started", style="ChipOff.TLabel")
        self.status_chip.grid(row=0, column=1, sticky="e")
        self.elapsed = ttk.Label(header, text="", style="Subtitle.TLabel")
        self.elapsed.grid(row=1, column=0, sticky="w", pady=_px((2, 16)))

        card = ttk.Frame(page, style="Card.TFrame", padding=_px((20, 14, 20, 16)))
        card.grid(row=1, column=0, sticky="ew")
        card.columnconfigure(0, weight=1)
        self.banner = ttk.Label(card, text="Set up the run, then press Run pipeline.", style="Banner.TLabel")
        self.banner.grid(row=0, column=0, sticky="w")
        self.stepper = ttk.Frame(card, style="Surface.TFrame")
        self.stepper.grid(row=1, column=0, sticky="w", pady=_px((12, 10)))
        self.progress = ttk.Progressbar(card, mode="indeterminate")
        self.progress.grid(row=2, column=0, sticky="ew")

        actions = ttk.Frame(page)
        actions.grid(row=2, column=0, sticky="ew", pady=_px((14, 10)))
        self.cancel_button = ttk.Button(actions, text="Cancel run", style="Danger.TButton", command=self.cancel)
        self.cancel_button.grid(row=0, column=0)
        self.open_button = ttk.Button(actions, text="Open results folder", command=self.open_results)
        self.open_button.grid(row=0, column=1, padx=_px(8))
        self.copy_log_button = ttk.Button(actions, text="Copy log", command=self.copy_log)
        self.copy_log_button.grid(row=0, column=2)

        log_frame = ttk.Frame(page, style="Card.TFrame")
        log_frame.grid(row=3, column=0, sticky="nsew")
        log_frame.rowconfigure(0, weight=1)
        log_frame.columnconfigure(0, weight=1)
        self.log = tk.Text(log_frame, wrap="word", state="disabled", background=self.theme.LOG_BG,
                           foreground=self.theme.LOG_TEXT, insertbackground=self.theme.LOG_TEXT,
                           font=self.theme.font_mono, borderwidth=0, highlightthickness=0, padx=_px(14), pady=_px(12))
        self.log.grid(row=0, column=0, sticky="nsew")
        scroll = ttk.Scrollbar(log_frame, orient="vertical", command=self.log.yview)
        scroll.grid(row=0, column=1, sticky="ns")
        self.log.configure(yscrollcommand=scroll.set)
        self.log.tag_configure("err", foreground=self.theme.LOG_ERR)
        self.log.tag_configure("head", foreground=self.theme.LOG_HEAD,
                               font=(self.theme.font_mono[0], self.theme.font_mono[1], "bold"))
        self.log.tag_configure("cmd", foreground="#A5B4FC")
        self._set_run_controls()
        return page

    def _build_footer(self):
        bar = ttk.Frame(self, style="Footer.TFrame", padding=_px((24, 12)))
        bar.grid(row=1, column=1, sticky="ew")
        bar.columnconfigure(1, weight=1)
        ttk.Label(bar, text="Command", style="FooterLabel.TLabel").grid(row=0, column=0, padx=_px((0, 10)))
        self.command_var = tk.StringVar()
        entry = ttk.Entry(bar, textvariable=self.command_var, state="readonly", style="Mono.TEntry")
        entry.grid(row=0, column=1, sticky="ew")
        ttk.Button(bar, text="Copy", command=self.copy_command).grid(row=0, column=2, padx=_px((8, 16)))
        self.run_button = ttk.Button(bar, text="Run pipeline", style="Accent.TButton", command=self.start_run)
        self.run_button.grid(row=0, column=3)

    # Navigation and state -----------------------------------------------------------
    def show_page(self, key):
        self.pages[key].tkraise()
        for name, button in self.nav.items():
            button.configure(style="NavActive.TButton" if name == key else "Nav.TButton")
        self.current_page = key

    def _on_change(self, *_):
        if not self._refreshing:
            self.after_idle(self.refresh)

    def read_values(self):
        values = dict(self.values)
        for row in self.rows.values():
            row.get(values)
        return values

    def refresh(self):
        """Re-reads the form, applies the model's rules and updates the
        tool chips and the command preview."""
        if self._refreshing:
            return
        self._refreshing = True
        try:
            self.values = self.read_values()
            for dest, row in self.rows.items():
                row.set_enabled(model.disabled_reason(dest, self.values))
            for dest, (needed, resolved) in model.tool_status(self.values).items():
                self.rows[dest].show_status(needed, resolved)
            self.command_var.set(model.format_command(model.build_argv(self.values)))
            self.version_label.configure(text="%s · %s" % (
                dict(model.field_by_dest()["engine"].choices).get(
                    self.values.get("engine"), ""), GLIMPS_VERSION))
        finally:
            self._refreshing = False

    def browse(self, variable, dialog, title):
        current = variable.get()
        start = current if os.path.isdir(current) else (os.path.dirname(current) or os.path.expanduser("~"))
        if dialog == "folder":
            path = filedialog.askdirectory(title=title, initialdir=start, parent=self.root)
        else:
            path = filedialog.askopenfilename(title=title, initialdir=start, parent=self.root)
        if path:
            variable.set(os.path.normpath(path))

    def copy_command(self):
        self.root.clipboard_clear()
        self.root.clipboard_append(self.command_var.get())

    def copy_log(self):
        self.root.clipboard_clear()
        self.root.clipboard_append(self.log.get("1.0", "end-1c"))

    # Running --------------------------------------------------------------------------
    def start_run(self):
        if self.run_state == "running":
            self.show_page("run")
            return
        self.refresh()
        errors, warnings = model.validate(self.values)
        if errors:
            messagebox.showerror("Check the settings", "\n\n".join(errors), parent=self.root)
            return
        if warnings and not messagebox.askokcancel("Before you run", "\n\n".join(warnings) + "\n\nRun anyway?",
                                                   parent=self.root):
            return
        model.save_settings(self.values, self.settings_path)
        argv = model.build_argv(self.values)
        self._clear_log()
        self._append("$ " + model.format_command(argv) + "\n\n", "cmd")
        self.run_stages = model.stages_for(self.values)
        self.stage_index = None
        self._carry = ""
        self._draw_stepper()
        try:
            self.run = model.PipelineRun(argv, command=self.command)
        except OSError as err:
            messagebox.showerror("Could not start GLIMPS", str(err), parent=self.root)
            return
        self.run_state = "running"
        self.started = time.time()
        self.progress.configure(mode="indeterminate", value=0)
        self.progress.start(12)
        self.banner.configure(text="Running…", foreground=self.theme.TEXT)
        self.status_chip.configure(text="Running", style="ChipRun.TLabel")
        self._set_run_controls()
        self.show_page("run")
        self.after(self.POLL_MS, self._poll)

    def _poll(self):
        if self.run is None:
            return
        for tag, text in self.run.events():
            self._consume(tag, text)
        self.elapsed.configure(text="Elapsed " + _duration(time.time() - self.started))
        code = self.run.returncode
        if code is None:
            self.after(self.POLL_MS, self._poll)
        else:
            self._finish(code)

    def _consume(self, tag, text):
        window = self._carry + text
        index = model.stage_in(window, self.run_stages)
        if index is not None and (self.stage_index is None or index > self.stage_index):
            self.stage_index = index
            self._draw_stepper()
        self._carry = window[-200:]
        for line in text.splitlines(True):
            style = "err" if tag == "err" else ("head" if line.strip().startswith(":::") else None)
            self._append(line, style)

    def _finish(self, code):
        self.progress.stop()
        self.progress.configure(mode="determinate", maximum=100)
        cancelled = self.run.cancelled
        self.run_state = "cancelled" if cancelled else ("done" if code == 0 else "failed")
        self.progress["value"] = 100 if (code == 0 and not cancelled) else 0
        if self.run_state == "done":
            self.stage_index = len(self.run_stages) - 1
            self.banner.configure(text="Finished. Results are in " + self.values["Output_Directory"],
                                  foreground=self.theme.SUCCESS)
            self.status_chip.configure(text="Finished", style="ChipOk.TLabel")
        elif cancelled:
            self.banner.configure(text="Cancelled. Turn on Resume in Run setup to continue later.",
                                  foreground=self.theme.MUTED)
            self.status_chip.configure(text="Cancelled", style="ChipOff.TLabel")
        else:
            self.banner.configure(text="The run stopped with an error. See the log below and Logs/ in the "
                                       "output folder.", foreground=self.theme.DANGER)
            self.status_chip.configure(text="Failed", style="ChipBad.TLabel")
        self._draw_stepper()
        self._set_run_controls()

    def cancel(self):
        if self.run_state != "running":
            return
        if messagebox.askyesno("Cancel run", "Stop the pipeline? You can resume it later.", parent=self.root):
            self.banner.configure(text="Stopping…")
            self.run.cancel()

    def open_results(self):
        target = os.path.join(self.values.get("Output_Directory", ""), "GLIMPSe Output")
        if not os.path.isdir(target):
            target = self.values.get("Output_Directory", "")
        if not model.open_folder(target):
            messagebox.showinfo("Results", "Results are in:\n" + target, parent=self.root)

    def _set_run_controls(self):
        running = self.run_state == "running"
        self.cancel_button.state(["!disabled"] if running else ["disabled"])
        self.open_button.state(["!disabled"] if self.run_state == "done" else ["disabled"])
        if hasattr(self, "run_button"):
            self.run_button.configure(text="View run" if running else "Run pipeline")
        self.nav["run"].configure(text="Run  •" if running else "Run")

    def _draw_stepper(self):
        for child in self.stepper.winfo_children():
            child.destroy()
        failed = self.run_state == "failed"
        for index, (_, label, _) in enumerate(self.run_stages):
            if self.stage_index is None or index > self.stage_index:
                mark, style = "○", "StepTodo.TLabel"
            elif index < self.stage_index or self.run_state == "done":
                mark, style = "✓", "StepDone.TLabel"
            elif failed:
                mark, style = "✕", "StepFail.TLabel"
            else:
                mark, style = "●", "StepActive.TLabel"
            ttk.Label(self.stepper, text="%s  %s" % (mark, label), style=style).grid(
                row=0, column=index * 2, sticky="w")
            if index < len(self.run_stages) - 1:
                ttk.Label(self.stepper, text="  —  ", style="Sep.TLabel").grid(row=0, column=index * 2 + 1)

    def _clear_log(self):
        self.log.configure(state="normal")
        self.log.delete("1.0", "end")
        self.log.configure(state="disabled")

    def _append(self, text, tag=None):
        at_end = self.log.yview()[1] >= 0.999
        self.log.configure(state="normal")
        self.log.insert("end", text, tag or ())
        self.log.configure(state="disabled")
        if at_end:
            self.log.see("end")

    def close(self):
        if self.run_state == "running":
            if not messagebox.askyesno("Quit GLIMPS", "A run is in progress. Stop it and quit?", parent=self.root):
                return
            self.run.cancel()
        self.refresh()
        model.save_settings(self.values, self.settings_path)
        self.root.destroy()


def _duration(seconds):
    seconds = int(seconds)
    hours, rest = divmod(seconds, 3600)
    minutes, seconds = divmod(rest, 60)
    return "%d:%02d:%02d" % (hours, minutes, seconds) if hours else "%d:%02d" % (minutes, seconds)


# Name kept for scripts that imported the old class.
GUI = App


def _enable_high_dpi():
    """Windows: declare DPI awareness before Tk starts, so text is drawn
    at the screen's real resolution (sharp, not bitmap-stretched) and Tk's
    scaling reports the DPI that _ui_scale() turns into pixel sizes."""
    if sys.platform.startswith("win"):
        import ctypes
        try:
            ctypes.windll.shcore.SetProcessDpiAwareness(1)  # Windows 8.1+
        except (AttributeError, OSError):
            try:
                ctypes.windll.user32.SetProcessDPIAware()  # Windows Vista-8
            except (AttributeError, OSError):
                pass


def main():
    _enable_high_dpi()
    root = tk.Tk()
    App(root)


if __name__ == "__main__":
    main()
