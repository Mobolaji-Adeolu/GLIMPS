# GLIMPS Phase 3 — Modernization Notes

Branch: `python3-port`. Phase 3 follows Phases 1–2 (see
`PORTING_NOTES.md` and `PHASE2_NOTES.md`), under BJ's go-ahead of
2026-12-14 ("Proceed with Phase 3"). One logical commit per item;
the full test suite and `py_compile` were run after **every** item
(BJ's standing rule). The bundled `Dependencies/` binaries were
never executed. Every deliberate behaviour change is listed
explicitly in the item that made it; the preserved legacy quirks
(the `OUBZJX` ambiguous-character handling, float `choices=` for
`-d`, the `check_negative` name) were not touched.

## Item 1 — GUI testability (headless construction)

**Problem** (PORTING_NOTES blocker 7): `GUI.__init__` created three
`multiprocessing.Manager().Queue()` objects and entered
`mainloop()` at the end of construction, so the GUI could not be
instantiated in a test at all; it was compile-checked only.

**Change** (`GLIMPS_UI.py`, CRLF endings preserved): two new
keyword-only-in-practice constructor parameters on `GUI`:

- `queue_factory=None` — when `None` (the default), each of the
  three queues is created exactly as before, one
  `multiprocessing.Manager().Queue()` call per queue. Tests may pass
  e.g. `queue.Queue` to avoid spawning manager processes.
- `run_mainloop=True` — when `True` (the default), construction ends
  with `self.parent.mainloop()` exactly as before. Tests pass
  `False` so construction returns.

No other GUI code changed; `main()` calls `GUI(root)` with the
defaults, so behaviour on a real display is unchanged (BJ confirmed
the GUI opens on Windows with the pre-Phase 3 code; the defaults are
pinned by a signature test so the legacy path cannot drift).

**Tests** (`tests/test_ui.py`, +5): constructor-default signature
pin; `AsyncTask` flag conversions (display-free; encodes the legacy
percentage→fraction distribution scaling and the Phylogeny→No_Tree
inversion as-is); `ScriptOutput` tagged writing against a duck-typed
window; and full GUI construction with an injected queue factory,
patched `Prepare_Dependencies`, and `run_mainloop=False`. The
construction test skips cleanly when Tk cannot connect to a display
(headless CI); under `xvfb-run` it constructs the real GUI and
passes. Suite after this item: **74 passed, 2 skipped** in the plain
venv (e2e + GUI construction skip); **5/5 UI tests pass** under
xvfb.
