#!/usr/bin/env python3
"""Compare finished GLIMPS runs (e.g. the scaling study's mod50 and leg50 folders).

Standard library only. Usage:

    python3 scripts/compare_runs.py --v2 ~/workspace/glimps-phase6/scaling50/mod50 \
                                --v1 ~/workspace/glimps-phase6/scaling50/leg50

Point --v2/--v1 at the GLIMPS output folder (the one holding Data/, Logs/
and "GLIMPSe Output/"). Either may be given alone. --modern and --legacy
are accepted as the older names for --v2 and --v1.

What it reports
---------------
GLIMPS v2 run
  1. Is the stage 1 (--fast) tree the same as the stage 2 (full-search) tree?
     This is the question --Fast_Phylogeny rests on (it reports the
     stage 1 tree with SH-aLRT and skips the stage 2 search); so far it
     is shown only on simulated data up to 48 taxa. Gives RF distance, log-likelihoods and
     the splits that differ.
  2. How stage 2 stopped: iterations, the last improving iteration, and any
     "UFBoot does not converge" notes. If stage 2 stopped near 100
     unsuccessful iterations with no such notes, UFBoot did not lengthen the
     search, so the stage 2 time is the ML search itself.
  3. IQ-TREE's own RAM estimates ("NOTE: ... MB RAM ... is required").
  4. Support counts against the project thresholds (SH-aLRT >= 80,
     UFBoot >= 95).
GLIMPS v1 run
  5. SH-like support counts. Before the 2026-12-18 fix, the GLIMPS v1
     Final_Tree.nwk lost RAxML's supports whenever DendroPy was installed;
     the script then reads Data/Phylogenetic Trees/RAxML_fastTreeSH_Support.SH.
Both
  6. Do the GLIMPS v2 and v1 final trees agree? RF distance and each differing
     split with its support in the tree that has it.
"""

import argparse
import os
import re
import sys

TREE_DIR = os.path.join("Data", "Phylogenetic Trees")
FINAL = os.path.join("GLIMPSe Output", "Final_Tree.nwk")


# --- Newick ------------------------------------------------------------------

def parse_clades(newick):
    """[(frozenset of tips below, label)] for every closing parenthesis,
    plus the tip set. RAxML's bracketed labels ((...):0.1[95]) are read
    as the clade's label."""
    text = newick.strip().rstrip(";")
    clades, stack, tips, i = [], [[]], [], 0
    while i < len(text):
        ch = text[i]
        if ch == "(":
            stack.append([])
            i += 1
        elif ch == ")":
            i += 1
            j = i
            while j < len(text) and text[j] not in ":,()[;":
                j += 1
            label = text[i:j].strip()
            i = j
            if i < len(text) and text[i] == ":":
                j = i + 1
                while j < len(text) and text[j] not in ",()[;":
                    j += 1
                i = j
            if i < len(text) and text[i] == "[":
                j = text.index("]", i)
                if not label:
                    label = text[i + 1:j]
                i = j + 1
            below = stack.pop()
            stack[-1].extend(below)
            clades.append((frozenset(below), label))
        elif ch in ", \n\t":
            i += 1
        elif ch == ":":
            i += 1
            while i < len(text) and text[i] not in ",()[;":
                i += 1
        elif ch == "[":
            i = text.index("]", i) + 1
        else:
            j = i
            while j < len(text) and text[j] not in ":,()[;":
                j += 1
            name = text[i:j].strip().strip("'\"")
            stack[-1].append(name)
            tips.append(name)
            i = j
    return clades, frozenset(tips)


def splits(newick):
    """{unrooted split key: label} for every internal branch."""
    clades, tips = parse_clades(newick)
    reference = min(tips)
    out = {}
    for below, label in clades:
        if 1 < len(below) < len(tips) - 1:
            key = below if reference not in below else tips - below
            if key not in out or (label and not out[key]):
                out[key] = label
    return out, tips


def read_tree(path):
    with open(path) as handle:
        return handle.read().strip()


def rf(a, b):
    sa, sb = set(a), set(b)
    diff = len(sa ^ sb)
    total = len(sa) + len(sb)
    return diff, (diff / total if total else 0.0)


def short(split, tips, limit=6):
    side = sorted(split if len(split) <= len(tips) / 2 else tips - split)
    return "{" + ", ".join(side[:limit]) + (", ..." if len(side) > limit else "") + "}"


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


# --- Logs --------------------------------------------------------------------

def grab(path, pattern, cast=str, every=False):
    if not os.path.exists(path):
        return [] if every else None
    with open(path, errors="replace") as handle:
        found = re.findall(pattern, handle.read())
    if every:
        return [cast(x) for x in found]
    return cast(found[-1]) if found else None


def iqtree_logs(run):
    tree = os.path.join(run, TREE_DIR)
    return (os.path.join(tree, "IQTree_stage1.log"), os.path.join(tree, "IQTree.log"),
            os.path.join(tree, "IQTree_stage1.iqtree"), os.path.join(tree, "IQTree.iqtree"))


# --- Reports -------------------------------------------------------------------

def modern_report(run):
    print("=" * 72)
    print("GLIMPS v2 RUN:", run)
    tree_dir = os.path.join(run, TREE_DIR)
    stage1_path = os.path.join(tree_dir, "IQTree_stage1.treefile")
    stage2_path = os.path.join(tree_dir, "IQTree.treefile")
    if not (os.path.exists(stage1_path) and os.path.exists(stage2_path)):
        print("  stage 1 / stage 2 treefiles not found in", tree_dir)
        return None
    s1, tips1 = splits(read_tree(stage1_path))
    s2, tips2 = splits(read_tree(stage2_path))
    log1, log2, rep1, rep2 = iqtree_logs(run)

    print("\n1. Stage 1 (--fast) tree vs stage 2 (full search) tree  [basis of --Fast_Phylogeny]")
    if tips1 != tips2:
        print("  Tip sets differ; cannot compare.")
    else:
        diff, norm = rf(s1, s2)
        print("  taxa %d, internal branches %d" % (len(tips1), len(s2)))
        print("  RF distance %d (normalised %.3f) -> %s" % (diff, norm, "IDENTICAL topology" if diff == 0
                                                               else "DIFFERENT topology"))
        l1 = grab(rep1, r"Log-likelihood of the tree:\s*(-?[0-9.]+)", float)
        l2 = grab(log2, r"BEST SCORE FOUND\s*:\s*(-?[0-9.]+)", float) or \
            grab(rep2, r"Log-likelihood of the tree:\s*(-?[0-9.]+)", float)
        if l1 is not None and l2 is not None:
            print("  logL stage 1 %.3f | stage 2 %.3f | difference %.3f" % (l1, l2, l2 - l1))
            print("  (stage 1 is scored with alpha free, stage 2 with it fixed at stage 1's value;"
                  " both use LG+F+G4)")
        for key in sorted(set(s2) - set(s1), key=len):
            print("  only in stage 2: %s  SH-aLRT/UFBoot %s" % (short(key, tips2), s2[key] or "?"))
        for key in sorted(set(s1) - set(s2), key=len):
            print("  only in stage 1: %s" % short(key, tips1))

    print("\n2. How stage 2 stopped")
    iterations = grab(log2, r"TREE SEARCH COMPLETED AFTER (\d+) ITERATIONS", int)
    better = grab(log2, r"BETTER TREE FOUND at iteration (\d+)", int, every=True)
    nonconv = grab(log2, r"UFBoot does not converge", every=True)
    wall2 = grab(log2, r"Total wall-clock time used:\s*([0-9.]+)", float)
    print("  iterations: %s | last improvement at iteration: %s | 'UFBoot does not converge' notes: %d"
          % (iterations, better[-1] if better else "none after the start", len(nonconv)))
    if wall2:
        print("  stage 2 wall-clock: %.0f s" % wall2)
    if iterations is not None and not nonconv:
        print("  -> UFBoot did not extend the search: the stage 2 time is the ML search itself"
              " (~100 unsuccessful iterations), which --Fast_Phylogeny skips.")
    elif nonconv:
        print("  -> UFBoot convergence extended the search by about %d iterations." % (100 * len(nonconv)))

    print("\n3. IQ-TREE's own RAM estimates")
    for name, path in (("stage 1", log1), ("stage 2", log2)):
        ram = grab(path, r"NOTE:\s*(\d+)\s*MB RAM", int)
        print("  %s: %s" % (name, ("%d MB (= %.2f GB if MiB)" % (ram, ram * 2 ** 20 / 1e9)) if ram else "not found"))

    print("\n4. Supports on the final tree (SH-aLRT >= 80, UFBoot >= 95)")
    values = [label.split("/") for label in s2.values() if label]
    sh = [number(v[0]) for v in values]
    uf = [number(v[1]) for v in values if len(v) > 1]
    if sh:
        print("  branches %d | SH-aLRT >= 80: %d | UFBoot >= 95: %d | both: %d"
              % (len(s2), sum(1 for x in sh if x is not None and x >= 80),
                 sum(1 for x in uf if x is not None and x >= 95),
                 sum(1 for v in values if len(v) > 1 and number(v[0]) is not None and number(v[0]) >= 80
                     and number(v[1]) is not None and number(v[1]) >= 95)))
        weak = [(short(k, tips2), l) for k, l in s2.items()
                if l and (number(l.split("/")[0]) or 0) < 80 or
                (l and len(l.split("/")) > 1 and (number(l.split("/")[1]) or 0) < 95)]
        for name, label in weak:
            print("  below threshold: %s %s" % (name, label))
    return s2, tips2


def legacy_report(run):
    print("=" * 72)
    print("GLIMPS v1 RUN:", run)
    final_path = os.path.join(run, FINAL)
    raxml_path = os.path.join(run, TREE_DIR, "RAxML_fastTreeSH_Support.SH")
    source = None
    if os.path.exists(final_path):
        s, tips = splits(read_tree(final_path))
        if any(s.values()):
            source = final_path
        else:
            print("\n   NOTE: Final_Tree.nwk has NO support labels (the DendroPy bracket bug fixed 2026-12-18).")
    if source is None and os.path.exists(raxml_path):
        s, tips = splits(read_tree(raxml_path))
        source = raxml_path
        print("   Using RAxML's own support file instead:", raxml_path)
    if source is None:
        print("  no tree with supports found")
        return None
    values = [number(v) for v in s.values() if v]
    print("\n5. SH-like supports (%s)" % os.path.basename(source))
    print("  branches %d | labelled %d | >= 80: %d | >= 95: %d"
          % (len(s), len(values), sum(1 for x in values if x is not None and x >= 80),
             sum(1 for x in values if x is not None and x >= 95)))
    return s, tips


def map_ids(run, tips):
    """Genome ID -> name from Logs/Genome_ID.tsv, if the tree uses IDs."""
    path = os.path.join(run, "Logs", "Genome_ID.tsv")
    if not os.path.exists(path):
        return None
    mapping = {}
    with open(path) as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                mapping[parts[0]] = parts[1]
                mapping[parts[1]] = parts[1]
    if not all(t in mapping for t in tips):
        return None
    return mapping


def compare(modern, legacy, modern_run, legacy_run):
    print("=" * 72)
    print("6. GLIMPS v2 vs GLIMPS v1 final trees")
    (sm, tm), (sl, tl) = modern, legacy
    if tm != tl:
        mm, ml = map_ids(modern_run, tm), map_ids(legacy_run, tl)
        if mm and ml:
            sm = {frozenset(mm[t] for t in k): v for k, v in sm.items()}
            sl = {frozenset(ml[t] for t in k): v for k, v in sl.items()}
            tm, tl = frozenset(mm[t] for t in tm), frozenset(ml[t] for t in tl)
    if tm != tl:
        print("  Tip names differ between the runs; cannot compare. Only in v2: %s; only in v1: %s"
              % (sorted(tm - tl)[:5], sorted(tl - tm)[:5]))
        return
    # Re-key both on the same reference tip.
    ref = min(tm)
    sm = {(k if ref not in k else tm - k): v for k, v in sm.items()}
    sl = {(k if ref not in k else tl - k): v for k, v in sl.items()}
    diff, norm = rf(sm, sl)
    print("  RF distance %d (normalised %.3f) over %d taxa" % (diff, norm, len(tm)))
    for key in sorted(set(sm) - set(sl), key=len):
        print("  only in v2: %s  SH-aLRT/UFBoot %s" % (short(key, tm), sm[key] or "?"))
    for key in sorted(set(sl) - set(sm), key=len):
        print("  only in v1: %s  SH-like %s" % (short(key, tl), sl[key] or "?"))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--v2", "--modern", dest="modern", help="GLIMPS v2 output folder")
    parser.add_argument("--v1", "--legacy", dest="legacy", help="GLIMPS v1 output folder")
    args = parser.parse_args()
    if not args.modern and not args.legacy:
        parser.error("give --v2 and/or --v1")
    modern = modern_report(os.path.expanduser(args.modern)) if args.modern else None
    legacy = legacy_report(os.path.expanduser(args.legacy)) if args.legacy else None
    if modern and legacy:
        compare(modern, legacy, os.path.expanduser(args.modern), os.path.expanduser(args.legacy))
    return 0


if __name__ == "__main__":
    sys.exit(main())
