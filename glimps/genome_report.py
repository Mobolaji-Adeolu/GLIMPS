"""The optional genome comparison report (--Genome_Report).

Built from the protein families a core-genome run has already found,
written to "GLIMPSe Output" as a web page and as data files for further
analysis:

* pan-genome summary: core, accessory and genome-unique families, and
  how both counts change as genomes are added;
* genome quality flags: genomes missing families nearly all the others
  have, or holding extra copies of families that are single-copy in
  nearly all the others. With --Marker_Check, also genomes holding
  extra copies of many of GTDB's single-copy marker genes, which is how
  two genomes mixed together look, however distant they are;
* genus and species summary, when the run makes the AAI or PoCP table:
  both as heatmaps in tree order, with the genome pairs near the
  commonly used cut-offs. It needs the finished tree, so it is added to
  the page at the end of the run; the rest is written before the
  alignments start.

Nothing here feeds back into the run: families, supermatrix, tree and
the other tables are the same with or without the report.
"""

import html
import json
import math
import os
import re

REPORT_FILE = "Genome_Report.html"

# "Nearly all" for the quality check: a family is expected in a genome
# when at least this share of the OTHER genomes have it. Leaving the
# genome itself out stops it from influencing its own expectation.
EXPECTED_SHARE = 0.9
# Flag limits: the MIMAG standard (Bowers et al. 2017, Nat Biotechnol
# 35:725) asks of a high-quality genome completeness above 90% and
# contamination below 5%. Used here as guides: this check uses the
# run's own families, not MIMAG's single-copy marker genes.
MAX_MISSING = 0.10
MAX_DUPLICATED = 0.05
MISSING, DUPLICATED = "Missing expected families", "Unexpected duplicates"
MIXED = "Possibly mixed genomes"
# GTDB's marker sets: bac120 for bacteria, ar53 for archaea. A genome is
# judged on the set it has the larger share of. Some extra copies are
# normal: profiles such as Era's also hit a paralog. In 199 clean public
# bacterial genomes (2026-12-30) the most was 14 of 120 (Myxococcus
# xanthus, 11.7%), while adding a fifth of another genome's proteins
# gave 22 or more, so the limit sits between.
MARKER_SETS = {"bac120": "bacterial", "ar53": "archaeal"}
MAX_EXTRA_MARKERS = 0.15
# Below this share the genome is too incomplete, or too unusual, to judge.
MIN_MARKERS_FOUND = 0.5
# Too few genomes or expected families give meaningless percentages. A
# test on 100 genomes from 14 phyla (2026-12-30) shared about 25 such
# families, where two duplicates already passed the 5% limit and 16
# complete reference genomes were flagged.
MIN_QUALITY_GENOMES = 4
MIN_EXPECTED_FAMILIES = 100
MIN_GROWTH_GENOMES = 5

# Cut-offs of the genus and species summary, in percent, each with the
# distance from it that counts as "near".
# AAI: genomes of one species share 95-100% (Konstantinidis et al. 2017,
# ISME J 11:2399). PoCP: 50% as the genus boundary (Qin et al. 2014, J
# Bacteriol 196:2210). The AAI genus boundary (65%) is left out on
# purpose: it was set with BLAST-based AAI, and GLIMPS averages identity
# over its families instead. On 8 pairs of public genomes (2026-12-30)
# GLIMPS read from 2.8 points below to 2.5 above AAI from reciprocal
# best BLASTP hits, and up to 1.1 below it for close genomes, hence 2
# points as "near" the species cut-off.
CUTOFFS = {
    "aai": {"file": "AAI_Matrix.tsv", "option": "--AAI", "label": "AAI", "rank": "species", "cutoff": 95, "near": 2,
            "edges": (70, 80, 85, 90, 95, 98)},
    "pocp": {"file": "PoCP_Matrix.tsv", "option": "--POCP", "label": "PoCP", "rank": "genus", "cutoff": 50, "near": 5,
             "edges": (30, 40, 50, 60, 70, 80)},
}
PAIRS_FILE = "Genome_Pairs.tsv"
MAX_PAIRS_SHOWN = 20


# --- Family membership ------------------------------------------------------

def all_families(clusters, sequences):
    """{family name: [protein ID, ...]} for every family of the run,
    all copies included. Families are numbered as in PA_Matrix.tsv. Each
    protein in no family becomes a family of its own: GLIMPS drops these
    when it looks for shared families, but they are the bulk of the
    genome-unique proteins. clusters and sequences use GLIMPS's
    '>'-prefixed IDs; proteins without a sequence are not counted."""
    families = {"Protein_Family_%d" % number: [ID[1:] for ID in cluster]
                for number, cluster in enumerate(clusters, 1) if cluster}
    placed = {ID for members in families.values() for ID in members}
    for ID in sorted(ID[1:] for ID, sequence in sequences.items() if sequence):
        if ID not in placed:
            families["Unclustered_" + ID] = [ID]
    return families


def copy_numbers(families):
    """{family: {genome ID: copies}}."""
    table = {}
    for name, members in families.items():
        copies = {}
        for ID in members:
            copies[ID[:4]] = copies.get(ID[:4], 0) + 1
        table[name] = copies
    return table


def original_headers(input_directory, extensions):
    """{protein ID: original FASTA header}, by repeating the numbering
    of Process_Genome_Files: genomes in sorted file order, proteins in
    file order."""
    headers = {}
    names = [name for name in sorted(os.listdir(input_directory))
             if os.path.splitext(name)[1].lower() in extensions]
    for number, name in enumerate(names, 1):
        count = 0
        with open(os.path.join(input_directory, name)) as handle:
            for line in handle:
                if line.startswith(">") and line.endswith("\n"):
                    count += 1
                    headers["%04d%06d" % (number, count)] = _clean(line[1:])
    return headers


def _clean(text):
    """One line without tabs or double quotes, either of which would
    break the columns when a table is read into R or a spreadsheet."""
    return " ".join(text.replace('"', "'").split())


# --- Pan-genome ---------------------------------------------------------------

def pan_genome(copies, genome_count):
    """Core/accessory/unique counts and the expected pan- and
    core-genome size for every number of genomes.

    The curve is the exact average over all orders of adding genomes,
    not a sample of random orders: a family found in f of N genomes is
    absent from a random k of them with probability C(N-f,k)/C(N,k) and
    present in all k with probability C(f,k)/C(N,k)."""
    frequency = [0] * (genome_count + 1)
    for genomes in copies.values():
        frequency[len(genomes)] += 1
    curve = []
    for k in range(1, genome_count + 1):
        orders = math.comb(genome_count, k)
        pan = sum(n * (1 - math.comb(genome_count - f, k) / orders) for f, n in enumerate(frequency) if f and n)
        core = sum(n * (math.comb(f, k) / orders) for f, n in enumerate(frequency) if f and n)
        curve.append((k, pan, core))
    single = genome_count == 1
    return {
        "frequency": frequency,
        "total": sum(frequency),
        "core": frequency[genome_count],
        "unique": 0 if single else frequency[1],
        "accessory": sum(frequency[2:genome_count]),
        "curve": curve,
        "new_per_genome": curve[-1][1] - curve[-2][1] if not single else 0.0,
        "alpha": growth_exponent(curve),
    }


def growth_exponent(curve):
    """Alpha of the power law n(k) = K * k**-alpha fitted to the new
    families the k-th genome adds (Tettelin et al. 2008, Curr Opin
    Microbiol 11:472): at or below 1 the pan-genome keeps growing without
    limit ("open"), above 1 it approaches a ceiling ("closed"). None when
    there are too few genomes, or the last genome adds nothing new."""
    if len(curve) < MIN_GROWTH_GENOMES or curve[-1][1] - curve[-2][1] < 1e-6:
        return None
    points = [(math.log(curve[i][0]), math.log(curve[i][1] - curve[i - 1][1])) for i in range(1, len(curve))]
    mean_x = sum(x for x, _ in points) / len(points)
    mean_y = sum(y for _, y in points) / len(points)
    slope = sum((x - mean_x) * (y - mean_y) for x, y in points) / sum((x - mean_x) ** 2 for x, _ in points)
    return -slope


def growth_sentence(pan, genome_count):
    if genome_count < MIN_GROWTH_GENOMES:
        return "At least %d genomes are needed to judge whether the pan-genome is still growing." % MIN_GROWTH_GENOMES
    if pan["alpha"] is None:
        return ("No family is unique to a single genome, so the last genome added nothing new: "
                "the pan-genome of this set looks complete.")
    text = "The last genome added about %s new families on average, and the trend (alpha = %.2f) " % (
        _number(pan["new_per_genome"]), pan["alpha"])
    if pan["alpha"] <= 1:
        return text + "suggests the pan-genome is open: more genomes would keep adding new families."
    return text + "suggests the pan-genome is closed: new families should tail off as genomes are added."


# --- Genome quality -------------------------------------------------------------

def genome_quality(copies, genome_ids):
    """One record per genome: families it holds, how many expected
    families it lacks, how many expected single-copy families it holds
    in extra copies, and the resulting flags."""
    total = len(genome_ids)
    proteins = {ID: 0 for ID in genome_ids}
    families = {ID: 0 for ID in genome_ids}
    unique = {ID: 0 for ID in genome_ids}
    expected = {ID: 0 for ID in genome_ids}
    missing = {ID: 0 for ID in genome_ids}
    single = {ID: 0 for ID in genome_ids}
    duplicated = {ID: 0 for ID in genome_ids}
    needed = EXPECTED_SHARE * (total - 1) - 1e-9
    for genomes in copies.values():
        for ID, number in genomes.items():
            proteins[ID] += number
            families[ID] += 1
            if len(genomes) == 1:
                unique[ID] += number
        if total < 2 or len(genomes) < needed:
            continue
        one_copy = sum(1 for number in genomes.values() if number == 1)
        for ID in genome_ids:
            here = genomes.get(ID, 0)
            if len(genomes) - (here > 0) >= needed:
                expected[ID] += 1
                if not here:
                    missing[ID] += 1
            if here and one_copy - (here == 1) >= needed:
                single[ID] += 1
                duplicated[ID] += here > 1
    records = []
    for ID in genome_ids:
        assessed = total >= MIN_QUALITY_GENOMES and expected[ID] >= MIN_EXPECTED_FAMILIES
        missing_share = missing[ID] / expected[ID] if expected[ID] else 0.0
        duplicated_share = duplicated[ID] / single[ID] if single[ID] else 0.0
        flags = []
        if assessed and missing_share > MAX_MISSING:
            flags.append(MISSING)
        if assessed and single[ID] >= MIN_EXPECTED_FAMILIES and duplicated_share > MAX_DUPLICATED:
            flags.append(DUPLICATED)
        records.append({
            "id": ID, "proteins": proteins[ID], "families": families[ID], "unique": unique[ID],
            "expected": expected[ID], "missing": missing[ID], "missing_share": missing_share,
            "single": single[ID], "duplicated": duplicated[ID],
            "duplicated_share": duplicated_share, "assessed": assessed, "flags": flags})
    return records


def marker_hits(tables, counts):
    """Adds the hits in hmmsearch --tblout files to counts, {marker:
    set of protein IDs}; every listed hit passed its profile's own score
    cut-off. The profile name is the third column."""
    for path in tables:
        with open(path) as handle:
            for line in handle:
                if line.strip() and not line.startswith("#"):
                    cells = line.split()
                    counts.setdefault(cells[2], set()).add(cells[0])
    return counts


def marker_check(hits, sizes):
    """The marker record of one genome. hits is {set name: {marker: set
    of protein IDs}}, sizes {set name: number of markers}. A genome that
    has over half of both sets holds a bacterium and an archaeon: each
    set can then be single-copy, so that alone is a sign of a mixture."""
    share = {name: len(hits.get(name, {})) / size for name, size in sizes.items()}
    name = max(sizes, key=lambda key: share[key])
    found = len(hits.get(name, {}))
    extra = sum(len(proteins) > 1 for proteins in hits.get(name, {}).values())
    assessed = share[name] >= MIN_MARKERS_FOUND
    both = sum(value > MIN_MARKERS_FOUND for value in share.values()) > 1
    return {"set": name, "found": found, "total": sizes[name], "extra": extra,
            "extra_share": extra / found if found else 0.0, "assessed": assessed, "both": both,
            "mixed": assessed and (both or extra > MAX_EXTRA_MARKERS * found)}


# --- Writing ------------------------------------------------------------------------

def _number(value):
    return "{:,}".format(int(round(value))) if value >= 10 or value == int(value) else "%.1f" % value


def _percent(value):
    return "%.1f%%" % (100 * value)


def _write_tsv(path, header, rows):
    with open(path, "w") as out:
        out.write("\t".join(header) + "\n")
        for row in rows:
            out.write("\t".join(str(cell) for cell in row) + "\n")


def category(genomes, genome_count):
    if len(genomes) == genome_count:
        return "core"
    return "unique" if len(genomes) == 1 else "accessory"


def write_report(folder, names, families, distribution, headers, requested=(), markers=None):
    """Writes the data files and then the HTML page (last, so that its
    presence means this part is complete). folder is the run's
    "GLIMPSe Output". requested names the CUTOFFS tables the run will
    make: finish_report adds their summary at the end of the run.
    markers is {genome ID: marker_check record} with --Marker_Check;
    None leaves the marker columns out."""
    genome_ids = sorted(names)
    count = len(genome_ids)
    copies = copy_numbers(families)
    pan = pan_genome(copies, count)
    quality = genome_quality(copies, genome_ids)
    for record in quality:
        record["markers"] = (markers or {}).get(record["id"])
        if record["markers"] and record["markers"]["mixed"]:
            record["flags"].append(MIXED)

    def marker_cells(record):
        found = record["markers"]
        if not found:
            return ()
        return (found["set"], found["total"], found["found"], found["extra"], "%.2f" % (100 * found["extra_share"]),
                "yes" if found["assessed"] else "no", "yes" if found["mixed"] else "no")

    def table(name, header, rows):
        _write_tsv(os.path.join(folder, name), header, rows)

    table("Pan_Genome_Summary.tsv", ("measure", "value"), (
        ("genomes", count), ("proteins", sum(q["proteins"] for q in quality)), ("families", pan["total"]),
        ("core_families", pan["core"]), ("accessory_families", pan["accessory"]),
        ("unique_families", pan["unique"]), ("distribution_threshold", "%g" % distribution),
        ("families_at_threshold", _widespread(pan, count, distribution)),
        ("new_families_last_genome", "%.2f" % pan["new_per_genome"]),
        ("growth_alpha", "NA" if pan["alpha"] is None else "%.4f" % pan["alpha"])))
    table("Pan_Genome_Curve.tsv", ("genomes", "pan_families", "core_families"),
          ((k, "%.2f" % total, "%.2f" % core) for k, total, core in pan["curve"]))
    table("Genome_Quality.tsv",
          ("genome", "proteins", "families", "unique_proteins", "expected_families", "missing_families",
           "missing_percent", "single_copy_families", "duplicated_families", "duplicated_percent", "assessed",
           "flag_missing", "flag_duplicated") + (() if markers is None else (
               "marker_set", "markers", "markers_found", "markers_extra_copies", "markers_extra_percent",
               "markers_assessed", "flag_mixed")),
          ((names[q["id"]], q["proteins"], q["families"], q["unique"], q["expected"], q["missing"],
            "%.2f" % (100 * q["missing_share"]), q["single"], q["duplicated"],
            "%.2f" % (100 * q["duplicated_share"]), "yes" if q["assessed"] else "no",
            "yes" if MISSING in q["flags"] else "no", "yes" if DUPLICATED in q["flags"] else "no")
           + marker_cells(q) for q in quality))
    table("Families.tsv", ("family", "category", "genomes", "proteins", "example_protein"),
          ((name, category(copies[name], count), len(copies[name]), len(members), headers.get(members[0], ""))
           for name, members in families.items()))
    table("Family_Copy_Numbers.tsv", ["family"] + [names[ID] for ID in genome_ids],
          ([name] + [copies[name].get(ID, 0) for ID in genome_ids] for name in families))
    table("Family_Members.tsv", ("family", "genome", "protein", "description"),
          ((name, names[ID[:4]]) + _split_header(headers.get(ID, ID))
           for name, members in families.items() for ID in sorted(members)))
    with open(os.path.join(folder, REPORT_FILE), "w", encoding="utf-8") as out:
        out.write(_page(names, pan, quality, distribution, requested, _data_files(folder)))


def _split_header(header):
    """(protein name, description) of a FASTA header."""
    name, _, description = header.partition(" ")
    return name, description


def _widespread(pan, count, distribution):
    return sum(n for f, n in enumerate(pan["frequency"]) if f >= max(count * distribution - 1e-9, 1))


# Every file the page can list, in this order; it lists those the run
# has made. ALWAYS_WRITTEN are the report's own.
DATA_FILES = (
    ("Pan_Genome_Summary.tsv", "The pan-genome numbers above, one per row"),
    ("Pan_Genome_Curve.tsv", "Average number of families in total, and in every genome, for each number of genomes"),
    ("Genome_Quality.tsv", "The genome quality table, with each flag in its own column"),
    ("Families.tsv", "Every family: category, genomes, proteins and an example protein"),
    ("Family_Copy_Numbers.tsv", "Copies of every family (rows) in every genome (columns)"),
    ("Family_Members.tsv", "Every protein with its family, genome, original name and description"),
    ("PA_Matrix.tsv", "Presence (1) or absence (0) of each family found in more than one genome"),
    ("AAI_Matrix.tsv", "Average amino acid identity between genomes, as fractions from 0 to 1"),
    ("PoCP_Matrix.tsv", "Percentage of conserved proteins between genomes, as fractions from 0 to 1"),
    (PAIRS_FILE, "Every pair of genomes with its AAI and PoCP in percent, and where it falls against the cut-offs"),
    ("Final_Tree.nwk", "The tree, in Newick format"),
    ("Concatenated_Alignment.fasta", "The alignment the tree is built from"),
)
ALWAYS_WRITTEN = tuple(name for name, _ in DATA_FILES[:6])

_STYLE = """
:root{color-scheme:light;--bg:#fff;--text:#191919;--soft:#666;--line:#ddd;
--s0:#cce3fd;--s1:#9dc8f7;--s2:#6aabf1;--s3:#338ced;--s4:#2370cd;--s5:#1757ac;--s6:#0e3d7e}
@media(prefers-color-scheme:dark){:root{color-scheme:dark;--bg:#191919;--text:#efefef;--soft:#9c9c9c;--line:#3a3a3a;
--s0:#0e3d7e;--s1:#1757ac;--s2:#2370cd;--s3:#338ced;--s4:#6aabf1;--s5:#9dc8f7;--s6:#cce3fd}}
body{background:var(--bg);color:var(--text);font:16px/1.5 system-ui,sans-serif;max-width:1000px;
margin:0 auto;padding:24px 16px}
h1{font-size:26px;margin:0}h2{font-size:20px;margin:40px 0 8px}h3{font-size:16px;margin:28px 0 4px}
.soft,.note{color:var(--soft)}.note{font-size:14px}
.tiles{display:flex;flex-wrap:wrap;gap:32px;margin:16px 0}.tiles b{display:block;font-size:28px;line-height:1.2}
.scroll{overflow-x:auto}table{border-collapse:collapse;font-size:14px;width:100%}
th,td{text-align:right;padding:6px 10px;border-bottom:1px solid var(--line);vertical-align:top}
a{color:inherit}th{color:var(--soft);font-weight:600}.l{text-align:left}td.l{overflow-wrap:anywhere;min-width:140px}
.key{display:flex;flex-wrap:wrap;gap:4px 14px;font-size:13px;color:var(--soft);margin:8px 0}
.key i{display:inline-block;width:14px;height:14px;margin-right:5px;vertical-align:-2px}
svg{display:block}svg text{fill:var(--soft)}
.s0{fill:var(--s0);background:var(--s0)}.s1{fill:var(--s1);background:var(--s1)}
.s2{fill:var(--s2);background:var(--s2)}.s3{fill:var(--s3);background:var(--s3)}
.s4{fill:var(--s4);background:var(--s4)}.s5{fill:var(--s5);background:var(--s5)}
.s6{fill:var(--s6);background:var(--s6)}.na{fill:var(--line);background:var(--line)}
.mark{fill:#f47230;background:#f47230}
"""

_SCRIPT = """
document.querySelectorAll('.heat').forEach(function(box){var d=JSON.parse(box.querySelector('script').textContent),
s=box.querySelector('svg'),o=box.querySelector('.read');s.addEventListener('pointermove',function(e){
var r=s.getBoundingClientRect(),c=Math.floor((e.clientX-r.left-d.left)/d.cell),w=Math.floor((e.clientY-r.top-d.top)/d.cell);
if(c<0||w<0||c>=d.names.length||w>=d.names.length)return;var v=d.values[w][c];
o.textContent=d.names[w]+' and '+d.names[c]+': '+(v===null?'no value':v.toFixed(1)+'%');});});
"""

# The two parts of the page that finish_report replaces.
_SUMMARY = "<!--genus-summary-->", "<!--/genus-summary-->"
_FILES = "<!--data-files-->", "<!--/data-files-->"


# --- Genus and species summary --------------------------------------------------

def read_matrix(path):
    """A GLIMPS genome-by-genome matrix as percentages, row by row; None
    where there is no value (GLIMPS writes N/A)."""
    with open(path) as handle:
        next(handle)
        return [[None if cell == "N/A" else 100 * float(cell) for cell in line.rstrip("\n").split("\t")[1:]]
                for line in handle if line.strip()]


def _plain(name):
    """A genome name with everything but letters and digits made "_":
    tree programs rewrite some characters in the names they print.
    IQ-TREE does so byte by byte, so an accented letter becomes two."""
    return re.sub(rb"[^A-Za-z0-9]", b"_", name.strip().strip("'").encode("utf-8")).decode()


def tree_order(newick, names):
    """The positions of names in the order the tree lists them, with
    genomes left out of the tree last; None when a tree name matches no
    genome, or more than one."""
    positions = {}
    for position, name in enumerate(names):
        if _plain(name) in positions:
            return None
        positions[_plain(name)] = position
    tips = [_plain(tip) for tip in re.findall(r"[(,]\s*([^\s(),:;][^(),:;]*)", newick)]
    if not tips or len(set(tips)) != len(tips) or not set(tips) <= set(positions):
        return None
    order = [positions[tip] for tip in tips]
    return order + sorted(set(positions.values()) - set(order))


def genome_pairs(names, matrices, order):
    """One record per genome pair, in tree order: {"a", "b", <key>:
    value or None}."""
    return [dict({"a": names[i], "b": names[j]}, **{key: matrix[i][j] for key, matrix in matrices.items()})
            for at, i in enumerate(order) for j in order[at + 1:]]


def is_near(key, value):
    return value is not None and abs(value - CUTOFFS[key]["cutoff"]) <= CUTOFFS[key]["near"] + 1e-9


def finish_report(folder, names, newick):
    """Brings the page up to date at the end of the run: adds the genus
    and species summary when the run made an AAI or PoCP table, and lists
    every data file now in the folder. names are in genome ID order, as
    in the matrices; newick is "" when no tree was built. Can be repeated
    on the same page."""
    path = os.path.join(folder, REPORT_FILE)
    with open(path, encoding="utf-8") as handle:
        page = handle.read()
    summary = _add_genus_summary(folder, names, newick)
    if summary:
        page = _replace_part(page, _SUMMARY, summary)
    page = _replace_part(page, _FILES, _data_files(folder))
    with open(path + ".tmp", "w", encoding="utf-8") as out:
        out.write(page)
    os.replace(path + ".tmp", path)


def _replace_part(page, marks, text):
    return page[:page.index(marks[0])] + text + page[page.index(marks[1]) + len(marks[1]):]


def _data_files(folder):
    rows = "".join('<tr><td class="l"><a href="%s">%s</a></td><td class="l">%s</td></tr>' % (name, name, contents)
                   for name, contents in DATA_FILES if os.path.exists(os.path.join(folder, name)))
    return (_FILES[0] + '<h2>Data files</h2><p>In the same folder as this page. Tables are tab-separated, and family '
            'names match across all of them.</p><div class="scroll"><table><thead><tr><th class="l">File</th>'
            '<th class="l">Contents</th></tr></thead><tbody>' + rows + "</tbody></table></div>" + _FILES[1])


def _add_genus_summary(folder, names, newick):
    """Writes Genome_Pairs.tsv and returns the summary for the page, or
    "" when the run made neither table."""
    matrices = {key: read_matrix(os.path.join(folder, info["file"])) for key, info in CUTOFFS.items()
                if os.path.exists(os.path.join(folder, info["file"]))}
    if not matrices:
        return ""
    order = tree_order(newick, names) if newick else None
    if order:
        order_note = "Genomes are in the order of the final tree."
    else:
        order = list(range(len(names)))
        order_note = "Genomes are in input order, because %s." % (
            "the names in the tree could not be matched" if newick else "no tree was built")
    pairs = genome_pairs(names, matrices, order)
    header = ["genome_a", "genome_b"]
    for key in matrices:
        rank = CUTOFFS[key]["rank"]
        header += [key + "_percent", key + "_reaches_%s_cutoff" % rank, key + "_near_%s_cutoff" % rank]

    def cells(pair):
        for key in matrices:
            value = pair[key]
            yield "NA" if value is None else "%.2f" % value
            yield "NA" if value is None else ("yes" if value >= CUTOFFS[key]["cutoff"] else "no")
            yield "NA" if value is None else ("yes" if is_near(key, value) else "no")
    _write_tsv(os.path.join(folder, PAIRS_FILE), header, ([p["a"], p["b"]] + list(cells(p)) for p in pairs))
    return _SUMMARY[0] + _genus_section(names, matrices, order, pairs, order_note) + _SUMMARY[1]


def _genus_section(names, matrices, order, pairs, order_note):
    parts = ["<h2>Genus and species summary</h2><p>%s Orange marks are pairs near a cut-off. Cut-offs are guides, "
             "not verdicts: they differ between groups of organisms.</p>" % html.escape(order_note)]
    for key, info in CUTOFFS.items():
        if key not in matrices:
            parts.append("<h3>%s</h3><p>Not made. Add %s to the run to include it.</p>" % (info["label"], info["option"]))
            continue
        cutoff, near = info["cutoff"], info["near"]
        valued = [p for p in pairs if p[key] is not None]
        close = sorted((p for p in valued if is_near(key, p[key])), key=lambda p: abs(p[key] - cutoff))
        parts.append("<h3>%s</h3><p>%s of %s pairs reach %d%%, the usual %s cut-off. %s within %d point%s of it.</p>" % (
            info["label"], _number(sum(p[key] >= cutoff for p in valued)), _number(len(pairs)), cutoff, info["rank"],
            "None are" if not close else "%s %s" % (_number(len(close)), "is" if len(close) == 1 else "are"), near, "" if near == 1 else "s"))
        parts.append(_heatmap(key, [names[i] for i in order], [[matrices[key][i][j] for j in order] for i in order]))
        if close:
            if len(close) > MAX_PAIRS_SHOWN:
                parts.append("<p>The %d closest to the cut-off:</p>" % MAX_PAIRS_SHOWN)
            parts.append(_table(("Genome", "Genome", info["label"], "Side of the cut-off"), (
                (p["a"], p["b"], "%.1f%%" % p[key], "at or above" if p[key] >= cutoff else "below")
                for p in close[:MAX_PAIRS_SHOWN]), left=2))
    parts.append('<p class="note">AAI: average identity of the proteins in the families two genomes share. It can '
                 'differ by a few points from AAI made with BLAST, which the published cut-offs are based on, so it is '
                 'compared with the species cut-off only. PoCP: the share of proteins two genomes have in common, by '
                 'the method of Qin et al. (2014). In some groups genomes from different genera also pass 50%%. '
                 'Table: %s</p><script>%s</script>' % (PAIRS_FILE, _SCRIPT))
    return "".join(parts)


def _heatmap(key, names, rows):
    """The matrix as an SVG: one path per colour step, which stays small
    at 150 genomes. Rows are named and numbered, columns numbered."""
    info, count = CUTOFFS[key], len(names)
    cell = max(8, min(24, 640 // count))
    font = min(12, cell)
    left, top = 24 + int(font * 0.62 * (max(len(name) for name in names) + 5)), 8 + 2 * font
    shapes, marks = {}, []
    for w, row in enumerate(rows):
        for c, value in enumerate(row):
            step = "na" if value is None else "s%d" % sum(value >= edge for edge in info["edges"])
            x, y = left + c * cell, top + w * cell
            shapes.setdefault(step, []).append("M%d %dh%dv%dh-%dz" % (x, y, cell - 1, cell - 1, cell - 1))
            if w != c and is_near(key, value):
                size = max(3, cell // 4)
                marks.append("M%d %dh%dv%dh-%dz" % (x + (cell - 1 - size) // 2, y + (cell - 1 - size) // 2,
                                                    size, size, size))
    shapes["mark"] = marks
    parts = ['<div class="heat"><div class="key">']
    edges = info["edges"]
    for step, text in enumerate(["below %d%%" % edges[0]] + ["%d\u2013%d%%" % pair for pair in zip(edges, edges[1:])]
                                + ["%d%% or more" % edges[-1]]):
        parts.append('<span><i class="s%d"></i>%s</span>' % (step, text))
    if "na" in shapes:
        parts.append('<span><i class="na"></i>no shared families</span>')
    parts.append('<span><i class="mark"></i>near the %s cut-off (%d%%)</span></div>' % (info["rank"], info["cutoff"]))
    parts.append('<div class="scroll"><svg width="%d" height="%d" role="img" aria-label="%s between every pair of '
                 'genomes; the values are in %s">' % (left + count * cell, top + count * cell, info["label"], PAIRS_FILE))
    for step in sorted(shapes, key=lambda step: step == "mark"):  # the marks go on top
        parts.append('<path class="%s" d="%s"/>' % (step, "".join(shapes[step])))
    every = 1 if cell >= 16 else 5
    for i, name in enumerate(names):
        parts.append('<text x="%d" y="%d" font-size="%d" text-anchor="end">%s %d</text>' % (
            left - 5, top + i * cell + (cell + font * 0.7) / 2, font, html.escape(name), i + 1))
        if (i + 1) % every == 0 or i == 0:
            parts.append('<text x="%.1f" y="%d" font-size="%d" text-anchor="middle">%d</text>' % (
                left + (i + 0.5) * cell, top - 5, font, i + 1))
    data = {"names": names, "left": left, "top": top, "cell": cell,
            "values": [[None if value is None else round(value, 1) for value in row] for row in rows]}
    parts.append('</svg></div><p class="note read" aria-live="polite">Point at a square for its value.</p>'
                 '<script type="application/json">%s</script></div>'
                 % json.dumps(data, separators=(",", ":")).replace("<", "\\u003c"))
    return "".join(parts)


def _table(header, rows, left=1):
    """An HTML table; the first ``left`` columns are text."""
    def cells(tag, row):
        return "".join('<%s%s>%s</%s>' % (tag, ' class="l"' if i < left else "", html.escape(str(cell)), tag)
                       for i, cell in enumerate(row))
    return '<div class="scroll"><table><thead><tr>%s</tr></thead><tbody>%s</tbody></table></div>' % (
        cells("th", header), "".join("<tr>%s</tr>" % cells("td", row) for row in rows))


def _quality_row(q, names, by_family, by_marker):
    checked = (by_family and q["assessed"]) or (q["markers"] and q["markers"]["assessed"])
    row = [names[q["id"]], "\u26a0 " + "; ".join(q["flags"]) if q["flags"] else ("" if checked else "Not assessed"),
           _number(q["proteins"])]
    if by_family:
        row += ["%s of %s (%s)" % (_number(q["missing"]), _number(q["expected"]), _percent(q["missing_share"])),
                "%s of %s (%s)" % (_number(q["duplicated"]), _number(q["single"]), _percent(q["duplicated_share"]))]
    if by_marker:
        found = q["markers"]
        row += ["%d of %d" % (found["found"], found["total"]) if found["assessed"] else
                "%d of %d (too few to judge)" % (found["found"], found["total"]),
                "%d (%s)" % (found["extra"], _percent(found["extra_share"]))
                + (", has both marker sets" if found["both"] else "")]
    return row + [_number(q["unique"])]


def _page(names, pan, quality, distribution, requested, data_files):
    count = len(names)
    parts = ['<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" '
             'content="width=device-width,initial-scale=1"><title>GLIMPS genome comparison report</title>'
             '<style>%s</style></head><body><h1>Genome comparison report</h1><p class="soft">%d genomes, %s '
             'proteins, %s protein families</p>'
             % (_STYLE, count, _number(sum(q["proteins"] for q in quality)), _number(pan["total"]))]

    parts.append('<h2>Pan-genome</h2><div class="tiles">')
    for value, label in ((pan["core"], "core: in every genome"), (pan["accessory"], "accessory: in some genomes"),
                         (pan["unique"], "unique: in one genome")):
        parts.append("<div><b>%s</b>%s</div>" % (_number(value), label))
    parts.append("</div><p>%s of the families are in at least %s of the genomes, this run&#8217;s "
                 "<code>-d</code> setting.</p>" % (_number(_widespread(pan, count, distribution)), "%g%%" % (100 * distribution)))
    parts.append('<p>%s</p><p class="note">Averaged over every order of adding the genomes. The trend is a guide: '
                 'closely related or uneven sampling changes it.</p>'
                 % html.escape(growth_sentence(pan, count)))

    flagged = [q for q in quality if q["flags"]]
    by_family = any(q["assessed"] for q in quality)
    by_marker = any(q["markers"] for q in quality)
    parts.append("<h2>Genome quality</h2>")
    if by_family or by_marker:
        parts.append("<p>%s of %d genomes flagged.</p>" % (len(flagged) or "None", count))
    if not by_family:
        parts.append("<p>%s: this needs at least %d genomes that share at least %d families.</p>"
                     % ("Missing and duplicated families were not assessed" if by_marker else "Not assessed",
                        MIN_QUALITY_GENOMES, MIN_EXPECTED_FAMILIES))
    if by_family or by_marker:
        def extra(q):
            return q["markers"]["extra_share"] if q["markers"] else 0.0
        order = sorted(quality, key=lambda q: (-len(q["flags"]), -q["missing_share"] - q["duplicated_share"] - extra(q),
                                               names[q["id"]]))
        parts.append(_table(
            ["Genome", "Flags", "Proteins"] + (["Missing", "Duplicated"] if by_family else [])
            + (["Marker genes", "In extra copies"] if by_marker else []) + ["Unique proteins"],
            (_quality_row(q, names, by_family, by_marker) for q in order), left=2))
        notes = []
        if by_family:
            notes.append('Missing: families that at least %d%% of the other genomes have. Duplicated: families that '
                         'are single-copy in at least %d%% of the others. Genomes above %d%% missing or %d%% '
                         'duplicated are flagged. An incomplete assembly raises the first; contamination by a '
                         'relative, or genes broken into pieces, raises the second. So can real biology: a distant '
                         'or reduced genome lacks shared families.'
                         % (100 * EXPECTED_SHARE, 100 * EXPECTED_SHARE, 100 * MAX_MISSING, 100 * MAX_DUPLICATED))
        if by_marker:
            notes.append('Marker genes: GTDB&#8217;s %s, which nearly every genome has once. A genome with more than '
                         '%d%% of those it has in extra copies is flagged as possibly mixed, whatever the source of '
                         'the extra genes. Small amounts of contamination stay below that limit.'
                         % (" or ".join("%s set (%s)" % (kind, name) for name, kind in MARKER_SETS.items()),
                            100 * MAX_EXTRA_MARKERS))
        parts.append('<p class="note">%s A flag is a reason to look, not a verdict.</p>' % " ".join(notes))

    if requested:
        waiting = "This section is added when the run finishes."
    else:
        waiting = ("Not made. Run GLIMPS with --AAI and --POCP as well as --Genome_Report to add it. "
                   "AAI aligns every family, so it adds run time.")
    parts.append("%s<h2>Genus and species summary</h2><p>%s</p>%s" % (_SUMMARY[0], waiting, _SUMMARY[1]))
    parts.append(data_files)
    parts.append("</body></html>\n")
    return "".join(parts)
