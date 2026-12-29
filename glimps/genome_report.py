"""The optional genome comparison report (--Genome_Report).

Three analyses built from the protein families a core-genome run has
already found, written to "GLIMPSe Output/Genome_Report":

* clade-specific proteins: families found in every genome on one side
  of a branch of the final tree and in no other genome;
* pan-genome summary: core, accessory and genome-unique families, and
  how both counts change as genomes are added;
* genome quality flags: genomes missing families nearly all the others
  have, or holding extra copies of families that are single-copy in
  nearly all the others.

Nothing here feeds back into the run: families, supermatrix, tree and
the other tables are the same with or without the report.

This module only does the counting and writing. External programs and
tree parsing stay in glimps.pipeline, which passes in what is needed.
"""

import html
import json
import math
import os
import re

FAMILIES_FILE = "Protein_Families.tsv"
REPORT_DIR = "Genome_Report"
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
# Too few genomes or expected families give meaningless percentages.
MIN_QUALITY_GENOMES = 4
MIN_EXPECTED_FAMILIES = 20
MIN_GROWTH_GENOMES = 5
# A clade-specific family counts as having a relative elsewhere when a
# protein outside the clade matches its representative at this e-value.
OUTSIDE_MAX_EVALUE = 1e-5


# --- Family membership ------------------------------------------------------

def write_families(path, clusters):
    """Saves family membership (all copies, before paralogs are
    dropped) so the report can be made after the tree stage and after a
    --resume. Family numbers are those of PA_Matrix.tsv."""
    with open(path, "w") as out:
        out.write("Family\tProtein IDs\n")
        for number, cluster in enumerate(clusters, 1):
            if cluster:
                out.write("Protein_Family_%d\t%s\n" % (number, " ".join(ID.lstrip(">") for ID in cluster)))


def read_families(path):
    """{family name: [protein ID, ...]} from write_families' file."""
    families = {}
    with open(path) as handle:
        next(handle, None)
        for line in handle:
            name, _, members = line.rstrip("\n").partition("\t")
            families[name] = members.split()
    return families


def read_proteins(fasta, wanted=()):
    """(IDs of every protein that has a sequence, {ID: sequence} for the
    wanted ones). Reads line by line: the pooled proteome of 150 genomes
    is hundreds of megabytes."""
    wanted = set(wanted)
    found, sequences = set(), {}
    current = None
    with open(fasta) as handle:
        for line in handle:
            if line.startswith(">"):
                current = line[1:].strip()
            elif current and line.strip():
                found.add(current)
                if current in wanted:
                    sequences[current] = sequences.get(current, "") + line.strip()
    return found, sequences


def add_unclustered(families, proteins):
    """The families plus one single-protein family for each protein in
    none of them. GLIMPS drops these when it looks for shared families,
    but they are the bulk of the genome-unique proteins."""
    placed = {ID for members in families.values() for ID in members}
    complete = dict(families)
    for ID in sorted(proteins - placed):
        complete["Unclustered_" + ID] = [ID]
    return complete


def copy_numbers(families):
    """{family: {genome ID: copies}}."""
    table = {}
    for name, members in families.items():
        copies = {}
        for ID in members:
            copies[ID[:4]] = copies.get(ID[:4], 0) + 1
        table[name] = copies
    return table


def original_headers(input_directory, extensions, wanted):
    """{protein ID: original FASTA header} for the wanted IDs, by
    repeating the numbering of Process_Genome_Files: genomes in sorted
    file order, proteins in file order."""
    by_genome = {}
    for ID in wanted:
        by_genome.setdefault(int(ID[:4]), set()).add(int(ID[4:]))
    headers = {}
    names = [name for name in sorted(os.listdir(input_directory))
             if os.path.splitext(name)[1].lower() in extensions]
    for number, name in enumerate(names, 1):
        if number not in by_genome:
            continue
        count = 0
        with open(os.path.join(input_directory, name)) as handle:
            for line in handle:
                if line.startswith(">") and line.endswith("\n"):
                    count += 1
                    if count in by_genome[number]:
                        headers["%04d%06d" % (number, count)] = " ".join(line[1:].split())
    return headers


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
    only_missing = {ID: 0 for ID in genome_ids}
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
                    only_missing[ID] += len(genomes) == total - 1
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
            flags.append("Missing expected families")
        if assessed and single[ID] >= MIN_EXPECTED_FAMILIES and duplicated_share > MAX_DUPLICATED:
            flags.append("Unexpected duplicates")
        records.append({
            "id": ID, "proteins": proteins[ID], "families": families[ID], "unique": unique[ID],
            "expected": expected[ID], "missing": missing[ID], "missing_share": missing_share,
            "only_missing": only_missing[ID], "single": single[ID], "duplicated": duplicated[ID],
            "duplicated_share": duplicated_share, "assessed": assessed, "flags": flags})
    return records


# --- Clade-specific proteins --------------------------------------------------------

def _plain(name):
    """A genome name with everything but letters and digits made "_":
    tree programs rewrite some characters in the names they print."""
    return re.sub(r"[^A-Za-z0-9]", "_", name.strip().strip("'\""))


def tree_groups(clades, genome_names):
    """Both sides of every branch of the final tree, as records of
    {"genomes": frozenset of genome IDs, "support", "internal"}, for
    sides of two or more genomes.

    GLIMPS trees are unrooted, so a branch does not say which side is
    the clade; reporting both means nothing depends on where the tree
    happens to be drawn from. clades is pipeline._Clade_Labels' list.
    Returns None when the tree's names cannot be matched to genomes."""
    by_name = {}
    for ID, name in genome_names.items():
        if _plain(name) in by_name:
            return None
        by_name[_plain(name)] = ID
    try:
        sides = [(frozenset(by_name[_plain(tip)] for tip in tips), label.strip("'\"")) for tips, label in clades]
    except KeyError:
        return None
    if not sides:
        return None
    tips = max((side for side, _ in sides), key=len)
    branches = {}
    for side, label in sides + [(frozenset([ID]), "") for ID in tips]:
        if side != tips:
            key = frozenset((side, tips - side))
            branches[key] = branches.get(key) or label
    groups = [{"genomes": side, "support": label, "internal": min(len(part) for part in key) > 1}
              for key, label in branches.items() for side in key if len(side) > 1]
    groups.sort(key=lambda group: (len(group["genomes"]), sorted(group["genomes"])))
    for number, group in enumerate(groups, 1):
        group["name"] = "Group_%d" % number
        group["tips"] = tips
    return groups


def clade_specific(groups, copies):
    """Adds "families" to each group: those in all its genomes and in no
    other genome of the run, including any left out of the tree."""
    by_genomes = {group["genomes"]: group for group in groups}
    for group in groups:
        group["families"] = []
    for name, genomes in copies.items():
        group = by_genomes.get(frozenset(genomes))
        if group is not None:
            group["families"].append(name)


def outside_matches(hits_tsv, group_of):
    """{query ID: (target ID, e-value, identity, query coverage)}: the
    best match of each representative outside its own group. group_of is
    {query ID: frozenset of genome IDs}."""
    best = {}
    with open(hits_tsv) as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5 or parts[0] not in group_of or parts[1][:4] in group_of[parts[0]]:
                continue
            hit = (float(parts[2]), parts[1], float(parts[3]), float(parts[4]))
            if hit[0] < OUTSIDE_MAX_EVALUE and (parts[0] not in best or hit[:2] < best[parts[0]][:2]):
                best[parts[0]] = hit
    return {query: (hit[1], hit[0], hit[2], hit[3]) for query, hit in best.items()}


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


def _members(group, names):
    """The group's genomes in words; a group of most of the tree is
    described by what it leaves out."""
    rest = group["tips"] - group["genomes"]
    if len(rest) < len(group["genomes"]):
        return "All except: " + ", ".join(sorted(names[ID] for ID in rest))
    return ", ".join(sorted(names[ID] for ID in group["genomes"]))


def write_report(folder, names, copies, distribution, groups=None, representatives=None,
                 matches=None, headers=None, no_clades=""):
    """Writes the tables and the HTML page. groups is None when there is
    no usable tree, with the reason in no_clades."""
    os.makedirs(folder, exist_ok=True)
    genome_ids = sorted(names)
    pan = pan_genome(copies, len(genome_ids))
    quality = genome_quality(copies, genome_ids)
    _write_tsv(os.path.join(folder, "Pan_Genome_Curve.tsv"),
               ("Genomes", "Pan-genome families", "Core families"),
               (("%d" % k, "%.2f" % total, "%.2f" % core) for k, total, core in pan["curve"]))
    _write_tsv(os.path.join(folder, "Genome_Quality.tsv"),
               ("Genome", "Flags", "Proteins", "Families", "Genome-unique proteins", "Expected families",
                "Expected but missing", "Missing (%)", "Missing only in this genome",
                "Expected single-copy families", "Found duplicated", "Duplicated (%)"),
               ((names[q["id"]], "; ".join(q["flags"]) if q["assessed"] else "Not assessed", q["proteins"],
                 q["families"], q["unique"], q["expected"], q["missing"], "%.2f" % (100 * q["missing_share"]),
                 q["only_missing"], q["single"], q["duplicated"], "%.2f" % (100 * q["duplicated_share"]))
                for q in quality))
    if groups is not None:
        matches, headers = matches or {}, headers or {}
        rows = []
        for group in groups:
            group["related"] = sum(1 for name in group["families"] if representatives[name] in matches)
            for name in group["families"]:
                ID = representatives[name]
                match = matches.get(ID)
                rows.append((group["name"], len(group["genomes"]), name, sum(copies[name].values()),
                             names[ID[:4]], headers.get(ID, ""), "yes" if match else "no")
                            + ((names[match[0][:4]], headers.get(match[0], ""), "%.3g" % match[1],
                                "%.1f" % (100 * match[2]), "%.1f" % (100 * match[3])) if match else ("",) * 5))
        _write_tsv(os.path.join(folder, "Clade_Specific_Proteins.tsv"),
                   ("Group", "Genomes in group", "Family", "Proteins in family", "Example genome",
                    "Example protein", "Related protein outside group", "Closest outside genome",
                    "Closest outside protein", "E-value", "Identity (%)", "Example covered (%)"), rows)
        _write_tsv(os.path.join(folder, "Clades.tsv"),
                   ("Group", "Genomes in group", "Branch support", "Branch type", "Specific families",
                    "With no related protein outside", "Members"),
                   ((g["name"], len(g["genomes"]), g["support"], "internal" if g["internal"] else "single genome",
                     len(g["families"]), len(g["families"]) - g["related"],
                     ", ".join(sorted(names[ID] for ID in g["genomes"]))) for g in groups))
    with open(os.path.join(folder, REPORT_FILE), "w", encoding="utf-8") as out:
        out.write(_page(names, pan, quality, distribution, groups, no_clades))
    return pan, quality


_STYLE = """
:root{color-scheme:light;--bg:#fff;--text:#191919;--soft:#666;--line:#ddd;--pan:#257de0;--core:#f47230}
@media(prefers-color-scheme:dark){:root{color-scheme:dark;--bg:#191919;--text:#efefef;--soft:#9c9c9c;
--line:#3a3a3a;--pan:#338ced;--core:#e76624}}
body{background:var(--bg);color:var(--text);font:16px/1.5 system-ui,sans-serif;max-width:1000px;
margin:0 auto;padding:24px 16px}
h1{font-size:26px;margin:0}h2{font-size:20px;margin:40px 0 8px}
.soft,.note{color:var(--soft)}.note{font-size:14px}
.tiles{display:flex;flex-wrap:wrap;gap:32px;margin:16px 0}.tiles b{display:block;font-size:28px;line-height:1.2}
.scroll{overflow-x:auto}table{border-collapse:collapse;font-size:14px;width:100%}
th,td{text-align:right;padding:6px 10px;border-bottom:1px solid var(--line);vertical-align:top}
th{color:var(--soft);font-weight:600}.l{text-align:left}td.l{overflow-wrap:anywhere;min-width:140px}
svg{display:block;width:100%;height:auto}svg text{fill:var(--soft);font-size:13px}
svg .name{fill:var(--text);font-weight:600}
"""

_SCRIPT = """
(function(){var d=JSON.parse(document.getElementById('curve').textContent),s=document.getElementById('plot'),
h=document.getElementById('hair'),o=document.getElementById('read'),i=d.length-1;
function show(){h.setAttribute('x1',d[i][3]);h.setAttribute('x2',d[i][3]);h.style.display='';
o.textContent=d[i][0]+' genomes: '+d[i][1]+' families in total, '+d[i][2]+' in every genome';}
s.addEventListener('pointermove',function(e){var r=s.getBoundingClientRect(),x=(e.clientX-r.left)*800/r.width,b=0;
d.forEach(function(p,k){if(Math.abs(p[3]-x)<Math.abs(d[b][3]-x))b=k;});i=b;show();});
s.addEventListener('keydown',function(e){if(e.key==='ArrowLeft'&&i>0)i--;else if(e.key==='ArrowRight'&&i<d.length-1)i++;
else return;e.preventDefault();show();});})();
"""


def _ticks(top, wanted=5):
    raw = max(top, 1) / wanted
    size = 10 ** math.floor(math.log10(raw))
    step = max(1, next(size * m for m in (1, 2, 5, 10) if size * m >= raw))
    return [step * i for i in range(int(math.ceil(top / step)) + 1)]


def _chart(curve):
    """The pan- and core-genome curves as an SVG line chart."""
    left, right, top, bottom, width, height = 70, 680, 16, 310, 800, 360
    count = len(curve)
    ticks = _ticks(curve[-1][1])

    def x(k):
        return left + (right - left) * (k - 1) / max(count - 1, 1)

    def y(value):
        return bottom - (bottom - top) * value / ticks[-1]

    parts = ['<svg id="plot" viewBox="0 0 %d %d" role="img" tabindex="0" aria-label="Pan-genome and core-genome '
             'size against number of genomes">' % (width, height)]
    for tick in ticks:
        parts.append('<line x1="%d" x2="%d" y1="%.1f" y2="%.1f" stroke="var(--line)"/><text x="%d" y="%.1f" '
                     'text-anchor="end">%s</text>' % (left, right, y(tick), y(tick), left - 8, y(tick) + 4,
                                                      _number(tick)))
    step = max(1, int(_ticks(count, 8)[1]))
    for k in sorted({1, count} | {k for k in range(step, count, step) if count - k > step / 2}):
        parts.append('<text x="%.1f" y="%d" text-anchor="middle">%d</text>' % (x(k), bottom + 20, k))
    parts.append('<text x="%d" y="%d" text-anchor="middle">Genomes included</text>' % ((left + right) / 2, bottom + 42))
    parts.append('<line id="hair" y1="%d" y2="%d" stroke="var(--soft)" style="display:none"/>' % (top, bottom))
    label_y = [y(curve[-1][1]), y(curve[-1][2])]
    label_y[1] = max(label_y[1], label_y[0] + 18)
    for column, colour, name, at in ((1, "pan", "All families", label_y[0]), (2, "core", "In every genome", label_y[1])):
        parts.append('<polyline fill="none" stroke="var(--%s)" stroke-width="2" stroke-linejoin="round" points="%s"/>'
                     % (colour, " ".join("%.1f,%.1f" % (x(point[0]), y(point[column])) for point in curve)))
        parts.append('<circle cx="%.1f" cy="%.1f" r="4" fill="var(--%s)"/><text class="name" x="%d" y="%.1f">%s</text>'
                     % (x(count), y(curve[-1][column]), colour, right + 10, at + 4, name))
    data = [[k, _number(pan), _number(core), round(x(k), 1)] for k, pan, core in curve]
    parts.append('</svg><p class="note" id="read" aria-live="polite">Point at the chart, or use the arrow keys, for '
                 'the numbers at each step.</p><script type="application/json" id="curve">%s</script><script>%s</script>'
                 % (json.dumps(data), _SCRIPT))
    return "".join(parts)


def _table(header, rows, left=1):
    """An HTML table; the first ``left`` columns are text."""
    def cells(tag, row):
        return "".join('<%s%s>%s</%s>' % (tag, ' class="l"' if i < left else "", html.escape(str(cell)), tag)
                       for i, cell in enumerate(row))
    return '<div class="scroll"><table><thead><tr>%s</tr></thead><tbody>%s</tbody></table></div>' % (
        cells("th", header), "".join("<tr>%s</tr>" % cells("td", row) for row in rows))


def _page(names, pan, quality, distribution, groups, no_clades):
    count = len(names)
    widespread = sum(n for f, n in enumerate(pan["frequency"]) if f >= max(count * distribution - 1e-9, 1))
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
                 "<code>-d</code> setting.</p>" % (_number(widespread), "%g%%" % (100 * distribution)))
    if count > 1:
        parts.append(_chart(pan["curve"]))
    parts.append('<p>%s</p><p class="note">The curve is the average over every order of adding the genomes. The '
                 'trend is a guide: closely related or uneven sampling changes it. Table: Pan_Genome_Curve.tsv</p>'
                 % html.escape(growth_sentence(pan, count)))

    flagged = [q for q in quality if q["flags"]]
    assessed = [q for q in quality if q["assessed"]]
    parts.append("<h2>Genome quality</h2>")
    if not assessed:
        parts.append("<p>Not assessed: this needs at least %d genomes that share at least %d families.</p>"
                     % (MIN_QUALITY_GENOMES, MIN_EXPECTED_FAMILIES))
    else:
        parts.append("<p>%s of %d genomes flagged.</p>" % (len(flagged) or "None", count))
        order = sorted(quality, key=lambda q: (-len(q["flags"]), -q["missing_share"] - q["duplicated_share"],
                                               names[q["id"]]))
        parts.append(_table(
            ("Genome", "Flags", "Proteins", "Missing", "Duplicated", "Unique proteins"),
            ((names[q["id"]], "\u26a0 " + "; ".join(q["flags"]) if q["flags"] else
              ("" if q["assessed"] else "Not assessed"), _number(q["proteins"]),
              "%s of %s (%s)" % (_number(q["missing"]), _number(q["expected"]), _percent(q["missing_share"])),
              "%s of %s (%s)" % (_number(q["duplicated"]), _number(q["single"]), _percent(q["duplicated_share"])),
              _number(q["unique"])) for q in order), left=2))
        parts.append('<p class="note">Missing: families that at least %d%% of the other genomes have. Duplicated: '
                     'families that are single-copy in at least %d%% of the others. Genomes above %d%% missing or '
                     '%d%% duplicated are flagged. A flag is a reason to look, not a verdict. An incomplete assembly '
                     'raises the first; contamination by a relative, or genes broken into pieces, raises the '
                     'second. So can real biology: a distant or reduced genome lacks shared families. Contamination '
                     'by an unrelated organism mostly shows as an unusually high number of unique proteins instead. '
                     'Table: Genome_Quality.tsv</p>'
                     % (100 * EXPECTED_SHARE, 100 * EXPECTED_SHARE, 100 * MAX_MISSING, 100 * MAX_DUPLICATED))

    parts.append("<h2>Clade-specific proteins</h2>")
    if groups is None:
        parts.append("<p>%s</p>" % html.escape(no_clades))
    else:
        shown = [g for g in groups if g["internal"] and g["families"]]
        shown.sort(key=lambda g: (-(len(g["families"]) - g["related"]), -len(g["families"]), len(g["genomes"])))
        tips = len(groups[0]["tips"]) if groups else 0
        parts.append("<p>Families found in every genome of a group and in no other genome. %s</p>" % (
            "%d groups have at least one." % len(shown) if shown else "No group has any."))
        if tips < count:
            parts.append("<p>%d genomes are not in the tree. Families they hold are never counted as specific to "
                         "a group.</p>" % (count - tips))
        if shown:
            parts.append(_table(
                ("Group", "Genomes", "Branch support", "Size", "Specific families", "No relative elsewhere"),
                ((g["name"], _members(g, names), g["support"], len(g["genomes"]), _number(len(g["families"])),
                  _number(len(g["families"]) - g["related"])) for g in shown), left=3))
        parts.append('<p class="note">The tree is unrooted, so both sides of each branch are listed; only one of them '
                     'may be a true clade. &#8220;No relative elsewhere&#8221; counts the families whose example '
                     'protein matches nothing outside the group (E &lt; %g). The others are a distinct family, but a '
                     'related protein exists elsewhere. Families absent from just one genome are in the tables, not '
                     'here. Tables: Clade_Specific_Proteins.tsv (protein names), Clades.tsv (every group)</p>'
                     % OUTSIDE_MAX_EVALUE)
    parts.append("</body></html>\n")
    return "".join(parts)
