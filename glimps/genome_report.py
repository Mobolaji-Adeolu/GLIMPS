"""The optional genome comparison report (--Genome_Report).

Two analyses built from the protein families a core-genome run has
already found, written to "GLIMPSe Output/Genome_Report" as a web page
and as data files for further analysis:

* pan-genome summary: core, accessory and genome-unique families, and
  how both counts change as genomes are added;
* genome quality flags: genomes missing families nearly all the others
  have, or holding extra copies of families that are single-copy in
  nearly all the others.

Nothing here feeds back into the run: families, supermatrix, tree and
the other tables are the same with or without the report.
"""

import html
import math
import os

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
MISSING, DUPLICATED = "Missing expected families", "Unexpected duplicates"
# Too few genomes or expected families give meaningless percentages.
MIN_QUALITY_GENOMES = 4
MIN_EXPECTED_FAMILIES = 20
MIN_GROWTH_GENOMES = 5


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


def write_report(folder, names, families, distribution, headers):
    """Writes the data files and then the HTML page (last, so that its
    presence means the report is complete)."""
    os.makedirs(folder, exist_ok=True)
    genome_ids = sorted(names)
    count = len(genome_ids)
    copies = copy_numbers(families)
    pan = pan_genome(copies, count)
    quality = genome_quality(copies, genome_ids)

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
           "flag_missing", "flag_duplicated"),
          ((names[q["id"]], q["proteins"], q["families"], q["unique"], q["expected"], q["missing"],
            "%.2f" % (100 * q["missing_share"]), q["single"], q["duplicated"],
            "%.2f" % (100 * q["duplicated_share"]), "yes" if q["assessed"] else "no",
            "yes" if MISSING in q["flags"] else "no", "yes" if DUPLICATED in q["flags"] else "no")
           for q in quality))
    table("Families.tsv", ("family", "category", "genomes", "proteins", "example_protein"),
          ((name, category(copies[name], count), len(copies[name]), len(members), headers.get(members[0], ""))
           for name, members in families.items()))
    table("Family_Copy_Numbers.tsv", ["family"] + [names[ID] for ID in genome_ids],
          ([name] + [copies[name].get(ID, 0) for ID in genome_ids] for name in families))
    table("Family_Members.tsv", ("family", "genome", "protein", "description"),
          ((name, names[ID[:4]]) + _split_header(headers.get(ID, ID))
           for name, members in families.items() for ID in sorted(members)))
    with open(os.path.join(folder, REPORT_FILE), "w", encoding="utf-8") as out:
        out.write(_page(names, pan, quality, distribution))


def _split_header(header):
    """(protein name, description) of a FASTA header."""
    name, _, description = header.partition(" ")
    return name, description


def _widespread(pan, count, distribution):
    return sum(n for f, n in enumerate(pan["frequency"]) if f >= max(count * distribution - 1e-9, 1))


DATA_FILES = (
    ("Pan_Genome_Summary.tsv", "The pan-genome numbers above, one per row"),
    ("Pan_Genome_Curve.tsv", "Average number of families in total, and in every genome, for each number of genomes"),
    ("Genome_Quality.tsv", "The genome quality table, with each flag in its own column"),
    ("Families.tsv", "Every family: category, genomes, proteins and an example protein"),
    ("Family_Copy_Numbers.tsv", "Copies of every family (rows) in every genome (columns)"),
    ("Family_Members.tsv", "Every protein with its family, genome, original name and description"),
)

_STYLE = """
:root{color-scheme:light;--bg:#fff;--text:#191919;--soft:#666;--line:#ddd}
@media(prefers-color-scheme:dark){:root{color-scheme:dark;--bg:#191919;--text:#efefef;--soft:#9c9c9c;--line:#3a3a3a}}
body{background:var(--bg);color:var(--text);font:16px/1.5 system-ui,sans-serif;max-width:1000px;
margin:0 auto;padding:24px 16px}
h1{font-size:26px;margin:0}h2{font-size:20px;margin:40px 0 8px}
.soft,.note{color:var(--soft)}.note{font-size:14px}
.tiles{display:flex;flex-wrap:wrap;gap:32px;margin:16px 0}.tiles b{display:block;font-size:28px;line-height:1.2}
.scroll{overflow-x:auto}table{border-collapse:collapse;font-size:14px;width:100%}
th,td{text-align:right;padding:6px 10px;border-bottom:1px solid var(--line);vertical-align:top}
th{color:var(--soft);font-weight:600}.l{text-align:left}td.l{overflow-wrap:anywhere;min-width:140px}
"""


def _table(header, rows, left=1):
    """An HTML table; the first ``left`` columns are text."""
    def cells(tag, row):
        return "".join('<%s%s>%s</%s>' % (tag, ' class="l"' if i < left else "", html.escape(str(cell)), tag)
                       for i, cell in enumerate(row))
    return '<div class="scroll"><table><thead><tr>%s</tr></thead><tbody>%s</tbody></table></div>' % (
        cells("th", header), "".join("<tr>%s</tr>" % cells("td", row) for row in rows))


def _page(names, pan, quality, distribution):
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
                     'by an unrelated organism mostly shows as an unusually high number of unique proteins '
                     'instead.</p>'
                     % (100 * EXPECTED_SHARE, 100 * EXPECTED_SHARE, 100 * MAX_MISSING, 100 * MAX_DUPLICATED))

    parts.append("<h2>Data files</h2><p>Tab-separated, in the same folder as this page. Family names match across "
                 "all of them.</p>")
    parts.append(_table(("File", "Contents"), DATA_FILES, left=2))
    parts.append("</body></html>\n")
    return "".join(parts)
