"""The reader: from a fetched gene list to its identifiers (docs/experiments/survey.md, "The reader").

A list is read by structure, never by the genes it names:

1. **Bytes to rows**: gzip and bzip2 are undone by their magic bytes; text is UTF-8 (undecodable bytes replaced); the
   delimiter is the tab where the first rows hold one, else the comma, else white space; quotes around a field are
   removed.
2. **Header**: the first row is a header when its cell in the identifier column does not have the column's form while
   most rows do, or, in a list without identifiers, when one of its cells is empty or a column name (`HEADER_RE`;
   a vendor's feature type such as `Gene Expression` is a value, not a column name).
3. **Columns**: the identifier column is the one whose values most often have the form of an Ensembl gene id (after a
   genome prefix such as `GRCh38_` or `mm10___` is set apart); the type column is one of few distinct values that holds
   `Gene Expression` or another of the vendor's feature types (`FEATURE_TYPES`); the symbol column is the first other
   column of text that is not a row number. Without an Ensembl id column, a column of another identifier scheme
   (`OTHER_FORMS`: NCBI Gene numbers, RefSeq, FlyBase, WormBase) names the form; else the list is of symbols.
4. **Forms and organisms**: an Ensembl gene id is `ENS` + a species code + `G` + 11 digits; its species is read from
   Ensembl's table of prefixes (`ensembl_prefixes.tsv`, from https://www.ensembl.org/info/genome/stable_ids/prefixes.html,
   fetched 2026-11-30). A version suffix (`.12`) is counted and removed.
5. **Set apart** (not genes of the list's organism, never dated): features whose type is not gene expression (antibody
   tags, guides, custom); ERCC spike-ins (`ERCC-` and five digits, the consortium's scheme); in a list of Ensembl ids,
   ids of another organism (a second organism of a mixed reference) and rows whose id has no identifier form (a
   transgene, a reporter, a custom feature).
"""
import bz2
import collections
import csv
import gzip
import io
import os
import re
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
ENS_GENE = re.compile(r"^(ENS[A-Z]*?)G(\d{11})(?:\.(\d+))?$")
ERCC = re.compile(r"^ERCC-\d{5}$")
GENOME_PREFIX = re.compile(r"^([A-Za-z][A-Za-z0-9.\-]*?)_+(?=ENS[A-Z]*G\d{11})")
SYMBOL_PREFIX = re.compile(r"^([A-Za-z][A-Za-z0-9.\-]*?)_{1,3}(?=\S)")
FEATURE_TYPES = ("Gene Expression", "Antibody Capture", "CRISPR Guide Capture", "Custom", "Peaks", "Multiplexing Capture")
OTHER_FORMS = {
    "ncbi_gene": re.compile(r"^\d{1,9}$"),
    "refseq": re.compile(r"^[NX][MR]_\d+(?:\.\d+)?$"),
    "flybase": re.compile(r"^FBgn\d{7}$"),
    "wormbase": re.compile(r"^WBGene\d{8}$"),
}
HEADER_RE = re.compile(r"^(?:|x|v\d+|unnamed.*|gene.*|feature.*|symbol.*|name.*|id.*|ensembl.*|index|row.*|var.*)$", re.I)
MOSTLY = 0.5  # the share of rows a column's form must reach to name the column


def load_prefixes(path=os.path.join(HERE, "ensembl_prefixes.tsv")):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["prefix"]] = r["species"]
    return out


PREFIXES = load_prefixes()


def species_of(code):
    """`ENSMUS` -> 'Mus musculus'; None for a prefix Ensembl's table does not hold."""
    return PREFIXES.get(code)


def organism_key(species):
    """'Mus musculus' -> 'mus_musculus' (IDTrack's and the benchmarks' organism names)."""
    return species.split("|")[0].strip().lower().replace(" ", "_") if species else None


def unpack(data):
    if data[:2] == b"\x1f\x8b":
        return gzip.decompress(data)
    if data[:3] == b"BZh":
        return bz2.decompress(data)
    return data


def rows_of(text):
    lines = [x for x in text.splitlines() if x.strip()]
    head = lines[:50]
    if any("\t" in x for x in head):
        delim = "\t"
    elif any("," in x for x in head):
        delim = ","
    else:
        delim = None
    if delim:
        rows = list(csv.reader(io.StringIO("\n".join(lines)), delimiter=delim, quotechar='"'))
    else:
        rows = [x.split() for x in lines]
    return [[c.strip().strip('"').strip("'") for c in r] for r in rows], {"\t": "tab", ",": "comma", None: "space"}[delim]


def ensembl_of(value):
    """(genome prefix or None, unversioned id, version or None, species code) of an Ensembl gene id, else None."""
    pre = None
    m = GENOME_PREFIX.match(value)
    if m:
        pre, value = m.group(1), value[m.end():]
    e = ENS_GENE.match(value)
    if not e:
        return None
    return pre, f"{e.group(1)}G{e.group(2)}", e.group(3), e.group(1)


def read_list(data, name=""):
    """The reading of one list (module docstring): a dict of counts, forms and the identifiers to date."""
    out = dict(name=name, bytes=len(data), problem=None)
    try:
        text = unpack(data).decode("utf-8", "replace")
    except (OSError, EOFError, ValueError, zlib.error) as e:
        out.update(problem=f"unreadable: {type(e).__name__}: {e}")
        return out
    rows, delim = rows_of(text)
    out.update(delimiter=delim, rows_raw=len(rows))
    if not rows:
        out.update(problem="empty")
        return out
    width = collections.Counter(len(r) for r in rows).most_common(1)[0][0]
    out["columns"] = width
    body = rows[1:] if len(rows) > 1 else rows
    cols = range(width)

    def col(i, rs):
        return [r[i] if i < len(r) else "" for r in rs]

    ens_share = {i: sum(1 for v in col(i, body) if ensembl_of(v)) / max(1, len(body)) for i in cols}
    id_col = max(cols, key=lambda i: (ens_share[i], -i)) if cols else None
    has_ids = id_col is not None and ens_share[id_col] >= MOSTLY
    # header
    first = rows[0]
    if has_ids:
        header = not ensembl_of(first[id_col] if id_col < len(first) else "")
    else:
        header = any(HEADER_RE.match(c) and c not in FEATURE_TYPES for c in first) and len(rows) > 1
    data_rows = rows[1:] if header else rows
    out.update(header=header, rows=len(data_rows), header_cells=first if header else None)
    # type column
    type_col = None
    for i in cols:
        if has_ids and i == id_col:
            continue
        vals = set(col(i, data_rows))
        if len(vals) <= 20 and vals & set(FEATURE_TYPES):
            type_col = i
            break
    # symbol column

    def is_rownumber(i):
        v = col(i, data_rows[:200])
        return bool(v) and all(x.isdigit() for x in v) and [int(x) for x in v] == list(range(int(v[0]), int(v[0]) + len(v)))

    sym_col = None
    for i in cols:
        if (has_ids and i == id_col) or i == type_col or is_rownumber(i):
            continue
        v = [x for x in col(i, data_rows) if x]
        if v and sum(1 for x in v if not x.replace(".", "").isdigit()) >= MOSTLY * len(v):
            sym_col = i
            break
    out.update(id_column=id_col if has_ids else None, symbol_column=sym_col, type_column=type_col)
    # forms
    if has_ids:
        out["form"] = "ensembl"
    else:
        other = None
        for i in cols:
            if is_rownumber(i):
                continue
            v = [x for x in col(i, data_rows) if x]
            for f, rx in OTHER_FORMS.items():
                if v and sum(1 for x in v if rx.match(x)) >= MOSTLY * len(v):
                    other = f
                    break
            if other:
                break
        out["form"] = f"other:{other}" if other else ("symbols" if sym_col is not None else "unread")
    # rows: set apart, ids, symbols
    apart = collections.Counter()
    examples = collections.defaultdict(list)
    species = collections.Counter()
    genome_prefixes = collections.Counter()
    versioned = 0
    ids = collections.defaultdict(list)  # organism -> unversioned ids, in order
    syms = collections.defaultdict(list)  # organism (or None) -> symbols, in order

    def setapart(kind, value):
        apart[kind] += 1
        if len(examples[kind]) < 5:
            examples[kind].append(value)

    rows_species = []
    for r in data_rows:
        idv = r[id_col] if has_ids and id_col < len(r) else None
        sym = r[sym_col] if sym_col is not None and sym_col < len(r) else None
        typ = r[type_col] if type_col is not None and type_col < len(r) else None
        if typ is not None and typ != "Gene Expression":
            setapart(f"type:{typ}", idv or sym)
            continue
        if (idv and ERCC.match(idv)) or (sym and ERCC.match(sym)):
            setapart("spike_in", idv or sym)
            continue
        if has_ids:
            e = ensembl_of(idv or "")
            if not e:
                setapart("no_identifier_form", idv)
                continue
            pre, uid, ver, code = e
            sp = species_of(code)
            if pre:
                genome_prefixes[pre] += 1
            if ver is not None:
                versioned += 1
            species[sp or f"unknown:{code}"] += 1
            if pre and sym and sym.startswith(pre):  # a mixed reference prefixes the symbol as it prefixes the id
                sym = sym[len(pre):].lstrip("_")
            rows_species.append((sp, uid, sym))
        else:
            if sym:
                m = SYMBOL_PREFIX.match(sym)
                syms[None].append(sym)
                if m:
                    genome_prefixes[m.group(1)] += 1
    if has_ids:
        main = species.most_common(1)[0][0] if species else None
        for sp, uid, sym in rows_species:
            if sp != main:
                setapart("second_organism", uid)
            org = organism_key(sp) if sp else None
            ids[org].append(uid)
            if sym:
                syms[org].append(sym)
        out["species"] = dict(species)
        out["main_organism"] = organism_key(main) if main and not main.startswith("unknown:") else None
    out.update(versioned=versioned, set_apart=dict(apart), set_apart_examples=dict(examples),
               genome_prefixes=dict(genome_prefixes.most_common(5)))
    pairs = collections.defaultdict(dict)  # organism -> {(id, symbol): None}: the list's two columns, row by row
    for sp, uid, sym in rows_species:
        if sym and sp:
            pairs[organism_key(sp)][(uid, sym)] = None
    out["pairs"] = {k: [list(p) for p in v] for k, v in pairs.items()}
    out["ids"] = {k: list(dict.fromkeys(v)) for k, v in ids.items() if k}
    out["symbols"] = {(k or "_unknown"): list(dict.fromkeys(v)) for k, v in syms.items()}
    out["n_ids"] = sum(len(v) for v in out["ids"].values())
    out["n_symbols"] = sum(len(v) for v in out["symbols"].values())
    return out
