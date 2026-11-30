"""The stated release: what a deposit's own metadata says of its annotation (docs/experiments/survey.md, "The stated
release").

The text read is the series' SOFT file (`soft/<GSE>_family.soft.gz`: the series record and every sample record): the
fields `FIELDS` (processing lines, descriptions, the overall design and the summary). The patterns, the vendor's table
and GENCODE's table are data in one file, `stated.tsv`:

- `pattern` rows: a regular expression (case-insensitive) with named groups: `ensembl` (an Ensembl release, for the
  species an Ensembl file name gives (`species`) or the organism of a GRC assembly (`asm`: GRCh human, GRCm mouse),
  else for the series' organisms), `gencode`
  (a GENCODE release, `M` for mouse), `package` with or without `genome` (a 10x reference package), `assembly` (an
  assembly only, never read as a release), `software` (the version of the vendor's software, never read as a release);
- `vendor` rows: 10x's reference packages, the genome and the Ensembl release, as 10x's release notes give them (the
  address in `source`);
- `gencode` rows: GENCODE's releases and the Ensembl release of each, as GENCODE's tables of releases give them.

A deposit's statement is the set of Ensembl releases its matches give, by organism (a package without a genome takes
the series' organisms' rows of the vendor's table; a GENCODE release its organism's row: human for `v32`, mouse for
`M23`). A series none of whose patterns gives a release is "not stated by pattern" (with the assembly where one is
stated); such series go to a sample read by a person (`reading_sample`).
"""
import collections
import csv
import os
import random
import re
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
FIELDS = ("!Sample_data_processing", "!Sample_description", "!Series_overall_design", "!Series_summary",
          "!Sample_extract_protocol_ch1", "!Series_data_processing")
ENSEMBL_MIN, ENSEMBL_MAX = 19, 116  # the releases Ensembl has made with GTF files to name (19 to the current)


def load(path=os.path.join(HERE, "stated.tsv")):
    pats, vendor, gencode = [], collections.defaultdict(list), {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["kind"] == "pattern":
                pats.append((r["key"], re.compile(r["pattern"], re.I)))
            elif r["kind"] == "vendor":
                vendor[r["key"]].append((r["organism"], r["assembly"], int(r["ensembl_release"])))
            elif r["kind"] == "gencode":
                gencode[(r["organism"], r["key"].upper())] = int(r["ensembl_release"])
    return pats, dict(vendor), gencode


PATTERNS, VENDOR, GENCODE = load()


def soft_text(data):
    """The lines of a SOFT file (gzip undone) whose field is one of `FIELDS`: [(field, sample or series, text)]."""
    partial = False
    if data[:2] == b"\x1f\x8b":
        d = zlib.decompressobj(16 + zlib.MAX_WBITS)  # a head of the file (a byte range) decompresses as far as it goes
        try:
            data = d.decompress(data)
            partial = not d.eof
        except zlib.error:
            data, partial = b"", True
        if partial and b"\n" in data:
            data = data[:data.rindex(b"\n")]  # the last line may be cut
    out, where = [], None
    for line in data.decode("utf-8", "replace").splitlines():
        if line.startswith("^SAMPLE") or line.startswith("^SERIES"):
            where = line.split("=", 1)[1].strip() if "=" in line else None
            continue
        if "=" not in line:
            continue
        field, text = line.split("=", 1)
        field = field.strip()
        if field in FIELDS:
            out.append((field, where, text.strip()))
    return out, partial


DATE_FIELDS = ("!Series_submission_date", "!Series_last_update_date", "!Series_status", "!Sample_submission_date")


def soft_dates(data):
    """The dates a SOFT file's head gives: the series' submission, last update and public date ("Public on <date>"),
    and the earliest and latest submission of its samples (ISO dates; None where the head holds none)."""
    import datetime
    if data[:2] == b"\x1f\x8b":
        try:
            data = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(data)
        except zlib.error:
            data = b""

    def iso(text):
        text = text.replace("Public on", "").strip()
        for fmt in ("%b %d %Y", "%B %d %Y"):
            try:
                return datetime.datetime.strptime(text, fmt).date().isoformat()
            except ValueError:
                pass
        return None

    out = dict(submitted=None, last_update=None, public=None, samples_first=None, samples_last=None)
    samples = []
    for line in data.decode("utf-8", "replace").splitlines():
        if "=" not in line or not line.startswith("!"):
            continue
        field, text = (x.strip() for x in line.split("=", 1))
        if field == "!Series_submission_date":
            out["submitted"] = iso(text)
        elif field == "!Series_last_update_date":
            out["last_update"] = iso(text)
        elif field == "!Series_status":
            out["public"] = iso(text)
        elif field == "!Sample_submission_date":
            d = iso(text)
            if d:
                samples.append(d)
    if samples:
        out.update(samples_first=min(samples), samples_last=max(samples))
    return out


def matches(text):
    """[(pattern, group dict, matched text)] of every pattern in one text."""
    out = []
    for name, rx in PATTERNS:
        for m in rx.finditer(text):
            out.append((name, {k: v for k, v in m.groupdict().items() if v}, m.group(0)))
    return out


def releases_of(name, groups, organisms):
    """{organism: Ensembl release} a match gives (empty for an assembly or a software version)."""
    out = {}
    if "ensembl" in groups:
        r = int(groups["ensembl"])
        if "species" in groups:  # an Ensembl file's name gives its species
            owners = [groups["species"].lower()]
        elif "asm" in groups:  # the Genome Reference Consortium's names: GRCh human, GRCm mouse
            owners = ["homo_sapiens" if groups["asm"].startswith("GRCh") else "mus_musculus"]
        else:
            owners = organisms or ["_unknown"]
        if ENSEMBL_MIN <= r <= ENSEMBL_MAX:
            for o in owners:
                out[o] = r
    elif "gencode" in groups:
        g = groups["gencode"].upper()
        org = "mus_musculus" if g.startswith("M") else "homo_sapiens"
        if (org, g) in GENCODE:
            out[org] = GENCODE[(org, g)]
    elif "package" in groups:
        rows = VENDOR.get(groups["package"].upper(), [])
        genome = groups.get("genome")
        for org, asm, rel in rows:
            if genome and asm.lower() != genome.lower():
                continue
            if not genome and organisms and org not in organisms:
                continue
            out.setdefault(org, set()).add(rel)
        out = {o: (min(v) if len(v) == 1 else sorted(v)) for o, v in out.items()}
    return out


def statement(soft, organisms):
    """What one series states: releases by organism (each with the patterns and texts that gave it), assemblies,
    software versions, and the fields read."""
    lines, partial = soft_text(soft)
    rel = collections.defaultdict(lambda: collections.defaultdict(list))
    asm, soft_v = collections.Counter(), collections.Counter()
    for field, where, text in lines:
        for name, groups, hit in matches(text):
            if "assembly" in groups:
                asm[groups["assembly"]] += 1
            if "software" in groups:
                soft_v[groups["software"]] += 1
            for org, r in releases_of(name, groups, organisms).items():
                for x in (r if isinstance(r, list) else [r]):
                    rel[org][x].append(dict(pattern=name, text=hit, field=field, record=where))
    releases = {o: {str(r): ev[:3] for r, ev in sorted(v.items())} for o, v in rel.items()}
    return dict(stated=bool(releases), releases=releases, assemblies=dict(asm), software=dict(soft_v),
                lines_read=len(lines), samples_read=len({w for _f, w, _t in lines if w and w.startswith("GSM")}),
                soft_partial=partial)


def reading_sample(rows, n=20, seed=20261130):
    """A seeded sample of the series not stated by pattern, for reading by a person."""
    pool = sorted(r["accession"] for r in rows if not r.get("stated"))
    return sorted(random.Random(seed).sample(pool, min(n, len(pool))))
