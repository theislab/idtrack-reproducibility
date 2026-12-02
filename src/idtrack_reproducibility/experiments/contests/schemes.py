"""The contest of the scheme rules: a string read as the identifier of another database that its form embeds (a name
`<prefix><accession>`, an accession with a suffix), by the schemes a graph measures among its own identifiers
(`identifier_schemes` of the graph's record: per database, `embeds`, each `{form, prefix, suffix, database, rows}`).

It is written and tested now and runs when the graphs record their schemes (graph format 7) and the readings read
them: the judge is the paper's own lead variants (the association catalogue's use case, `uc_gwas`: the gene read is
on, nearest to or within 1 Mb of a lead variant of the paper that reported the string), on the open half of that use
case's fold. No scheme is typed here: the forms, prefixes and suffixes are the graph's measurements.
"""
import re

_FORM = re.compile(r"^([^0-9]*)(.*)$", re.DOTALL)
_NUMBER = re.compile(r"[0-9]+(?:\.[0-9]+)?")


def form(identifier):
    """The form of an identifier: its characters before the first digit, then `#` where the rest is a number (with a
    version), `*` for any other rest (the graph's own rule of forms)."""
    head, rest = _FORM.match(str(identifier)).groups()
    return head + ("#" if _NUMBER.fullmatch(rest) else "*" if rest else "")


def _suffix_pattern(suffix):
    return re.compile("(" + re.escape(suffix).replace(r"\#", "[0-9]+").replace("#", "[0-9]+") + ")$")


def readings(string, schemes, known=None):
    """Every (database, accession, scheme's database, rows) that a string reads as by a measured embedded scheme; an
    entry that rests on one identifier reads nothing. A prefix reads the rest of a string of the scheme's form; a
    suffix reads what precedes it only where that is an accession of the embedded database that the graph holds
    (`known(database, accession)`): an accession with a suffix, not any string that ends like one."""
    out = []
    for db, scheme in sorted(schemes.items()):
        for e in scheme.get("embeds", ()):
            if int(e.get("rows", 0)) <= 1:
                continue
            prefix, suffix = e.get("prefix", ""), e.get("suffix", "")
            if prefix and string.startswith(prefix) and len(string) > len(prefix) and form(string) == e["form"]:
                out.append((e["database"], string[len(prefix):], db, int(e["rows"])))
            elif suffix and not prefix:
                m = _suffix_pattern(suffix).search(string)
                if m and m.start() > 0 and (known is None or known(e["database"], string[:m.start()])):
                    out.append((e["database"], string[:m.start()], db, int(e["rows"])))
    return sorted(set(out))


def scheme_class(string, schemes, known=None):
    """The unit is in the contest where the string reads as exactly one embedded identifier (one database and
    accession, by however many of the graph's schemes); the first scheme that reads it is named."""
    found = readings(string, schemes, known)
    return found[0] if len({(d, a) for d, a, _, _ in found}) == 1 else None
