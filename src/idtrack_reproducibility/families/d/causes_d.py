"""Family D's causes (a plugin of F0's causes.py: `--plugin families/d/causes_d.py`).

D3 reads a marker symbol as Ensembl's display name at the release read; D2 infers a list's release; D4 asks mixed
lists in one batch call. The tests read the row's line where they need it (D3's by qid), and run before the generic
tests for D's lines only:

- `d3_read_elsewhere` (e): a symbol asked without a release, read at another release than Ensembl's names say;
- `d3_name_in_other_source` (e): the answer adds genes that carry the string in another name source or as a synonym;
- `d3_part_of_several` (c), `d3_nothing` (c): a part of a name of several genes; nothing answered where Ensembl names
  a gene so;
- `d2_names_read_at_last_release` (a): a symbol list's releases inferred from names read at the graph's last release;
- `d4_missing_value_answered` (a), `d4_mirbase_form` (c), `d4_separator_synonym` (e): D4's items.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
from idtrack_reproducibility.families import causes as K
from idtrack_reproducibility.families import lines as L

_D3 = {}


def d3_line(c):
    """The latest D3 line of the row's qid."""
    if not str(c.r.get("qid", "")).startswith("d3|"):
        return None
    org = c.w.org
    if org not in _D3:
        sets = [s for s in L.set_names("d", org) if s.startswith("d3")]
        lines, _, _ = L.load("d", org, sets)
        _D3[org] = {q["qid"]: q for q in lines if q["qid"].startswith("d3|")}
    return _D3[org].get(c.r["qid"])


def d3_read_elsewhere(c):
    """D3 `default`: IDTrack read the symbol at another release than Ensembl's names say (the truth reads it at 115
    where it is a display name there, else at the latest release where it is one; IDTrack reads any name database)."""
    q = d3_line(c)
    if not q or not c.res or q.get("from_release") is not None:
        return None
    ra = c.res.get("from_release")
    if ra is not None and q.get("read_at") is not None and int(ra) != int(q["read_at"]):
        return f"{q['id']}: read at {ra} (match {c.res.get('match')}), Ensembl's names at {q['read_at']}"
    return None


def d3_name_in_other_source(c):
    """D3: the genes the answer adds carry the string in another name source or as a synonym at the release read, not as
    Ensembl's display name (rule `names_before_synonyms`; the truth reads display names only)."""
    q = d3_line(c)
    if not q or not c.res:
        return None
    extra = c.gotb - set(q.get("expect") or []) - set(q.get("open_within") or []) - set(q.get("broad") or [])
    if not extra:
        return None
    parts = []
    for g in sorted(extra):
        ps = c.paths_to(g)
        if not ps or not ps[0]["edge_dbs"][0]:
            return None
        e0, d0 = ps[0]["edges"][0], ps[0]["edge_dbs"][0]
        parts.append(f"{g} via {','.join(sorted({x.split('@')[0] for x in d0}))[:60]} at {e0[3] if len(e0) > 3 else '?'}")
    return f"{q['id']} at {q.get('read_at')}: " + "; ".join(parts)[:300]


def d3_nothing(c):
    q = d3_line(c)
    if not q or c.got or not q.get("expect"):
        return None
    m = c.res.get("match") if c.res else None
    return f"{q['id']} at {q.get('read_at')}: nothing answered (match {m}); Ensembl -> {','.join(q['expect'])[:60]}"


def d3_part_of_several(c):
    q = d3_line(c)
    if not q or not c.gotb or len(q.get("expect") or []) < 2:
        return None
    if c.gotb < set(q["expect"]):
        return f"{q['id']} at {q.get('read_at')}: {len(c.gotb)} of the {len(q['expect'])} genes Ensembl names so"
    return None


MISSING = {"nan", "na", "none", "null", "n/a", ""}


def d4_missing_value_answered(c):
    """D4: a missing-value string in a list (`nan`, `NA`, `None`, `null`) answered (nothing, or a gene) where 71690ab's
    specification, rule `missing_values`, raises MissingValueError for that item."""
    if not str(c.r.get("qid", "")).startswith("d4|"):
        return None
    if str(c.id).strip().lower() in MISSING:
        return f"{c.id!r} in a list: answered {','.join(sorted(c.gotb)) or 'nothing'}; rule `missing_values` raises MissingValueError for it"
    return None


MIRBASE_FORM = __import__("re").compile(r"^[a-z]{3}[-_.]?(mir|let|lin)[-_.]", __import__("re").I)


def d4_mirbase_form(c):
    """D4: a miRBase name, in any of its separator forms (the harness's separator variants), not found: miRBase names
    are not in the graph (rule `mirbase_genes`), as the item's single call."""
    if not str(c.r.get("qid", "")).startswith("d4|") or c.got:
        return None
    if MIRBASE_FORM.match(str(c.id)):
        return f"{c.id}: a miRBase name (form of the harness's line); not found"
    return None


def d2_names_read_at_last_release(c):
    """D2: a list of symbols whose inferred releases are not the releases its Ensembl display
    names fit best: infer_source resolves every string at the graph's last release (its docstring), so a name that
    changed is not counted and a name new since counts at the newest releases only, and it counts a name in every name
    database, so neighbouring releases where the names live in another source tie (rule `inference_per_release`, decided,
    reads them at each candidate release)."""
    if not str(c.r.get("qid", "")).startswith("d2") or c.kind != "d2_symbols":
        return None
    return f"inferred {','.join(sorted(c.got))[:40]}; Ensembl's names fit {','.join(sorted(c.exp))[:40]}"


def d4_separator_synonym(c):
    """D4: a case or separator variant of a name (the harness's `case_variant`, `separator_variant` lines) that IDTrack reads
    as a synonym of other genes, at the latest release where that spelling is one (match `synonym:separator`)."""
    if not str(c.r.get("qid", "")).startswith("d4|") or not c.res:
        return None
    if str(c.res.get("match") or "").startswith(("synonym:separator", "synonym:case")):
        return f"{c.id}: read as a synonym at {c.read_at} by the separator search; got {','.join(sorted(c.gotb))[:80]}"
    return None


import __main__  # noqa: E402

for mod in {id(m): m for m in (K, __main__) if hasattr(m, "register") and hasattr(m, "TESTS")}.values():
    first = mod.TESTS[0].__name__[2:]
    for name, cls, dec, text, fn in (
            ("d3_read_elsewhere", "e", "rule `start_release`",
             "D3 default: IDTrack reads the symbol at another release than Ensembl's display names place it", d3_read_elsewhere),
            ("d3_name_in_other_source", "e", "rule `names_before_synonyms`",
             "D3: the answer adds genes that carry the string in another name source or as a synonym", d3_name_in_other_source),
            ("d3_part_of_several", "c", "rule `mirbase_genes`",
             "D3: a name of several genes; `all` returns only some of them", d3_part_of_several),
            ("d3_nothing", "c", "-", "D3: Ensembl names a gene so at the release read; IDTrack answers nothing", d3_nothing)):
        mod.register(name, cls, dec, text, fn, before="external_bridge")
    mod.register("d2_names_read_at_last_release", "a", "rule `inference_per_release`",
                 "D2: a symbol list's releases inferred from names read at the graph's last release, in every name database", d2_names_read_at_last_release,
                 before=first)
    mod.register("d4_separator_synonym", "e", "rule `names_before_synonyms`; the separator search",
                 "D4: a separator variant read as another gene's synonym at an older release by the separator search",
                 d4_separator_synonym, before="external_bridge")
    mod.register("d4_mirbase_form", "c", "rule `mirbase_genes`", "D4: a miRBase name in a separator form, not found (miRBase not in the graph)",
                 d4_mirbase_form, before="external_bridge")
    mod.register("d4_missing_value_answered", "a", "rule `missing_values` (71690ab)",
                 "D4: a missing-value string in a list is answered instead of raising MissingValueError for that item",
                 d4_missing_value_answered, before=first)
    mod.register_kinds(names=("d3_symbol",))
