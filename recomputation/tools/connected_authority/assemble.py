"""The part's table, recomputed_part.tsv: the 22 keys of the experiments `connected` and `authority_record` (with the
rows ncbi, protein and symbols of Table 1), stated beside recomputed, with the tolerance each comparison allows.

Usage: python assemble.py   (in the group's output folder; run.py's step, after authority_recompute.py,
connected_recompute.py for both organisms and stated_values.py)

Reads, in the output folder (common.out_folder("tools")): out/stated_values.tsv (stated_values.py),
part_connected_authority/out/authority_recomputed_homo_sapiens.json (authority_recompute.py),
part_connected_authority/out/connected_recomputed_{homo_sapiens,mus_musculus}.json (connected_recompute.py); nothing
of the data root. Writes part_connected_authority/recomputed_part.tsv (key, stated, recomputed, agrees,
how recomputed, script), which build_recomputed.py merges into the group's table.
"""
import csv, json

from common import out_folder

P = str(out_folder("tools"))
O = P + "/part_connected_authority"
stated = {}
for r in csv.reader(open(P + "/out/stated_values.tsv"), delimiter="\t"):
    if r and r[0].split(".")[0] in ("connected", "authority_record") or (r and r[0].startswith(("table1.ncbi.", "table1.protein.", "table1.symbols."))):
        stated[r[0]] = (r[1], json.loads(r[2]) if r[2].startswith("[") else r[2])
A = json.load(open(O + "/out/authority_recomputed_homo_sapiens.json"))
H = json.load(open(O + "/out/connected_recomputed_homo_sapiens.json"))
M = json.load(open(O + "/out/connected_recomputed_mus_musculus.json"))
rows = []
def pct(x, d=1): return f"{100 * x:.{d}f}%"
def close(a, b, tol): return abs(a - b) <= tol
def add(key, rec, ok, how, script):
    rows.append((key, stated[key][0], rec, "yes" if ok else "no", how, script))
# ---- authority
ck = A["committee_knows|sealed"]; od = A["one_database|sealed"]; pk = A["paired_knows|sealed"]
def auth(key, cell, route, out, turned=False):
    raw = stated[key][1]; e, l1, h1, l2, h2 = cell[route][out]; n = cell[route]["units"]
    ok = close(e, raw[0], 5e-7) and n == raw[3] and close(l1, raw[1], 0.003) and close(h1, raw[2], 0.003)
    add(key, f"{pct(e)} ({pct(l1)}–{pct(h1)}; second seed {pct(l2)}–{pct(h2)}); {n} units, {cell[route]['lines']} lines; raw {e:.6f}", ok,
        "lines, stored routes and IDTrack's stored answers; own fold, own outcome rule, own updater and exact matching (0 of 205,860 lines differ from the stored routes); bootstrap over units, 2,000 draws, seeds 1 and 2", "code/authority_recompute.py")
auth("authority_record.committee_share", ck, "updater", "right")
auth("authority_record.idtrack_share", ck, "idtrack_inferred", "right")
auth("authority_record.one_database_idtrack_share", od, "idtrack_inferred", "right")
auth("table1.symbols.committee_wrong_share", ck, "updater", "wrong")
auth("table1.symbols.exact_share", ck, "exact_symbol", "right")
auth("table1.symbols.idtrack_wrong_share", ck, "idtrack_inferred", "wrong")
raw = stated["authority_record.committee_margin_points"][1]; e, l1, h1, l2, h2 = pk["diff"]
ok = close(-e, raw[0], 5e-7) and pk["units"] == raw[3] and close(-h1, raw[1], 0.003) and close(-l1, raw[2], 0.003)
add("authority_record.committee_margin_points", f"{-100 * e:.1f} ({-100 * h1:.1f}–{-100 * l1:.1f}; second seed {-100 * h2:.1f}–{-100 * l2:.1f}); {pk['units']} units, {pk['lines']} lines; only the committee right on {pk['only_updater']} lines, only IDTrack on {pk['only_idtrack']}; raw {-e:.6f}", ok,
    "paired on the same lines, the committee's updater less IDTrack; bootstrap over units, seeds 1 and 2", "code/authority_recompute.py")
# ---- connected
def conn(key, J, fam, slice_, route, cls, both=True):
    raw = stated[key][1]; s = J[f"{fam}|{slice_}|sealed|{route}|{cls}"]; b = J[f"{fam}|{slice_}|both|{route}|{cls}"]
    ok = close(s["share"], raw[0], 5e-7) and s["n"] == raw[3] and s["k"] == raw[4] and (not both or (b["k"] == raw[6] and b["n"] == raw[7]))
    wil = ""
    if s["k"] in (0, s["n"]):  # the stated interval of a share of 0 or 1 is Wilson's, the bootstrap is degenerate
        z2 = 1.959964 ** 2; n = s["n"]
        lo = 0.0 if s["k"] == 0 else n / (n + z2); hi = z2 / (n + z2) if s["k"] == 0 else 1.0
        ok = ok and close(lo, raw[1], 5e-5) and close(hi, raw[2], 5e-5)
        wil = f"; Wilson's interval {lo:.5f}–{hi:.5f} (the bootstrap is degenerate: {s['lo']:.1f}–{s['hi']:.1f})"
    else:
        ok = ok and close(s["lo"], raw[1], 0.006) and close(s["hi"], raw[2], 0.006)
    add(key, f"{s['k']} of {s['n']} = {pct(s['share'])} ({pct(s['lo'])}–{pct(s['hi'])}; second seed {pct(s['lo2'])}–{pct(s['hi2'])}); both halves {b['k']} of {b['n']}; {s['clusters']} clusters{wil}", ok,
        "census and IDTrack's answers as stored; own units, own record truth from the makers' files (0 units differ from the stored truth), sequence truth as stored, own walk of the core's gene events (0 answers differ), own strata, classes, fold and halves; bootstrap over clusters, 2,000 draws, seeds 11 and 12", "code/connected_recompute.py")
    return s
conn("connected.ncbi_another_gene_human_share", H, "ncbi_gene", "current|record", "idtrack_inferred", "other_gene")
conn("connected.ncbi_another_gene_mouse_share", M, "ncbi_gene", "current|record", "idtrack_inferred", "other_gene")
for key, J in (("connected.ncbi_decided_human", H), ("connected.ncbi_decided_mouse", M)):
    n = J["ncbi_gene|current|record|sealed|release_walk|right"]["n"]
    add(key, str(n), str(n) == stated[key][0].replace(",", ""), "sealed living NCBI gene ids of the main stratum whose truth (NCBI's gene2ensembl) names a gene", "code/connected_recompute.py")
for key, J in (("connected.table_identical_human_ids", H), ("connected.table_identical_mouse_ids", M)):
    n, t = J["controls|sealed|identical"], J["controls|sealed|total"]
    add(key, f"{n:,} of {t:,}", f"{n:,}" == stated[key][0], "BioMart's five tables of release 116 against IDTrack's stored control answers (best genes, inferred), own fold on the identifier without its version", "code/connected_recompute.py")
conn("connected.uniprot_unreviewed_right_share", H, "uniprot_unreviewed", "primary|record", "idtrack_inferred", "right")
conn("table1.ncbi.idtrack_inferred_share", H, "ncbi_gene", "main", "idtrack_inferred", "right")
conn("table1.ncbi.release_walk_share", H, "ncbi_gene", "main", "release_walk", "right")
conn("table1.ncbi.today_table_share", H, "ncbi_gene", "main", "today_table", "right")
conn("table1.protein.idtrack_inferred_share", H, "uniprot_unreviewed", "main", "idtrack_inferred", "right")
conn("table1.protein.release_walk_share", H, "uniprot_unreviewed", "main", "release_walk", "right")
for key, fam, b in (("table1.ncbi.margin", "ncbi_gene", "release_walk"), ("table1.ncbi.today_margin", "ncbi_gene", "today_table"), ("table1.protein.margin", "uniprot_unreviewed", "release_walk")):
    raw = stated[key][1]; p = H[f"{fam}|main|sealed|paired|idtrack_inferred-{b}"]
    ok = close(p["diff"], raw[0], 5e-7) and p["n"] == raw[3] and close(p["lo"], raw[1], 0.006) and close(p["hi"], raw[2], 0.006)
    add(key, f"{pct(p['diff'])} ({pct(p['lo'])}–{pct(p['hi'])}; second seed {pct(p['lo2'])}–{pct(p['hi2'])}); {p['n']} units; only IDTrack right on {p['only_a']}, only the other route on {p['only_b']}; raw {p['diff']:.8f}", ok,
        "difference of the right shares on the same units whose truth is a gene; bootstrap over clusters, seeds 11 and 12", "code/connected_recompute.py")
rows.sort()
with open(O + "/recomputed_part.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["key", "stated", "recomputed", "agrees", "how recomputed", "script"])
    w.writerows(rows)
print(len(rows), "keys;", sum(r[3] == "yes" for r in rows), "agree")
for r in rows: print(r[0], "|", r[1], "|", r[2][:150], "|", r[3])
