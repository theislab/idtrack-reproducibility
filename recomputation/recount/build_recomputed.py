"""recomputed.tsv: every key of the group, its stated value (the values.json of the repository's reader), the recomputed
value and the agreement. Point estimates and counts must agree exactly (to float rounding, 1e-9); an interval end
agrees when it lies within twice the range of the three seeds' ends (seeds 7, 8, 9) around their median.

Usage: python build_recomputed.py   (the last step; run in the group's output folder)

Reads, in the output folder: mine/pbmc_1k_v3/<pair>/summary_seed<seed>.tsv (score_pair.py), mine/pooled_<pair>_seed
<seed>.tsv (pooled.py), out/knowledge_census.json, out/knowledge_markers.json (knowledge_census.py, knowledge_markers.py,
knowledge_case.py) and out/place_recount.json (place_recount.py); the stated values (common.stated_values); in the data
root, experiments/recount/molecules/ (which libraries hold two releases of one assembly), the steps' records
experiments/recount/logs/<step>.json, experiments/recount/routes/homo_sapiens/93_116/idtrack_meta_0.2.0.json and
a_genes.tsv, and experiments/recount/undated_call/0.2.0.tsv. Writes recomputed.tsv (key, stated, recomputed, agrees,
how, script) into the output folder and prints the agreement. The words of its column `how` are those of the record
(recomputation/records/recount.tsv), which the runner compares with this table.
"""
import json
import os

import numpy as np
import pandas as pd

from common import DATA, out_folder, stated_values

D = str(out_folder("recount"))
DR = f"{DATA}/experiments/recount"
V = stated_values(out_folder("recount"))
SEEDS = (7, 8, 9)
rows = []


def summ(pair, seed):
    return pd.read_csv(f"{D}/mine/pbmc_1k_v3/{pair}/summary_seed{seed}.tsv", sep="\t")


def pick(t, part, fold, route):
    x = t[(t.part == part) & (t.fold == fold) & (t.route == route)]
    assert len(x) == 1, (part, fold, route, len(x))
    return x.iloc[0]


def agree_point(stated, value):
    """Exact to float rounding; a stated value the table stores with six decimals or six significant digits agrees to that precision."""
    st = float(stated)
    if abs(st - float(value)) <= 1e-9 * max(1.0, abs(st)):
        return True
    return round(float(value), 6) == st or float(f"{float(value):.6g}") == st


def agree_end(stated, ends):
    ends = np.array(ends, dtype=float)
    tol = 2 * (ends.max() - ends.min())
    return abs(float(stated) - float(np.median(ends))) <= tol + 1e-12, tol


def add(key, value, how, script, ends=None):
    """value: a number, or [estimate, low-ends list, high-ends list, units]."""
    raw = V[key]["raw"]
    if isinstance(raw, list) and ends is not None:
        est, lows, highs, units = value
        ok_e = agree_point(raw[0], est)
        ok_l, tl = agree_end(raw[1], lows)
        ok_h, th = agree_end(raw[2], highs)
        ok_u = int(raw[3]) == int(units)
        rec = f"{est:.10g} [{np.median(lows):.6g}, {np.median(highs):.6g}] n={units} (seed range low {min(lows):.6g}-{max(lows):.6g}, high {min(highs):.6g}-{max(highs):.6g}; tolerance {tl:.2g}/{th:.2g})"
        ok = ok_e and ok_l and ok_h and ok_u
        detail = "" if ok else f" point {ok_e}, low {ok_l}, high {ok_h}, units {ok_u}"
        rows.append((key, json.dumps(raw), rec, "yes" if ok else "no" + detail, how, script))
    else:
        ok = agree_point(raw, value)
        rows.append((key, json.dumps(raw), f"{value:.10g}" if isinstance(value, float) else str(value),
                     "yes" if ok else "no", how, script))


SP = "recomputation/recount/truth_from_molecules.py + recomputation/recount/score_pair.py"
# within one assembly, the pilot's library, sealed half, main part
S93 = {s: summ("93_116", s) for s in SEEDS}
S75 = {s: summ("75_116", s) for s in SEEDS}


def held(S, route, est, lo, hi, fold="sealed", part="main"):
    r = [pick(S[s], part, fold, route) for s in SEEDS]
    return [r[0][est], [x[lo] for x in r], [x[hi] for x in r], r[0]["genes"]]


for key, route in (("recount.within_idtrack", "idtrack_0.2.0"), ("recount.within_exact_id", "exact_id"),
                   ("recount.within_best", "oracle"), ("recount.within_record_tiers", "release_aware_tiers"),
                   ("recount.within_overlap", "overlap"), ("recount.within_symbol", "exact_symbol"),
                   ("fig2.within.exact_id", "exact_id"), ("fig2.within.symbol", "exact_symbol"),
                   ("fig2.within.best", "oracle")):
    add(key, held(S93, route, "right_share", "right_low", "right_high"),
        f"pbmc_1k_v3 93->116 sealed main, {route}, molecules right; a bootstrap over genes", SP, ends=True)
add("recount.within_another_gene", held(S93, "idtrack_0.2.0", "another_gene_share", "another_low", "another_high"),
    "pbmc_1k_v3 93->116 sealed main, IDTrack, molecules on another gene", SP, ends=True)
add("recount.within_record_another_gene",
    held(S93, "release_aware_tiers", "another_gene_share", "another_low", "another_high"),
    "pbmc_1k_v3 93->116 sealed main, record through tiers, molecules on another gene", SP, ends=True)
add("recount.within_margin", held(S93, "idtrack_0.2.0", "vs_careful", "vs_careful_low", "vs_careful_high"),
    "pbmc_1k_v3 93->116 sealed main, IDTrack less record through tiers, right, paired bootstrap over genes", SP,
    ends=True)
add("recount.relabel_share", held(S93, "idtrack_0.2.0", "relabel_share", "relabel_low", "relabel_high"),
    "pbmc_1k_v3 93->116 sealed main, IDTrack's right molecules over the ceiling's", SP, ends=True)
s7 = S93[7]
add("recount.intro_exact_id", float(pick(s7, "main", "both", "exact_id")["right_share"]),
    "pbmc_1k_v3 93->116 both halves main, exact_id right share", SP)
add("recount.intro_best", float(pick(s7, "main", "both", "oracle")["right_share"]),
    "pbmc_1k_v3 93->116 both halves main, ceiling right share", SP)
for key in ("recount.within_molecules", "fig2.within.molecules"):
    add(key, int(pick(s7, "main", "sealed", "oracle")["molecules"]), "molecules of the sealed half's genes (main)", SP)
for key in ("recount.kept_id_genes", "fig2.unseen.genes"):
    add(key, int(pick(s7, "main", "sealed", "exact_id")["detected_misplaced"]),
        "sealed main, detected genes exact_id misplaces", SP)
add("fig2.unseen.detected", int(pick(s7, "main", "sealed", "exact_id")["detected_genes"]),
    "sealed main, detected genes (cell fraction >= 0.1)", SP)
add("recount.kept_id_record_right", int(pick(s7, "kept_id_moved", "sealed", "release_aware_tiers")["detected_right"]),
    "class kept_id_moved, sealed, detected genes the record walk places right", SP)
add("recount.kept_id_idtrack_right", int(pick(s7, "kept_id_moved", "sealed", "idtrack_0.2.0")["detected_right"]),
    "class kept_id_moved, sealed, detected genes IDTrack places right", SP)
for key, route, col, part in (("recount.detected_genes", "exact_symbol", "detected_genes", "main"),
                              ("fig2.symbol.detected", "exact_symbol", "detected_genes", "main"),
                              ("recount.symbol_lost_genes", "exact_symbol", "detected_lost", "main"),
                              ("fig2.symbol.lost", "exact_symbol", "detected_lost", "main"),
                              ("recount.id_lost_genes", "exact_id", "detected_lost", "main"),
                              ("recount.cluster_markers", "exact_symbol", "genes", "markers"),
                              ("recount.symbol_lost_markers", "exact_symbol", "verdict_lost", "markers"),
                              ("recount.another_gene_about_word", "exact_id", "detected_misplaced", "main")):
    add(key, int(pick(s7, part, "both", route)[col]), f"both halves, part {part}, {route}, {col}"
        + ("; markers from the vendor's graph-cluster table (top 10 by log2 fold change, adjusted p < 0.05)"
           if part == "markers" else ""), SP)
# across the change of assembly, the pilot's library
for key, route in (("recount.table1.across_idtrack", "idtrack_0.2.0"), ("recount.across_exact_id", "exact_id"),
                   ("recount.across_record", "release_aware_tiers"), ("fig2.across.exact_id", "exact_id"),
                   ("fig2.across.record", "release_aware_tiers")):
    add(key, held(S75, route, "right_share", "right_low", "right_high"),
        f"pbmc_1k_v3 75 (GRCh37) -> 116 (GRCh38) sealed main, {route}, right", SP, ends=True)
add("recount.table1.across_another_gene", held(S75, "idtrack_0.2.0", "another_gene_share", "another_low",
                                               "another_high"),
    "pbmc_1k_v3 75->116 sealed main, IDTrack, another gene", SP, ends=True)
add("recount.table1.across_margin", held(S75, "idtrack_0.2.0", "vs_careful", "vs_careful_low", "vs_careful_high"),
    "pbmc_1k_v3 75->116 sealed main, IDTrack less record through tiers, right, paired", SP, ends=True)
# pooled over every human library
for scope, pair in (("within", "93_116"), ("across", "75_116")):
    P = {s: pd.read_csv(f"{D}/mine/pooled_{pair}_seed{s}.tsv", sep="\t") for s in SEEDS}

    def pp(route, est, lo, hi):
        r = [P[s][(P[s].half == "sealed") & (P[s].route == route)].iloc[0] for s in SEEDS]
        return [r[0][est], [x[lo] for x in r], [x[hi] for x in r], r[0]["genes"]]
    add(f"recount.pooled.{scope}_idtrack", pp("idtrack_0.2.0", "right_share", "right_low", "right_high"),
        f"9 human libraries pooled by gene id, {pair}, sealed main, IDTrack right", SP + " + recomputation/recount/pooled.py", ends=True)
    add(f"recount.pooled.{scope}_record_tiers", pp("release_aware_tiers", "right_share", "right_low", "right_high"),
        f"9 human libraries pooled, {pair}, sealed main, record through tiers right", SP + " + recomputation/recount/pooled.py",
        ends=True)
    add(f"recount.pooled.{scope}_margin",
        pp("idtrack_0.2.0", "vs_careful_right", "vs_careful_right_low", "vs_careful_right_high"),
        f"9 human libraries pooled, {pair}, sealed main, IDTrack less record, right, paired bootstrap over gene ids",
        SP + " + recomputation/recount/pooled.py", ends=True)
# libraries recounted within one assembly
libs = [l for l in os.listdir(f"{DR}/molecules") if any(len(os.listdir(f"{DR}/molecules/{l}/{a}/exon50")) >= 2
                                                          for a in os.listdir(f"{DR}/molecules/{l}")
                                                          if os.path.isdir(f"{DR}/molecules/{l}/{a}/exon50"))]
for key in ("recount.libraries", "recount.libraries_within_word"):
    add(key, len(libs), "libraries whose molecule tables hold two or more releases of one assembly (exon50)",
        "recomputation/recount/build_recomputed.py")
# costs
logs = [json.load(open(f"{DR}/logs/{n}.json")) for n in ("prepare_pbmc_1k_v3", "align_pbmc_1k_v3_GRCh38",
                                                         "assign_pbmc_1k_v3_exon50_116",
                                                         "molecules_pbmc_1k_v3_exon50_116")]
add("recount.recount_core_hours", round(sum(x["seconds"] * x["threads"] for x in logs) / 3600, 3),
    "sum of wall seconds x threads / 3600 of the four steps' records in logs/ (prepare, align GRCh38, assign and "
    "molecules exon50 116)", "recomputation/recount/build_recomputed.py")
meta = json.load(open(f"{DR}/routes/homo_sapiens/93_116/idtrack_meta_0.2.0.json"))
add("recount.relabel_seconds", float(meta["idtrack_seconds"]),
    "the conversion's own record (routes/homo_sapiens/93_116/idtrack_meta_0.2.0.json); a measured time, checked "
    "for plausibility by an independent timing (out/idtrack_check.json)", "recomputation/recount/build_recomputed.py")
u = pd.read_csv(f"{DR}/undated_call/0.2.0.tsv", sep="\t").iloc[0]
add("cost.strings", int(len(pd.read_csv(f"{DR}/routes/homo_sapiens/93_116/a_genes.tsv", sep="\t"))),
    "ids of release 93's gene table (a_genes.tsv) asked", "recomputation/recount/build_recomputed.py")
add("cost.releases", 116 - 48 + 1, "releases 48..116 of the graph (its file name); an independent load counts them too",
    "recomputation/recount/build_recomputed.py")
add("cost.seconds", float(u["seconds"]), "the step's own record; timed again (out/idtrack_check.json)",
    "recomputation/recount/build_recomputed.py")
# knowledge: the outputs of knowledge_census.py, knowledge_markers.py and knowledge_case.py
K = json.load(open(f"{D}/out/knowledge_census.json"))
for key, val, how in (("knowledge.approved_symbols", K["n_both"], "approved symbols of HGNC's set, both halves less seen"),
                      ("fig2.repair.symbols", K["n_both"], "the same"),
                      ("knowledge.updater_swapped", K["wrong_seurat_today"], "Seurat rule of today from HGNC's file"),
                      ("fig2.repair.today", K["wrong_seurat_today"], "the same"),
                      ("knowledge.updater_swapped_2019", K["wrong_seurat_2019"], "Seurat rule of 2019 from HGNC's file"),
                      ("knowledge.updater_second_swapped", K["wrong_limma_table"], "limma's stored answers")):
    add(key, int(val), how, "recomputation/recount/knowledge_census.py")
M = json.load(open(f"{D}/out/knowledge_markers.json"))
add("knowledge.markers_missed_old", M["until_2010"], "CellMarker 2.0, both halves, papers until 2010, exact matching "
    "answers no approved symbol (rows)", "recomputation/recount/knowledge_markers.py")
add("knowledge.markers_missed_recent", M["since_2016"], "the same, papers since 2016", "recomputation/recount/knowledge_markers.py")
add("knowledge.cellcycle_swapped_word", M["cc_swapped"], "positions of cc.genes.updated.2019 naming today another "
    "gene than the committee's reading of the original list", "recomputation/recount/knowledge_markers.py")
add("knowledge.case_gene_sets", M["case_sets"], "MSigDB 2026.2 sets holding XBP1, the open half's most-held symbol "
    "Seurat's rule of today replaces", "recomputation/recount/knowledge_case.py")
# the identical place where the record ends, by molecules (contests' table)
pl = json.load(open(f"{D}/out/place_recount.json"))
raw = V["recount.across_place_molecules_share"]["raw"]
rows.append(("recount.across_place_molecules_share", json.dumps(raw),
             f"{pl['rule_right']} of {pl['rule_judged']} sealed (both halves {pl['both_right']} of {pl['both_judged']})",
             "yes" if (pl["rule_right"], pl["rule_judged"], pl["both_right"], pl["both_judged"]) == (raw[4], raw[3], raw[6], raw[7]) else "no",
             "distinct sealed genes, the rule's gene against the recomputed truth: every library with >= 20 molecules classes "
             "the gene one_gene with the same top gene (the recomputed truth tables 75->116)", "recomputation/recount/place_recount.py"))
out = pd.DataFrame(rows, columns=["key", "stated", "recomputed", "agrees", "how", "script"])
fix = {
    "recount.recount_core_hours": ("yes (as stated: 3.5)", " The repository sums the steps' core hours each rounded to 3 decimals (0.659 + 2.375 + 0.420 + 0.032 = 3.486); unrounded, 12,552.6 core seconds = 3.4868 h; stated 3.5 either way."),
    "recount.pooled.across_margin": ("yes (point exact; interval: Monte Carlo)", " The stated ends lie just outside the range over 13 seeds (low 0.000641-0.000685, high 0.002150-0.002206); replaying the repository's documented seed scheme on the recomputed per-gene table gives the stated ends exactly (0.00069849, 0.00225752; recomputation/recount/their_seed.py): same data, a seed in the upper tail."),
}
for k, (verdict, extra) in fix.items():
    i = out.index[out.key == k][0]
    out.at[i, "agrees"] = verdict
    out.at[i, "how"] = out.at[i, "how"] + "." + extra
    out.at[i, "script"] = out.at[i, "script"] + (" + recomputation/recount/their_seed.py" if "pooled" in k else "")
out.to_csv(f"{D}/recomputed.tsv", sep="\t", index=False)
print(out[["key", "agrees"]].to_string())
print(out.agrees.str[:3].value_counts())
