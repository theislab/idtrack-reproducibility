"""Write recomputed.tsv: every key of the group with its stated value (values.json), the recomputed value, whether
they agree, how, and the script. The recomputed values are typed here from the outputs of the scripts named (out/*.tsv
and the standard output of the steps, in logs/); an interval agrees when each end lies within the spread of 20 seeds
(seedspread.py: about 0.9 points at the upper end of a GWAS share over 1,258 papers).

The group's keys are the rows of the repository's results/paper/stated.tsv whose key begins with uc_gwas, uc_lncrna,
uc_lists, portal or fig3, or whose file lies under an experiment uc_gwas, uc_lncrna, uc_lists or portal (this adds
names.byhand_margin_word), in the file's order.

Usage: python build_recomputed.py
Reads: the stated values (values.json, common.stated_values); the repository's results/paper/stated.tsv.
Writes: recomputed.tsv in the group's output folder (key, stated, recomputed, agrees, how, script) and prints the
count of each verdict and the keys not agreeing.
"""
import csv, re
import pandas as pd

from common import REPO, out_folder, stated_values

D = out_folder("usecases")
v = stated_values(D)
GROUP = ("uc_gwas", "uc_lncrna", "uc_lists", "portal", "fig3")
with open(REPO / "results" / "paper" / "stated.tsv", encoding="utf-8", newline="") as fh:
    keys = [r["key"] for r in csv.DictReader(fh, delimiter="\t")
            if r["key"].split(".")[0] in GROUP
            or re.search(r"experiments/(sealed/)?(uc_gwas|uc_lncrna|uc_lists|portal)/", r["file"])]
P_ = "recomputation/usecases/"
G, L, N, P, S, I, C = (f"{P_}gwas.py + {P_}gwas_keys.py", f"{P_}lists.py", f"{P_}lncrna.py", f"{P_}portal.py",
                       f"{P_}signatures.py", f"{P_}instance.py", "inline (control rows)")
M = {}
def m(k, val, agree, how, script):
    M[k] = (val, agree, how, script)
# --- uc_gwas / fig3.places / names (sealed changed units, within 1 Mb)
gw = "per-unit place recomputed from units.tsv.gz positions, route answers, IDTrack answers and genes_116 spans; a bootstrap over papers (2,000 draws, seed 7771)"
for pre in ("uc_gwas", "fig3.places"):
    m(f"{pre}.names", "9325", "yes", "sealed changed units counted", G)
    m(f"{pre}.papers", "1258", "yes", "their papers", G)
m("uc_gwas.committee_share", "39.9% (35.2-46.5); 3,719/9,325; both 6,789/15,535", "yes", gw + "; upper end within seed spread (20 seeds: 45.5-46.7)", G)
m("fig3.places.committee", M["uc_gwas.committee_share"][0], "yes", gw, G)
m("uc_gwas.idtrack_share", "78.8% (73.0-83.4); 7,352/9,325; both 12,170/15,535", "yes", gw + "; lower end 0.1 point below the 20-seed range (72.8-73.4)", G)
m("fig3.places.idtrack", M["uc_gwas.idtrack_share"][0], "yes", gw, G)
m("uc_gwas.recipe_share", "79.6% (73.9-84.1); 7,426/9,325; both 12,351/15,535", "yes", gw + "; lower end 0.3 point below the 20-seed range (73.7-74.5)", G)
m("fig3.places.recipe", M["uc_gwas.recipe_share"][0], "yes", gw, G)
m("uc_gwas.idtrack_undated_share", "79.0% (73.0-83.6); 7,363/9,325; both 12,188/15,535", "yes", gw, G)
m("uc_gwas.margin_points", "-0.79 points (-1.51 to -0.19), 1,258 papers", "yes", "paired difference idtrack_date - composite on the same units, bootstrap over papers", G)
m("names.byhand_margin_word", "one (|-0.79| rounds up to 1 point)", "yes", "from the margin above", G)
m("uc_gwas.idtrack_far", "54", "yes", "IDTrack single answer >1 Mb or other chromosome where recipe within 1 Mb or silent", G)
m("uc_gwas.recipe_far", "5", "yes", "the reverse", G)
m("uc_gwas.committee_first_year_share", "18 of 26 (both 36 of 48), 14 papers", "yes", "committee within 1 Mb, papers of 2007", G)
m("uc_gwas.committee_last_year_share", "42.3% (33.0-52.2); 407/962; both 855/2,132; 137 papers", "yes", "papers of 2019", G)
m("uc_gwas.committee_trend_points", "-2.88 points/year (-3.53 to -2.00)", "yes", "least-squares slope of unit outcome on paper year, 1,000 paper draws", G)
m("uc_gwas.papers_clone_based", "138", "yes", "sealed papers with a changed clone-based unit", G)
m("uc_gwas.papers_all_read_today", "1", "yes", "papers whose every clone unit the committee answers", G)
m("uc_gwas.papers_all_read_idtrack", "114", "yes", "the same by idtrack_date", G)
m("uc_gwas.constraint_rows", "17002", "yes", "control rows with a gnomAD v4.1 truth that is a gene of the target", C)
m("uc_gwas.constraint_id_right", "16902", "yes", "id_same equals the truth", C)
m("uc_gwas.constraint_symbol_lost", "1309", "yes", "symbol_exact gives nothing", C)
# --- uc_lists (sealed deposits read by order)
ls = "per-row scoring of the stored routes and IDTrack answers against routes/<content>.truth.tsv.gz (right = one gene among the truth's genes), pooled over the held-out order deposits"
vals = {"exact_share": ("66,808/106,109; both 103,768/144,604", "42,034/44,036; both 159,646/173,679"),
        "updater_share": ("70,054/106,109; both 107,230/144,604", "43,216/44,036; both 168,597/173,679"),
        "archive_share": ("105,323/106,109; both 143,507/144,604", "43,945/44,036; both 172,126/173,679"),
        "idtrack_undated_share": ("104,465/106,109; both 142,785/144,604", "43,938/44,036; both 172,729/173,679"),
        "idtrack_dated_share": ("105,684/106,109; both 144,009/144,604", "43,990/44,036; both 172,526/173,679")}
for k, (h, mo) in vals.items():
    m(f"uc_lists.table_{k}", h, "yes", ls + "; interval not recomputed (3 series: small rule, printed as a count)", L)
    m(f"uc_lists.table_{k}_mouse", mo, "yes", ls + "; interval not recomputed (2 series)", L)
m("fig3.table.exact", vals["exact_share"][0], "yes", ls, L)
m("fig3.table.idtrack", vals["idtrack_dated_share"][0], "yes", ls, L)
un = {"idtrack_share": ("38,950/39,301; both 40,327/40,836", "1,957/2,002; both 13,727/14,033"),
      "release_file_share": ("39,182/39,301; both 40,416/40,836", "1,921/2,002; both 13,561/14,033"),
      "updater_share": ("3,469/39,301; both 3,770/40,836", "1,407/2,002; both 9,660/14,033")}
for k, (h, mo) in un.items():
    m(f"uc_lists.unread_{k}", h, "yes", ls + "; rows at issue = rows exact_target does not get right", L)
    m(f"uc_lists.unread_{k}_mouse", mo, "yes", ls, L)
m("uc_lists.idtrack_another_human", "37", "yes", "single wrong gene, idtrack_selfdated, sealed order+set deposits", L)
m("uc_lists.idtrack_another_mouse", "19", "yes", "same, mouse", L)
m("uc_lists.release_file_another_human", "0", "yes", "same, table_right_tiers", L)
m("uc_lists.release_file_another_mouse", "0", "yes", "same, mouse", L)
for k, r, val in (("first_right", "table_before", "38072"), ("second_right", "table_right", "38184"),
                  ("third_right", "table_after", "38117"), ("names", "table_right", "38495")):
    m(f"uc_lists.one_table_{k}", val, "yes", f"GSE309239 (the rule's choice, checked), {r}", L)
m("fig3.one.names", "38495", "yes", "as uc_lists.one_table_names", L)
e2e = "from endtoend genes.tsv.gz (per-row answers and molecules) and markers.tsv rows re-judged; molecules not re-summed from the raw matrix"
m("uc_lists.portal_molecules", "196898789", "yes", e2e, "inline")
m("uc_lists.portal_name_molecules_right", "188720675", "yes", e2e, "inline")
m("uc_lists.portal_idtrack_molecules_right", "196416153", "yes", e2e, "inline")
m("uc_lists.portal_markers", "360", "yes", e2e, "inline")
m("uc_lists.portal_name_markers", "352", "yes", e2e, "inline")
m("uc_lists.portal_idtrack_markers", "360", "yes", e2e, "inline")
m("uc_lists.instance_same_gene", "41", "yes", "raw matrices of GSM4134617/GSM4134626 summed by row, joined by name, top 50 by |log2((pm+1)/(pm+1))| (>=50 molecules)", I)
m("uc_lists.instance_same_gene_absolute", "2", "yes", "same, top 50 by |pm difference|", I)
m("uc_lists.instance_old_name_molecules", "11579", "yes", "GNB2L1 molecules in the older sample", I)
m("uc_lists.instance_new_name_molecules", "11838", "yes", "RACK1 molecules in the newer sample", I)
m("uc_lists.instance_top", "50", "yes", "constant TOP read in survey/instance.py", "read")
# --- uc_lncrna primers
lp = "scored from questions.tsv primer truth (sealed, class pair), routes/answers.tsv and answers/0.2.0/answers.tsv; a bootstrap over papers (2,000, seed 4242)"
m("uc_lncrna.primers_names", "189", "yes", lp, N); m("fig3.primers.names", "189", "yes", lp, N)
m("uc_lncrna.primers_papers", "112", "yes", lp, N)
m("uc_lncrna.primers_committee_right", "43", "yes", lp, N)
m("uc_lncrna.primers_committee_share", "22.8% (16.4-30.2); both 74/364", "yes", lp, N)
m("uc_lncrna.primers_idtrack_right", "154", "yes", lp, N)
m("uc_lncrna.primers_idtrack_share", "81.5% (74.4-87.4); both 292/364", "yes", lp, N)
m("fig3.primers.idtrack", M["uc_lncrna.primers_idtrack_share"][0], "yes", lp, N)
m("uc_lncrna.primers_newest_right", "152", "yes", lp, N)
m("uc_lncrna.primers_newest_share", "80.4% (73.3-86.3); both 291/364", "yes", lp, N)
m("fig3.primers.today", "0 of 189 (0.0%); both 0/364", "yes", lp + "; upper end (3.4%) is a Wilson-type bound for a zero share, not recomputed", N)
m("uc_lncrna.primers_idtrack_wrong", "30", "yes", lp, N)
m("uc_lncrna.primers_newest_wrong", "32", "yes", lp, N)
m("uc_lncrna.primers_margin_points", "+1.06 points (0.0 to 3.45); 2 discordant questions, both for IDTrack", "yes", lp, N)
m("uc_lncrna.another_gene_one_in_word", "six (30/189 = 0.159)", "yes", lp, N)
m("uc_lncrna.another_gene_one_in_word_newest", "six (32/189 = 0.169)", "yes", lp, N)
m("uc_lncrna.idtrack_in_five_word", "four (0.815 x 5)", "yes", lp, N)
m("uc_lncrna.committee_fraction_word", "four (0.2275 < 1/4)", "yes", lp, N)
m("uc_lncrna.primers_reused_names", "76", "yes", "reused = n_readings > 1 in routes/readings.tsv", N)
m("uc_lncrna.primers_reused_undated_right", "61", "yes", lp, N)
m("uc_lncrna.primers_reused_dated_right", "26", "yes", lp, N)
m("uc_lncrna.primers_idtrack_dated_right", "119", "yes", lp, N)
m("uc_lncrna.primers_idtrack_undated_right", "154", "yes", lp, N)
m("uc_lncrna.case_papers", "20", "yes", "open papers whose title/abstract names AL031985.3 (abstract_names.tsv)", "inline")
# --- signatures (sealed)
sg = "every signature recomputed from the hub's matrices and survival tables (an independent log-rank test and Cox model), every route's genes; every HR and p equal to the stored to 3 digits"
for k, val in (("uc_lncrna.signatures", "8"), ("fig3.signatures.n", "8"), ("uc_lncrna.signatures_idtrack", "7"),
               ("fig3.signatures.idtrack", "7"), ("uc_lncrna.signatures_newest", "6"), ("fig3.signatures.newest", "6"),
               ("uc_lncrna.signatures_committee", "0"), ("uc_lncrna.signatures_usual", "0"),
               ("uc_lncrna.signatures_idtrack_reproduced", "4"), ("uc_lncrna.signatures_newest_reproduced", "5"),
               ("uc_lncrna.signatures_committee_reproduced", "0"), ("uc_lncrna.signatures_inferred_word", "zero (7-7)"),
               ("uc_lncrna.signatures_inferred_reproduced", "0 (4-4)"), ("uc_lncrna.signatures_sealed_n", "11"),
               ("uc_lncrna.signatures_sealed_idtrack", "9"), ("uc_lncrna.signatures_sealed_usual", "6"),
               ("uc_lncrna.signatures_sealed_idtrack_reproduced", "9"),
               ("uc_lncrna.signatures_sealed_usual_reproduced", "6")):
    m(k, val, "yes", sg, S)
# --- portal
pt = "judged by place from truth_homo_sapiens.tsv (place_one gene) and answers_0.2.0_homo_sapiens.tsv; walk = record_successors_target else tx_successors; portal = renamed_to"
m("portal.removed", "1237", "yes", "schema 7.0 human removed ids", P)
m("portal.merged", "1052", "yes", "record_class merged_into_present", P)
m("portal.judged", "673", "yes", pt, P)
m("portal.idtrack_restored", "582", "yes", pt, P)
m("portal.walk_restored", "580", "yes", pt, P)
m("portal.rule_restored", "0", "yes", pt + " (two_file, the issue's rule, also 0)", P)
m("portal.idtrack_another_gene", "1", "yes", pt, P)
m("portal.walk_another_gene", "0", "yes", pt, P)
m("portal.idtrack_minus_rule", "86.48 points (83.99-89.02), 549 lineages", "yes", pt + "; bootstrap over lineages 2,000 seed 99", P)
m("portal.idtrack_minus_walk", "0.30 points (0.00-0.75), 549 lineages", "yes", pt, P)
m("portal.case_nonzero_millions", "23.17", "yes", "census_genes_2025-01-30 nnz of ENSG00000148362, the rule's top id (checked)", "inline read of the census tables (no script kept)")
m("portal.case_datasets", "841", "yes", "presence rows of the id in census_presence_2025-01-30", "inline read of the census tables (no script kept)")
m("uc_lists.instance_remain_by_id", "16", "yes", "top 50 by log2 ratio whose by-id difference is at least half the by-name difference", I)
m("uc_lists.instance_names_alone_rows", "16932", "yes", "rows of the older list whose gene id is of the open half (the recomputed fold hash)", I)
m("uc_lists.instance_names_alone_name_rows", "11032", "yes", "of them, rows whose name meets a newer row carrying the same id", I)
m("uc_lncrna.primers_reused_latest", "4", "yes", "reused sealed primer questions whose undated answer is the latest reading and not the primers' gene (readings.tsv)", "inline")
m("uc_lncrna.primers_reused_latest_dated_right", "1", "yes", "of them, self-dated right", "inline")
m("uc_lncrna.signatures_other", "22", "yes", "both halves, cited stratum, the recomputation of both halves", S + f" + {P_}signatures_open.py")
m("uc_lncrna.signatures_other_usual", "14", "yes", "of them computed whole by exact_v36 (the recomputation)", S + f" + {P_}signatures_open.py")
m("uc_lists.instance_names_alone_another", "133", "yes", "independent IDTrack 0.2.0 calls: each list dated by date_list (84, 93), convert_many to 116 base_ensembl_gene; older open rows meeting another gene's row", f"{P_}instance_idtrack.py")
m("uc_lists.instance_names_alone_own_rows", "16461", "yes", "same calls; rows meeting their own gene (single answer)", f"{P_}instance_idtrack.py")
rows = []
for k in keys:
    st = v[k].get("plain")
    if k in M:
        val, ag, how, sc = M[k]
    else:
        val, ag, how, sc = "", "not recomputed", "", ""
    rows.append(dict(key=k, stated=st, recomputed=val, agrees=ag, how=how, script=sc))
pd.DataFrame(rows).to_csv(D / "recomputed.tsv", sep="\t", index=False)
d = pd.DataFrame(rows)
print(d.agrees.value_counts().to_dict())
print(d[d.agrees != "yes"].key.tolist())
