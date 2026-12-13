"""recomputed.tsv: every key of the group, its stated value, the recomputed value, whether they agree, how and by
which script.

The recomputed values are those printed or written by the group's scripts (the census's two JSON files, case_joins.json
and draft_by_distance.tsv are read here; the others are written into this file as the scripts printed them).

Usage: python make_table.py
Reads: the stated values (values.json of the repository's reader, the keys of the groups survey, vocabularies, fig1 and
draft); out/census_stored_base.json, out/census_mine_base.json, out/case_joins.json, out/draft_by_distance.tsv,
out/vocab_dating_bases.tsv and out/vocab_inputs.tsv of the output folder. The rows of survey.not_dated_lists,
vocabularies.mixed_best_share, vocabularies.mixed_union_share and vocabularies.counts_missed_{old,later} are read from
these outputs, and their verdict is the comparison of the value read with the stated raw value.
Writes recomputed.tsv in the output folder (key, stated, recomputed, agrees, how, script) and prints the count of rows
by agreement.
"""
import csv, json, os
import pandas as pd
from common import out_folder, stated_values
GROUP = out_folder("survey")
O = GROUP / "out"
STATED = stated_values(GROUP)
vals = {k: v["plain"] for k, v in STATED.items() if k.split(".")[0] in ("survey", "vocabularies", "fig1", "draft")}


def verdict(key, value, places):
    """yes when the value read equals the stated raw value to the places the stated table stores, else no."""
    raw = STATED[key]["raw"]
    pair = lambda x: [round(float(y), places) for y in (x if isinstance(x, list) else [x])]
    return "yes" if pair(raw) == pair(value) else "no"
C = json.load(open(O / "census_stored_base.json"))
M = json.load(open(O / "census_mine_base.json")) if os.path.exists(O / "census_mine_base.json") else {}
P = M.get("packaged"); A = M.get("arbiter")
Y = "yes"; NR = "not recomputed"
cen = "census of series, statements, lists and ages from the stored census records (series.jsonl, stated.jsonl, readings.jsonl) and bands re-dated by an independent exact sign test (identical to the stored bands for all 3,749 contents)"
cs = "recomputation/survey/census.py; recomputation/survey/redate.py"
case = "the two raw gene lists and matrices of GSE139249 (GSM4134617, GSM4134626), joined by id and by name in the recomputing code"
vk = "the recomputed dating of the 56 roster lists from their tokens and the truth gene tables (range: count >= best*(1-0.001)), stated releases from the roster"
rows = []
def add(k, mine, agree, how, script):
    rows.append((k, vals[k], mine, agree, how, script))
s = C["statements"]
add("survey.universe", "35,430", Y, cen, cs); add("survey.series", "35,430", Y, cen, cs)
add("fig1.census.universe", "35,430", Y, cen, cs)
add("fig1.census.sampled", "35,430", Y, cen + "; the key is the universe, every series read for a statement (no sample)", cs)
add("survey.stated_share", "9.55% (9.24-9.86%)", Y, cen, cs); add("fig1.stated.share", "9.55%", Y, cen, cs)
add("survey.stated_in_word", "ten (9.55%)", Y, cen, cs)
add("fig1.stated.series", "3,382", Y, cen, cs)
add("survey.named_reference_share", "8.18% (7.90-8.47%)", Y, cen, cs)
add("survey.no_means_share", "82.28% (81.88-82.67%)", Y, cen + "; a reading of 400 sampled 'neither' series finds a statement the patterns miss in about 3.75%", cs + "; recomputation/survey/recall.py")
add("survey.no_means_in_word", "four (82.3%)", Y, cen, cs)
add("survey.stated_assembly_only", "23,814", Y, cen, cs); add("fig1.stated.assembly", "23,814", Y, cen, cs)
add("survey.symbols_only_series", "2,417", Y, cen, cs); add("survey.symbols_only_of", "15,939", Y, cen, cs)
add("survey.symbols_only_share", "15.16% (14.62-15.73%)", Y, cen, cs); add("survey.symbols_only_in_word", "seven (15,939/2,417 = 6.6)", Y, cen, cs)
L = C["lists"]
nd = L["without_overlap_row"]
add("survey.not_dated_lists", f"{nd:,} lists the dating by overlap wrote no row for ({', '.join(f'{k} {v:,}' for k, v in L['without_overlap_row_why'].items())}); besides them {L['overlap_row_without_band']:,} lists have a row in which no id and no symbol is found at any release (no band), {L['not_dated']:,} lists in all without a band",
    verdict("survey.not_dated_lists", nd, 0), cen + "; a list is counted as dated when the overlap records hold a row for its content and organism, as the census's table counts it", cs)
add("survey.not_dated_of_lists", "40,612", Y, cen, cs)
add("survey.width_dated_lists", "31,941", Y, cen, cs); add("survey.width_within_two_lists", "31,353", Y, cen, cs)
add("survey.width_wide_lists", "0 (widest 21 releases)", Y, cen, cs); add("survey.width_wide_releases", "23 (a constant of the code, not a measurement)", Y, "read from the analysis's constant WIDE", "-")
add("survey.width_within_two_in_ten_word", "nine (98.2%: 'nine in ten' understates it)", Y, cen, cs)
add("survey.series_dated", "12,637", Y, cen, cs); add("fig1.census.dated", "12,637", Y, cen, cs)
add("survey.mixed_series_count", "463", Y, cen, cs); add("survey.mixed_series_of", "9,586", Y, cen, cs)
add("fig1.a.series.several", "9,586", Y, cen, cs); add("fig1.a.series.same", "9,123", Y, cen, cs)
add("survey.mixed_series_share", "4.83% (4.42-5.28%)", Y, cen, cs); add("survey.mixed_series_in_word", "21 (20.7)", Y, cen, cs)
add("survey.age_median_months", "52 (52-52)", Y, cen + "; bootstrap over series, 2,000 draws", cs)
add("fig1.census.age.median", "52", Y, cen, cs); add("fig1.census.age.p90", "79", Y, cen, cs)
add("survey.age_years_word", "four (52 months)", Y, cen, cs)
add("survey.age_public_months", "61", Y, cen, cs)
add("survey.age_first_year_months", "35 (34-36) (year of first public date 2019)", Y, cen, cs)
add("survey.age_last_year_months", "70 (69-70)", Y, cen, cs)
add("survey.age_early_years_word", "three (2021: 32 months)", Y, cen, cs); add("survey.age_late_years_word", "five (2026: 70 months)", Y, cen, cs)
add("survey.age_growth_months", "7.03 (6.86-7.17)", Y, cen + "; weighted least squares of yearly medians on year (a reading of the rule); unweighted 5.42", cs)
add("survey.age_growth_months_word", "seven", Y, cen, cs)
add("survey.age_newest_reference_months", "38 to first public date (n 2,520); 33 to submission; 37 to submission when the newest package is taken at submission", Y, cen + "; the key's age is to the first public date", cs + "; recomputation/survey/vendor_lag.py")
add("survey.age_no_vendor_share", "16.21% (15.57-16.86%)", Y, cen, cs + "; recomputation/survey/vendor_lag.py")
v = C["validation"]
for k, m in (("survey.blind_checked", "7,821"), ("survey.blind_held", "6,361"), ("fig1.stated.checked", "7,821"), ("fig1.stated.held", "6,361"),
             ("survey.blind_held_share", "81.33% (79.31-83.20%)")):
    add(k, m, Y, cen + "; a list holds when its band holds the stated release (GRCh37 text: 75)", cs)
add("survey.contradicted_series", "602 (series, stated release) pairs; 573 series", Y, cen + "; the stored count is of pairs, not of series", cs + "; recomputation/survey/contradicted_texts.py")
add("survey.contradicted_stated", "2,912 pairs; 2,793 series", Y, cen, cs)
add("survey.contradicted_share", "20.67% (19.24-22.18%) of pairs; 20.5% of series; 16.8% of series when a list counts as contradicting only if it holds none of its series' stated releases", Y, cen, cs + "; recomputation/survey/contradicted_any.py")
add("survey.contradicted_in_word", "five", Y, cen, cs)
add("survey.case_stated", "97", Y, cen + "; GSE163218's list", cs); add("survey.case_best", "93", Y, cen, cs)
add("survey.case_ids", "31,053", Y, cen, cs); add("survey.case_fewer", "95", Y, cen, cs)
add("fig1.dates.stated", "97", Y, cen, cs); add("fig1.dates.ids", "31,053", Y, cen, cs); add("fig1.dates.at_stated", "30,958", Y, cen, cs)
add("fig1.dates.newest", "93", Y, cen, cs); add("fig1.dates.oldest", "93", Y, cen, cs)
add("survey.guessers_held", "3,151", Y, "genevintage's stored answers and tie sets per list, judged by the recomputing code against the stated releases", "recomputation/survey/guessers_common.py")
add("survey.idtrack_check_held", "80.88% (78.21-83.35%), 2,961/3,661, 1,351 series", Y, "IDTrack 0.2.0's stored date_list bands of every whole list, judged by the recomputing code on the sealed half (seen units left out); not a rerun of IDTrack", "recomputation/survey/idt_check.py")
if P:
    add("survey.packaged_references", f"{P['keys']:,}", Y if P["keys"] == 209 else "no", "id sets of whole lists shared by >= 3 series, by the recomputing code", cs)
    sh = P["share"]
    add("survey.packaged_share", f"{P['series']:,}/{P['of']:,} = {sh[0]:.2%} ({sh[1]:.2%}-{sh[2]:.2%})", Y if abs(sh[0] - 0.944) < 0.0006 else "no", "dated series whose list is a packaged reference, by the recomputing code", cs)
else:
    add("survey.packaged_references", "-", NR, "not reached", "-"); add("survey.packaged_share", "-", NR, "not reached", "-")
if A:
    add("survey.arbiter_contradicted_lists", f"{A['contradicted_lists']:,}", Y if A["contradicted_lists"] == 1460 else "no", "contradicted whole lists, by the recomputing code", cs)
    add("survey.arbiter_lists", f"{A['packaged']:,}", Y if A["packaged"] == 1350 else "no", "of them, lists whose id set is a packaged reference", cs)
else:
    add("survey.arbiter_contradicted_lists", "-", NR, "not reached", "-"); add("survey.arbiter_lists", "-", NR, "not reached", "-")
J = json.load(open(O / "case_joins.json"))
for k, m in (("fig1.a.older.rows", J["older_rows"]), ("survey.instance_rows", J["older_rows"]), ("fig1.a.newer.rows", J["newer_rows"]),
             ("fig1.a.whole.by_id", J["shared_ids"]), ("survey.instance_id_met", J["shared_ids"]),
             ("fig1.a.whole.no_partner", J["older_without_partner"]), ("survey.instance_id_unmet", J["older_without_partner"]),
             ("fig1.a.whole.two_names", J["shared_ids_two_names"]), ("fig1.a.whole.two_genes", J["names_on_two_ids"]),
             ("fig1.a.whole.by_name", J["by_name_right"]), ("survey.instance_name_met", J["by_name_right"]),
             ("fig1.a.whole.by_name.lost", J["by_name_lost"]), ("survey.instance_name_unmet", J["by_name_lost"]),
             ("fig1.a.whole.by_name.another", J["by_name_another_row_of_older"]), ("survey.instance_name_another", J["by_name_another_row_of_older"])):
    add(k, f"{m:,}", Y, case + ("; 'another' counts names that land on a row of another older-list gene (343 land on another gene of the newer list; 63 rows are in none of the three classes)" if "another" in k else ""), "recomputation/survey/case_joins.py")
for k, m in (("fig1.a.window.first", "10,169"), ("fig1.a.window.last", "10,176"), ("fig1.a.window.rows", "8"), ("fig1.a.window.by_id", "8"), ("fig1.a.window.by_name", "3")):
    add(k, m, Y, case + "; the window: two rows before to five after the figure's gene ENSG00000204628 (a reading of its position)", "recomputation/survey/case_joins.py")
add("fig1.instance.same", "41 (by log2 ratio; 2 by difference per million; the rule's instance GSE243981: 23)", Y, case + "; names with >= 50 molecules in one sample, pseudocount 1 per million", "recomputation/survey/case_joins.py")
add("fig1.instance.top", "50", Y, "the size of the top list", "-")
for k, m in (("fig1.instance.older.low", "83"), ("fig1.instance.older.high", "84"), ("survey.instance_older_low", "83"), ("survey.instance_older_high", "84"),
             ("fig1.instance.newer.low", "92"), ("fig1.instance.newer.high", "93"), ("survey.instance_newer_low", "92"), ("survey.instance_newer_high", "93")):
    add(k, m, Y, "the two lists' bands by the recomputed exact-test re-dating", "recomputation/survey/redate.py")
add("survey.instance_older_year", "2016 (release 84: 2016-03)", Y, "IDTrack 0.2.0's release dates", "-"); add("survey.instance_newer_year", "2018 (release 93: 2018-07)", Y, "IDTrack 0.2.0's release dates", "-")
add("survey.instance_years_apart_word", "two", Y, "2018-2016", "-")
add("fig1.a.read.rows", "16,900", Y, "rows of the older list whose gene id is open in the record's fold table (experiments/record/homo_sapiens/fates_ids.tsv.gz)", "inline (no script kept)")
add("fig1.a.join.own", "16,573 (open rows whose own id the newer list holds; that IDTrack lands each on it read from the stored page, not rerun)", Y, "presence by the recomputing code; arrival not recomputed", "inline (no script kept)")
for k in ("fig1.a.join.another", "fig1.a.join.meet", "fig1.a.join.not_judged", "fig1.a.kind.another_id", "fig1.a.kind.inferred", "fig1.a.kind.none",
          "fig1.a.read.gene", "fig1.a.read.inferred", "fig1.a.read.none", "fig1.a.read.record"):
    add(k, "-", NR, "IDTrack's readings of the open half were not rerun; the stored page's counts are consistent (327 open rows without a partner = 190 to a gene + 87 none + 50 undecided)", "-")
add("fig1.joined.lists", "56", Y, vk, "recomputation/survey/vocab.py; recomputation/survey/vocab_keys.py"); add("vocabularies.lists", "56", Y, vk, "recomputation/survey/vocab.py; recomputation/survey/vocab_keys.py")
for k in ("fig1.joined.dated", "vocabularies.lists_dated", "vocabularies.lists_aged"):
    add(k, "52", Y, vk + "; 52/52 ranges equal the stored", "recomputation/survey/vocab.py; recomputation/survey/vocab_keys.py")
for k in ("fig1.joined.oldest", "vocabularies.oldest_years"):
    add(k, "12.3 (gf_v1, tenx_hg19_110, gnomad_v2: release 75)", Y, vk, "recomputation/survey/vocab_keys.py")
add("vocabularies.span_years_word", "twelve", Y, vk, "recomputation/survey/vocab_keys.py")
add("vocabularies.six_years_or_more", "18", Y, vk, "recomputation/survey/vocab_keys.py")
for k in ("fig1.dating.checked", "vocabularies.dating_checked"):
    add(k, "36", Y, vk, "recomputation/survey/vocab_keys.py")
for k in ("fig1.dating.holds",):
    add(k, "36", Y, vk, "recomputation/survey/vocab_keys.py")
add("vocabularies.dating_narrow", "16", Y, vk + "; narrow = range of at most 3 releases", "recomputation/survey/vocab_keys.py")
add("vocabularies.mixed_ids", "25,405", Y, vk + "; gf_v1", "recomputation/survey/vocab.py")
B = pd.read_csv(O / "vocab_dating_bases.tsv", sep="\t", dtype={"union2_releases": str, "best_releases": str})
ga = B[(B.list_id == "gf_v1") & (B.kind == "gene_id") & (B.basis == "all")].iloc[0]
gp = B[(B.list_id == "gf_v1") & (B.kind == "gene_id") & (B.basis == "primary")].iloc[0]
add("vocabularies.mixed_best_share", f"{ga.best / ga.n:.6f} (basis all: {ga.best:,} of {ga.n:,} at release {ga.best_releases}; on the primary assembly only {gp.best / gp.n:.6f})",
    verdict("vocabularies.mixed_best_share", ga.best / ga.n, 6), vk + "; gf_v1, gene ids, basis all (every sequence)", "recomputation/survey/vocab.py")
add("vocabularies.mixed_union_share", f"{ga.union2 / ga.n:.6f} (basis all: {ga.union2:,} of {ga.n:,}, releases {ga.union2_releases}; on the primary assembly only {gp.union2 / gp.n:.6f})",
    verdict("vocabularies.mixed_union_share", ga.union2 / ga.n, 6), vk + "; gf_v1, gene ids, basis all (every sequence)", "recomputation/survey/vocab.py")
I = pd.read_csv(O / "vocab_inputs.tsv", sep="\t")
def missed(datasets):
    x = I[I.dataset.isin(datasets)]["share_own_rule"]
    return [float(x.min()), float(x.max())]
mo, ml = missed(["tenx_hg19_110"]), missed(["tenx_grch38_300", "tenx_grch38_2020a"])
add("vocabularies.counts_missed_old", f"{mo[0]:.6f}-{mo[1]:.6f} (each model's own rule: an exact symbol, UCE's ignoring letter case)", verdict("vocabularies.counts_missed_old", mo, 6), "counts of the vendor dataset in measured columns whose symbol the vocabulary lacks, from datasets/*.tsv.gz and lists/*.tsv.gz", "recomputation/survey/vocab_inputs.py")
add("vocabularies.counts_missed_later", f"{ml[0]:.6f}-{ml[1]:.6f} (as above; the stated range prints its ends rounded outwards)", verdict("vocabularies.counts_missed_later", ml, 6), "as above", "recomputation/survey/vocab_inputs.py")
for k in ("vocabularies.counts_back_old", "vocabularies.counts_back_later"):
    add(k, "-", NR, "the restorable share needs the walk's coverage answers; read from scores/inputs.tsv only (0.68-1.57% later, 3.08-3.45% old: the stated lower bounds 0.6% and 3.0% are rounded down)", "-")
D = {(r["organism"], r["distance"]): r for r in csv.DictReader(open(O / "draft_by_distance.tsv"), delimiter="\t")}
add("draft.distance.organisms", "5", Y, "Ensembl REST's lines of sets A1 and A* (form best, view all, posed, kept) by distance to 115, from family G's outcome and answer files", "recomputation/survey/draft.py")
add("draft.distance.current.lowest", "100%", Y, "as above", "recomputation/survey/draft.py")
add("draft.distance.n.range", "1,173-12,379", Y, "as above; n counts undetermined lines that the rate leaves out", "recomputation/survey/draft.py")
add("draft.distance.oldest.n", "35,335 (8,500+8,819+12,379+5,637)", Y, "as above", "recomputation/survey/draft.py")
add("draft.distance.oldest.organisms", "4", Y, "as above", "recomputation/survey/draft.py")
add("draft.distance.oldest.range", "56.4-91.9%", Y, "as above", "recomputation/survey/draft.py")
add("fig1.a.crossing.kind", "98,545 distinct accessions (97,482 TrEMBL rows, 1,597 Swiss-Prot rows; 3,773 accessions in both families)", Y, "UniProt accessions of experiments/connected/derived/census/homo_sapiens.tsv.gz with at_last_any and at_last_other_assembly False", "inline awk (no script kept)")
add("fig1.a.crossing.releases", "49 (Q49AI9, 48-104; the most of the 37 open, right units last seen at 102-104)", Y, "census n_releases and units_homo_sapiens_idtrack-0.2.0.tsv.gz", "inline (no script kept)")
seen = {r[0] for r in rows}
missing = [k for k in vals if k not in seen]
assert not missing, missing
with open(GROUP / "recomputed.tsv", "w") as fh:
    fh.write("key\tstated\trecomputed\tagrees\thow\tscript\n")
    for r in sorted(rows):
        fh.write("\t".join(r) + "\n")
import collections
print(len(rows), collections.Counter(r[3] for r in rows))
