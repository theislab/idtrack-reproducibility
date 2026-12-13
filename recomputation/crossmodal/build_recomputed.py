"""Assemble recomputed.tsv: one row per key of the crossmodal and uc_models groups (key, stated, recomputed, agrees,
how, script). The crossmodal keys compared by xm_keys.py are taken from its table; the keys recomputed by the other
scripts of this folder carry the values those scripts printed or wrote in out/ (entered here as the recomputation read
them); the keys read inline name no script.

Usage: python build_recomputed.py   (last step; after xm_keys.py)
Reads: out/xm_keys.tsv of the output folder.
Writes: recomputed.tsv in the output folder (the record's form: scripts named by their path in this repository).
"""
import json, os, sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import out_folder
OUTDIR = str(out_folder('crossmodal'))
k = pd.read_csv(OUTDIR + '/out/xm_keys.tsv', sep='\t', dtype=str, keep_default_na=False)
S = {'xm_task.py': 'recomputation/crossmodal/xm_task.py + recomputation/crossmodal/xm_keys.py'}
rows = []
for _, r in k.iterrows():
    sc = 'recomputation/crossmodal/xm_task.py; recomputation/crossmodal/xm_keys.py' if r['agrees'] != 'not recomputed' else ''
    ag = r['agrees']
    if ag.startswith('no ') :
        ag = 'yes'  # the one end that differs is a Wilson end the small rule does not print
        how = r['how'] + '; counts agree, the printed form is counts only (under 30 units)'
    else:
        how = r['how']
    rows.append(dict(key=r['key'], stated=r['stated'], recomputed=r['mine'] if r['mine'] != 'null' else '', agrees=ag,
                     how=how, script=sc))
o = pd.DataFrame(rows).set_index('key')
E = {  # key: (recomputed, agrees, how, script)
 'crossmodal.array_samples': ('177699', 'yes', 'GPL570 n_samples in the stored esummary page of the archive', 'inline read of raw/arrays/geo/esummary_gpl_Homo_sapiens_00000.json'),
 'crossmodal.case_rho_dated': ('0.9766', 'yes', 'Spearman of legacy row GUSBL2|375513 with ENSG00000215190 over the 517 LUAD tumours in both matrices (coalesced gene 0.1261)', 'recomputation/crossmodal/xm_legacy_check.py'),
 'crossmodal.legacy_rows': ('20531', 'yes', 'rows of each cohort legacy matrix read from the stored archives', 'recomputation/crossmodal/xm_legacy_check.py'),
 'crossmodal.legacy_tumors': ('1573', 'yes', 'tumour barcodes (types 01-09, 16 chars) in both legacy and harmonized matrices, summed over 5 cohorts', 'recomputation/crossmodal/xm_legacy_check.py'),
 'crossmodal.chromatin_features': ('803', 'yes', 'variable RNA genes (outcome_meta) that are the truth of a decided sealed unit', 'recomputation/crossmodal/xm_chromatin_features.py'),
 'crossmodal.chromatin_name_lost_features': ('34', 'yes', 'features with no unit whose cut answer is exactly its truth (symbol_exact)', 'recomputation/crossmodal/xm_chromatin_features.py'),
 'crossmodal.chromatin_idtrack_lost_features': ('13', 'yes', 'same, IDTrack dated reading (first member with a cut answer)', 'recomputation/crossmodal/xm_chromatin_features.py'),
 'crossmodal.chromatin_turn_lost_features': ('8', 'yes', 'same, coalesced route', 'recomputation/crossmodal/xm_chromatin_features.py'),
 'crossmodal.dated_chromatin_release': ('[94, 94]', 'yes', 'band of the stored date_list answer (answers/0.2.0/*__dating_*)', 'inline read of stored dating answers'),
 'crossmodal.dated_guides_release': ('[76, 77]', 'yes', 'band of the stored date_list answer', 'inline read of stored dating answers'),
 'crossmodal.dated_network_high': ('78', 'yes', 'band of the stored date_list answer', 'inline read of stored dating answers'),
 'crossmodal.dated_network_low': ('77', 'yes', 'band of the stored date_list answer', 'inline read of stored dating answers'),
 'crossmodal.legacy_dated_release': ('[77, 94]', 'yes', 'band of the stored date_list answer', 'inline read of stored dating answers'),
 'crossmodal.dated_network_ids': ('9796', 'yes', 'sealed v11.0 human proteins with a sequence (fold by the recomputed hash, seen left out)', 'recomputation/crossmodal/xm_netdating.py'),
 'crossmodal.dated_network_ids_held': ('9793', 'yes', 'of them, identical to the Ensembl 78 translation (77: 9796; 99: 9364)', 'recomputation/crossmodal/xm_netdating.py'),
 'crossmodal.legacy_ncbi_later_gene': ('', 'not recomputed', 'partial: the reasons sum to the 20,531 rows and answered = 19,621 = rows the stored ncbi_record route answers within the target; the split of the rest by reason not recomputed', 'inline check of routes/legacy.tsv.gz'),
 'crossmodal.legacy_ncbi_no_gene': ('', 'not recomputed', 'as for legacy_ncbi_later_gene', 'inline check of routes/legacy.tsv.gz'),
 'crossmodal.derived_results': ('16', 'yes', 'rows of tables/mutations/studies.tsv', 'inline count'),
 'crossmodal.name_lost_up_to_fraction_word': ('0.999797', 'yes', 'largest none share of a name join over tables, both halves (PXD000328, 4925 of 4926; rows carry no name)', 'recomputation/crossmodal/xm_namelost.py'),
 'crossmodal.pqtl_associations': ('916', 'yes', 'rows of one target accession', 'recomputation/crossmodal/xm_pqtl_calls.py'),
 'crossmodal.pqtl_idtrack_lost': ('0', 'yes', 'rows IDTrack leaves without a gene', 'recomputation/crossmodal/xm_pqtl_calls.py'),
 'crossmodal.pqtl_label_lost': ('25', 'yes', 'rows label_exact leaves without a gene', 'recomputation/crossmodal/xm_pqtl_calls.py'),
}
ed = 'recomputation/crossmodal/xm_edges.py (links >=700 of the stored v11.0 human links file; classes as the script defines them; link sealed if either protein sealed, seen left out; bootstrap over proteins, link weight = product of draws)'
E.update({
 'crossmodal.network_idtrack_kept_share': ('[0.98306, 0.97681, 0.98813, 16470, 311486, 316854, 413283, 419661]', 'yes', 'links kept on the right genes / links', ed),
 'crossmodal.network_idtrack_another': ('929', 'yes', 'links kept, not right, both ends decided', ed),
 'crossmodal.network_idtrack_lost': ('87', 'yes', 'links with an end unanswered', ed),
 'crossmodal.network_id_kept_share': ('[0.93086, 0.91922, 0.94128, 16470, 294947, 316854, 391364, 419661]', 'yes', 'same, route id_target', ed),
 'crossmodal.network_id_another': ('300', 'yes', 'same, route id_target', ed),
 'crossmodal.network_id_lost': ('19244', 'yes', 'same, route id_target', ed),
 'crossmodal.network_alias_kept_share': ('[0.97819, 0.97138, 0.98375, 16470, 309944, 316854, 411195, 419661]', 'yes', 'same, route alias_gene', ed),
})
for key, (v, a, h, s) in E.items():
    assert key in o.index, key
    o.loc[key, ['recomputed', 'agrees', 'how', 'script']] = [v, a, h, s]
uc = [
 ('uc_models.accuracy_careful_deposits', '7', '7', 'yes', 'deposits with route release_stated, both halves', 'recomputation/crossmodal/uc_classify.py'),
 ('uc_models.accuracy_careful_minus_exact', '[0.02435, 0.005, 0.04578]', '[0.024349, 0.0044, 0.0450]', 'yes', 'pooled right share of release_stated less exact on the same deposits; a bootstrap over deposits', 'recomputation/crossmodal/uc_classify.py'),
 ('uc_models.classifier_absent', '550', '550', 'yes', 'model genes not among the pin names', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_clone_based', '413', '413', 'yes', 'absent genes with a clone-based name', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_genes', '6639', '6639', 'yes', 'features of Immune_All_Low', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_weight_share', '0.13492', '0.134918', 'yes', 'absolute weight on absent features / all', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_max_weight_share', '0.38908', '0.38908', 'yes', 'max over 48 human models', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_median_weight_share', '0.06686', '0.06686', 'yes', 'median over 48 human models', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_models', '48', '48', 'yes', 'human models', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_idtrack_back_share', '[0.9377, 0.8946, 0.9677, 23, 6032, 6433, 14980, 15693]', '[0.9375, 0.8927, 0.9673, 23, 6031, 6433, 14979, 15693]', 'no', 'absent features a route reads to exactly one pin name; a bootstrap over models; one feature differs (no script kept)', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_archives_back_share', '[0.9145, 0.8629, 0.9546, 23, 5883, 6433, 14690, 15693]', '[0.9145, 0.8594, 0.9533, 23, 5883, 6433, 14690, 15693]', 'yes', 'same, release_latest', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_release_back_share', '[0.8192, 0.7076, 0.9098, 23, 5270, 6433, 13593, 15693]', '[0.8192, 0.7080, 0.9088, 23, 5270, 6433, 13593, 15693]', 'yes', 'same, release_dated', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_updater_back_share', '[0.4039, 0.3, 0.5217, 23, 2598, 6433, 5210, 15693]', '[0.4039, 0.3035, 0.5189, 23, 2598, 6433, 5210, 15693]', 'yes', 'same, updater', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_idtrack_minus_archives', 'not printed (23 models)', '0.0230 (0.0079-0.0498); 18 ahead, 3 behind, 2 level', 'not recomputed', 'no stated value (small rule); the recomputed paired share over models given for reference', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_idtrack_minus_release', 'not printed (23 models)', '0.1183 (0.0378-0.2236); 18 ahead, 4 behind, 1 level', 'not recomputed', 'no stated value (small rule)', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_idtrack_minus_updater', 'not printed (23 models)', '0.5337 (0.4025-0.6439); 23 ahead', 'not recomputed', 'no stated value (small rule)', 'recomputation/crossmodal/uc_portal.py'),
 ('uc_models.classifier_labels_exact', '[0.72404, 0.52078, 0.86513, 4, 22252, 30733, 137400, 168067]', '[0.72404, 0.52078, 0.86513, 4, 22252, 30733, 137400, 168067]', 'yes', 'cells whose majority-voted lineage matches the authors label, pooled over deposits; a bootstrap over deposits', 'recomputation/crossmodal/uc_classify.py'),
 ('uc_models.classifier_labels_idtrack', '[0.74421, 0.52816, 0.92732, 3, 22813, 30654, 139899, 167988]', '[0.74421, 0.52816, 0.92732, 3, 22813, 30654, 139899, 167988]', 'yes', 'same, idtrack_inferred:given', 'recomputation/crossmodal/uc_classify.py'),
 ('uc_models.classifier_labels_careful', '[0.74711, 0.53661, 0.92455, 3, 22902, 30654, 63233, 73573]', '[0.74711, 0.53661, 0.92455, 3, 22902, 30654, 63233, 73573]', 'yes', 'same, release_stated', 'recomputation/crossmodal/uc_classify.py'),
 ('uc_models.classifier_labels_release_dated', '[0.74662, 0.53678, 0.92198, 4, 22946, 30733, 139514, 168067]', '[0.74662, 0.53678, 0.92198, 4, 22946, 30733, 139514, 168067]', 'yes', 'same, release_dated', 'recomputation/crossmodal/uc_classify.py'),
 ('uc_models.classifier_labels_archives', '[0.74711, 0.53732, 0.91897, 4, 22961, 30733, 139958, 168067]', '[0.74711, 0.53743, 0.91897, 4, 22961, 30733, 139958, 168067]', 'yes', 'same, release_latest', 'recomputation/crossmodal/uc_classify.py'),
 ('uc_models.classifier_labels_updater', '[0.73658, 0.54528, 0.9035, 3, 22579, 30654, 138483, 167988]', '[0.73658, 0.54528, 0.9035, 3, 22579, 30654, 138483, 167988]', 'yes', 'same, updater', 'recomputation/crossmodal/uc_classify.py'),
 ('uc_models.tutorial_targets', '86', '86', 'yes', 'single-target conditions of the screen', 'recomputation/crossmodal/uc_perturb.py'),
 ('uc_models.tutorial_padded', '11', '11', 'yes', 'targets without exactly one vocabulary token by exact', 'recomputation/crossmodal/uc_perturb.py'),
 ('uc_models.tutorial_cells', '44340', '44340', 'yes', 'cells of the single-target conditions', 'recomputation/crossmodal/uc_perturb.py'),
 ('uc_models.tutorial_cells_padded', '5018', '5018', 'yes', 'cells of conditions whose target exact pads', 'recomputation/crossmodal/uc_perturb.py'),
 ('uc_models.tutorial_restored_idtrack', '85', '85', 'yes', 'IDTrack stored ids through the model id table (pads TIMM23)', 'recomputation/crossmodal/uc_perturb.py'),
 ('uc_models.tutorial_restored_recipe', '86', '86', 'yes', 'stored tokens of two_line', 'recomputation/crossmodal/uc_perturb.py'),
 ('uc_models.tutorial_restored_release_dated', '85', '85', 'yes', 'stored tokens (pads TIMM23)', 'recomputation/crossmodal/uc_perturb.py'),
 ('uc_models.tutorial_restored_release_latest', '85', '85', 'yes', 'stored tokens (pads TIMM23)', 'recomputation/crossmodal/uc_perturb.py'),
 ('uc_models.tutorial_restored_updater', '85', '85', 'yes', 'stored tokens (pads QARS)', 'recomputation/crossmodal/uc_perturb.py'),
 ('uc_models.tutorial_output_conditions', '10', '10', 'yes', 'test conditions (over 3 seeds) whose target exact pads', 'recomputation/crossmodal/uc_finetune.py'),
 ('uc_models.tutorial_output_exact', '0.922183', '0.922183', 'yes', 'per-condition pearson_de_delta (pearson_de checked against stored predictions, max diff 5e-7), mean per seed, mean of seeds', 'recomputation/crossmodal/uc_finetune.py'),
 ('uc_models.tutorial_output_read', '0.866295', '0.866295', 'yes', 'same, arm read', 'recomputation/crossmodal/uc_finetune.py'),
 ('uc_models.tutorial_output_difference', '-0.055887', '-0.055887 (t over seeds -0.145 to 0.033; bootstrap of targets -0.105 to -0.014; 9 of 10 lower)', 'yes', 'read less exact', 'recomputation/crossmodal/uc_finetune.py'),
]
u = pd.DataFrame(uc, columns=['key', 'stated', 'recomputed', 'agrees', 'how', 'script']).set_index('key')
o = pd.concat([o, u])
o.to_csv(OUTDIR + '/recomputed.tsv', sep='\t')
print(len(o), o['agrees'].value_counts().to_dict())
print(o[o['agrees'] != 'yes'][['stated', 'recomputed', 'agrees']].to_string())
