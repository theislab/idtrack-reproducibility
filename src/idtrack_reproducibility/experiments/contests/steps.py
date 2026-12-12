"""The steps of the contests experiment, its published tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). It fetches nothing: it reads IDTrack's graphs through the graph layer of the tree in the
`idtrack` environment, and the truths other experiments stored. Cores, memory and time limits: by the rule of
docs/reproduce.md ("The steps"), at least the measured peak plus a quarter and 2.5 times the longest complete run, at
least half an hour (`measured` names the run and its date).

The recount experiment's truth tables and retired units are read where they lie (`reads`), after the steps that
write them (`recount:truth_<library>`, one unit per library, and `recount:retired`)."""
from idtrack_reproducibility.experiments.recount import units as RC
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus", "macaca_fascicularis", "macaca_mulatta", "sus_scrofa")
REFERENCE = "{label}/reference/{organism}"
MOLECULES = "{experiments}/recount/truth"
EXPRESSION = "{experiments}/expression_twice/score/truth.tsv"
CONTESTS = ("first_exception", "content_against_retired_record", "first_holder", "content_as_separator",
            "nearest_place_as_separator", "content_and_place_differ", "keys_as_separator", "top_score",
            "identical_place", "content_where_record_silent", "record_one_successor", "second_origin_against_record",
            "place_and_keys_against_record", "scheme_rules")
RELATIONS = ("same", "chain", "none")
TABLES = ("right_copy_paired", "first_exception_detector", "first_exception_authorities", "record_one_successor",
          "first_speaks")
# The contest of keys against IDTrack's own links through a shared identifier, by sequence: its own table
# (`contest.keys_against_shared_identifiers`), of the run's label (`--released {label}`).
KEYS_SHARED = "{label}/outcomes/keys_against_shared_identifiers_by_sequence.tsv"
_OUTCOMES = tuple(f"{{label}}/outcomes/{c}_{r}.tsv" for c in CONTESTS + ("first_exception_fresh",)
                  for r in RELATIONS) + (KEYS_SHARED,)
_UNITS = tuple(f"{{label}}/units/{c}.tsv" for c in CONTESTS + ("first_exception_fresh",
                                                               "place_where_record_ends_by_molecules"))
_OWN_TABLES = ("place_where_record_ends_by_molecules", "keys_by_database", "key_continuity")
# The sealed twin `<name>_sealed.tsv` beside each file of outcomes, units and tables (`contest.write_twins`; the key
# continuity, read from the graph alone, has none).
_TWINS = ("{label}/sizes_sealed.tsv", "{label}/outcomes/*_sealed.tsv", "{label}/units/*_sealed.tsv",
          "{label}/tables/*_sealed.tsv")
JUDGED_BEFORE = "{experiments}/contests/git-8984615/truths.tsv"  # the run of 2026-12-01: its molecules' libraries
RETIRED = "{experiments}/recount/retired/{label}"  # the recount's retired units of the same run
SCHEME_UNITS = "{experiments}/uc_gwas/tables/units.tsv.gz"
COUNTS = ("speaks", "patterns", "sizes", "listed", "forks", "first_speaks", "record_one_successor")
_EVERY = tuple(x for o in ORGANISMS for x in ("--organism", o))

STEPS = [
    Step("reference", ".reference", "the four statements of every unit, from the graph's look-ups; the sizes per release",
         args=("--organism", "{organism}", "--graph", "{graph}", "--label", "{label}", "--molecules", MOLECULES,
               "--expression", EXPRESSION, "--idtrack-path", "{idtrack_path}"),
         writes=(REFERENCE + ".tsv.gz", REFERENCE + "_listed.tsv", REFERENCE + "_forks.tsv", REFERENCE + "_census.json"),
         after=("expression_twice:score", *RC.units_of("truth", experiment=True)), reads=("experiments/recount/truth",),
         organisms=ORGANISMS,
         package=True, env="idtrack", force="--force", cores=1, memory_gb=5, hours=2.5,
         measured="on graphs of format 7: human 1:03:15 and 3.4 GB at most, mouse 43:53 and 2.6 GB, rhesus 25:49 and "
                  "1.2 GB, pig 11:28 and 1.2 GB, cynomolgus 11:24 and 0.6 GB (measured 2026-12-02)"),
    Step("scheme_readings", ".scheme_readings", "the association catalogue's strings that read as one identifier their "
                                                "form embeds, by the schemes the graph measures, and the genes it names",
         args=("--organism", "homo_sapiens", "--graph", "{graph:homo_sapiens}", "--label", "{label}", "--units",
               SCHEME_UNITS, "--idtrack-path", "{idtrack_path}"),
         writes=("{label}/schemes/homo_sapiens.tsv", "{label}/schemes/homo_sapiens_sealed.tsv"),
         after=("uc_gwas:units",), package=True, env="idtrack",
         cores=1, memory_gb=3, hours=0.5,
         measured="14 seconds and 2.3 GB at most on human's graph of release 116 (measured 2026-12-05)"),
    Step("key_continuity", ".keys_continuity", "what a key is, from the graph alone: per database of keys, how its "
                                               "accessions pass between genes, and two properties of its rows",
         args=("--organism", "{organism}", "--graph", "{graph}", "--label", "{label}", "--idtrack-path",
               "{idtrack_path}"),
         writes=("{label}/keys/{organism}.tsv",), organisms=ORGANISMS, package=True, env="idtrack",
         cores=1, memory_gb=4.5, hours=0.5,
         measured="human 45 seconds and 3.3 GB at most (measured 2026-12-02)"),
    Step("counts", ".counts", "where each statement can speak, the sizes of the contests, the contested, the forks",
         args=("--label", "{label}") + _EVERY,
         writes=tuple(f"{{label}}/counts/{c}.tsv" for c in COUNTS), after=("reference",), package=True,
         cores=1, memory_gb=10, hours=0.5,
         measured="on graphs of format 7, 1:17 and 4.4 GB at most; a run limited to 5.6 GB ran out of memory (both "
                  "2026-12-02); a run of 10 s ended under a limit of 8 GB, measured 2026-12-07"),
    Step("contests", ".contest", "the contests on the open half, the sealed half and both of each truth, judged by the "
                                 "one bar",
         args=("--label", "{label}") + _EVERY + (
             "--sequence", "{experiments}/sequence/products/full", "--committees",
             "{experiments}/authority_record/tables", "--molecules", MOLECULES, "--expression", EXPRESSION,
             "--truth", "{truth}", "--judged-before", JUDGED_BEFORE, "--retired", RETIRED,
             "--schemes", SCHEME_UNITS, "--released", "{label}"),
         writes=("{label}/sizes.tsv", "{label}/matrix.tsv", "{label}/truths.tsv") + _OUTCOMES + _UNITS
         + tuple(f"{{label}}/listed/{c}.tsv" for c in CONTESTS)
         + tuple(f"{{label}}/tables/{t}.tsv" for t in TABLES + _OWN_TABLES) + _TWINS,
         after=("reference", "scheme_readings", "key_continuity", "sequence:evaluate", "sequence:answers",
                "authority_record:ensembl_ids", "expression_twice:score", "uc_gwas:units",
                *RC.units_of("truth", experiment=True),
                "recount:retired"),
         reads=("experiments/recount/truth", "experiments/recount/retired", "experiments/contests/git-8984615")
         + tuple(f"truth/{o}/{x}" for o in ORGANISMS for x in ("gtf", "exceptions"))
         + tuple(f"truth/{o}/{x}" for o in ORGANISMS for x in ("core_xref", "ncbi")),
         package=True, cores=1, memory_gb=16, hours=0.5,
         measured="on graphs of format 7, 5:05 and 10.2 GB at most; a run limited to 8 GB ran out of memory "
                  "(both 2026-12-02)"),
]

# The first exception's fresh test continued over the recount's further human libraries, judged once where its counts
# stop (contest.fresh_continued); its own folder, so that no pattern of the step `contests` holds its files.
FC = "{label}/fresh_continued"
STEPS += [
    Step("fresh_continued", ".contest", "the first exception's fresh test continued over the recount's further "
                                        "libraries, judged where its counts stop",
         args=("--label", "{label}", "--organism", "homo_sapiens", "--molecules", MOLECULES, "--judged-before",
               JUDGED_BEFORE, "--fresh-continued", "--judge"),
         writes=tuple(f"{FC}/{f}.tsv" for f in ("counts", "outcomes", "outcomes_sealed", "units", "units_sealed")),
         after=("reference", *RC.units_of("truth", experiment=True), "sequence:units"),
         reads=("experiments/recount/truth", "experiments/contests/git-8984615"), package=True, cores=1,
         memory_gb=10, hours=0.5,
         measured="a run of 14 s ended under a limit of 8 GB, measured 2026-12-07; it reads the molecules' tables of "
                  "five libraries again for each library it counts, as the step `contests` reads them once (10.2 GB "
                  "at most for every truth)"),
]

HELD_OUT = "danio_rerio"  # held out of development for every rule of place: judged once by its committee
_HO = f"{{label}}/held_out/{HELD_OUT}"
STEPS += [
    Step("reference_held_out", ".reference", "the four statements of every unit of the organism held out (zebrafish)",
         args=("--organism", HELD_OUT, "--graph", f"{{graph:{HELD_OUT}}}", "--label", "{label}", "--molecules",
               MOLECULES, "--expression", EXPRESSION, "--idtrack-path", "{idtrack_path}"),
         writes=tuple(f"{{label}}/reference/{HELD_OUT}{x}" for x in (".tsv.gz", "_listed.tsv", "_forks.tsv",
                                                                     "_census.json")),
         after=("expression_twice:score", *RC.units_of("truth", experiment=True)), reads=("experiments/recount/truth",),
         package=True, env="idtrack",
         force="--force", cores=1, memory_gb=2.5, hours=0.9,
         measured="on the graph of format 7, 21:16 and 1.7 GB at most (measured 2026-12-02); the longest complete "
                  "run 20:27 minutes, measured 2026-12-07"),
    Step("held_out", ".contest", "the rules of place on the organism held out, judged once by its committee against "
                                 "the line written beforehand; every half held out",
         args=("--label", "{label}", "--organism", HELD_OUT, "--committees", "{experiments}/authority_record/tables",
               "--held-out"),
         writes=(f"{_HO}/units.tsv", f"{_HO}/truths.tsv", f"{_HO}/line_sealed.tsv")
         + tuple(f"{_HO}/outcomes/{c}_{r}.tsv" for c in CONTESTS for r in RELATIONS)
         + tuple(f"{_HO}/{k}/*_sealed.tsv" for k in ("outcomes", "units", "listed")),
         after=("reference_held_out", "authority_record:held_out"), package=True, cores=1, memory_gb=2.5, hours=0.5,
         measured="27 seconds (measured 2026-12-02); exact peak 1.79 GB, the largest resident set of one process, in "
                  "a run of 35 s, measured 2026-12-07"),
]

PUBLISH = (["{label}/sizes.tsv", "{label}/matrix.tsv", "{label}/truths.tsv"] + list(_OUTCOMES) + list(_UNITS)
           + [f"{{label}}/listed/{c}.tsv" for c in CONTESTS] + [f"{{label}}/tables/{t}.tsv" for t in TABLES + _OWN_TABLES]
           + [f"{{label}}/counts/{c}.tsv" for c in COUNTS]
           + [f"{FC}/{f}.tsv" for f in ("counts", "outcomes", "units")]
           + [f"{_HO}/units.tsv"] + [f"{_HO}/outcomes/{c}_{r}.tsv" for c in CONTESTS for r in RELATIONS])

# The published files that measure the data over both halves with the package as the instrument (no truth judges
# IDTrack in them; docs/fold.md, "Which half each stated number reads", point 4): every count of the step `counts`,
# read from the reference's look-ups in IDTrack's graph; what a key is, from the graph alone; and the units of each
# rule on the organism held out, written before any is judged.
INSTRUMENT = tuple(f"{{label}}/counts/{c}.tsv" for c in COUNTS) + ("{label}/tables/key_continuity.tsv",
                                                                   f"{_HO}/units.tsv")

# IDTrack's outcomes on the sealed half and both (and on every half of the organism held out, on which nothing was
# developed), written by the steps and read by no published table until the fold is opened (`idtrack-repro
# experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "{label}/schemes/homo_sapiens_sealed.tsv": "the scheme rules' readings of the units the association experiment "
                                               "holds out",
    "{label}/sizes_sealed.tsv": "each statement against sequence per pattern, on the sealed half and both",
    "{label}/outcomes/*_sealed.tsv": "every contest's cells and its bar on the sealed half and both",
    "{label}/units/*_sealed.tsv": "every judged unit of the sealed half, with its truth",
    "{label}/tables/*_sealed.tsv": "the tables beside the outcomes, on the sealed half and both",
    f"{FC}/outcomes_sealed.tsv": "the fresh test continued: its cells on the sealed half and both",
    f"{FC}/units_sealed.tsv": "the fresh test continued: every judged unit of the sealed half, with its truth",
    f"{_HO}/outcomes/*_sealed.tsv": "the organism held out: every contest's cells on each half",
    f"{_HO}/units/*_sealed.tsv": "the organism held out: every judged unit, with its truth",
    f"{_HO}/listed/*_sealed.tsv": "the organism held out: the listed units",
    f"{_HO}/line_sealed.tsv": "the organism held out: each rule of place and keys against the line written first",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("{label}/schemes/homo_sapiens_sealed.tsv", f"{_HO}/units/*_sealed.tsv", f"{_HO}/listed/*_sealed.tsv")

ENVIRONMENTS = {}

HELPERS = {}

# Nothing is fetched: no store.
SOURCES = []

# The reference's tables and the contests' (measured on the first complete run).
DISK_GB = 0.2
