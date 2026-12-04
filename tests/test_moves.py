"""The classes of moved answers, read from the later answer alone."""
from idtrack_reproducibility import moves as M


def test_a_moved_line_is_classed_by_what_decided_the_later_answer():
    assert M.class_of({"answer_class": "content/single/same/no_fork"}, "converted", False) == M.CLASSES["content"]
    assert M.class_of({"answer_class": "tie/single/chain/fork"}, "tie", False) == M.CLASSES["tie"]
    assert M.class_of({}, "unresolved", False) == "no answer (unresolved)"
    assert M.class_of({"answer_class": "record/single/same/no_fork"}, "tie", True).startswith("the same genes")


def test_the_move_of_an_outcome():
    assert M.move_of("wrong", "right") == "better" and M.move_of("right", "undetermined") == "worse"
    assert M.move_of("right", "right") == "same judgement"


def test_the_rule_that_moved_a_line():
    import json
    from types import SimpleNamespace

    from idtrack_reproducibility import moves_rules as R

    def res(notes=(), other=(), read_at=115):
        return SimpleNamespace(note_codes=lambda: tuple(notes), other_readings=tuple(other), read_at=read_at)

    def row(query, a="A", b="B", sa="converted", ma="exact", mb="exact"):
        return dict(query=json.dumps(query), got_a=a, got_b=b, status_a=sa, match_a=ma, match_b=mb)

    undated = {"id": "X", "from_release": None, "to_release": 115}
    assert R.classify(row({**undated, "from_release": 90}), res()) == "given_release"
    assert R.classify(row({**undated, "from_release": 90}, mb="embedded:exact"), res()) == "given_release_by_form"
    assert R.classify(row(undated, ma="copy:exact"), res()) == "batch_copy"
    assert R.classify(row(undated, b="A"), res(other=("o",))) == "other_readings_added"
    assert R.classify(row(undated, ma="synonym:exact"), res(read_at=98)) == "former_name"
    assert R.classify(row(undated, sa="not_found", mb="isoform:exact"), res()) == "read_by_form"
    assert R.classify(row(undated), res(notes=("id_kept_content_moved",))) == "kept_id_note"
    assert R.classify(row(undated), res()) == "other"


def test_a_match_read_by_form_is_read_by_its_words():
    """Fails if an isoform held as a record (`isoform`), an isoform read as its entry (`isoform_entry`) or an embedded
    identifier is not read as read by form, or another match is."""
    from idtrack_reproducibility import moves_rules as R

    for m in ("isoform:exact", "isoform_entry:exact", "embedded:exact", "punctuation:isoform_entry:exact"):
        assert R.by_form(m), m
    for m in ("exact", "synonym:exact", "copy:exact", "punctuation:synonym:case", "", None):
        assert not R.by_form(m), m
