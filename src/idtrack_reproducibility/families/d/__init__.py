"""Family D: real-world inputs (docs/families/d.md)."""

# The strata family D measures (`families/measured.py`): those its generators make. D2's synthetic lists of one
# release (`gen_d2`: ids by size and noise, display names, versioned ids), D3's marker lists (`gen_d3.SOURCES`, from
# the list's release and without one) and D4's mixed lists (`gen_d4`).
MEASURED = r"d2_synth_.+|d3_(panglaodb|cellmarker|msigdb)_(from|default)|d4_.+"
