"""The case the paper opens on: one public series whose two samples were made with two references, and the two samples
it joins (docs/experiments/survey.md, "One series, two references"). It is a case, of the open half by its written rule
(docs/fold.md, "Which half each stated number reads", point 5): chosen by hand for the paper's opening, not by a rule
of the census. The survey's step `instance_opening` joins its two samples beside the instance the census's rule
chooses, and the paper's stored cases read the series from here (`paper/cases.py`, `FIG1`): its accessions are written
nowhere else."""

SERIES = "GSE139249"
"""The series the paper opens on."""
SAMPLES = ("GSM4134617", "GSM4134626")
"""Its two samples whose lists the paper's first figure joins (each sample's one gene list in the series' listing)."""
ORGANISM = "homo_sapiens"
"""The organism of the series' lists."""
