"""Experiment `crossmodal`, task `pqtl`: a workbook's sheet read with the standard library, and the cis and trans call
of a route's genes."""
import zipfile

from idtrack_reproducibility.experiments.crossmodal.pqtl import calls as CA
from idtrack_reproducibility.experiments.crossmodal.pqtl import xlsx

WB = """<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
 xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>
<sheet name="ST4" sheetId="1" r:id="rId1"/></sheets></workbook>"""
RELS = """<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Target="worksheets/sheet1.xml" Type="x"/></Relationships>"""
SS = """<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><si><t>Locus ID</t></si>
<si><t>1_01</t></si></sst>"""
SHEET = """<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>
<row r="1"><c r="A1" t="s"><v>0</v></c><c r="C1" t="inlineStr"><is><t>Pos</t></is></c></row>
<row r="2"><c r="A2" t="s"><v>1</v></c><c r="C2"><v>950243</v></c></row></sheetData></worksheet>"""


def test_sheet_rows(tmp_path):
    p = tmp_path / "w.xlsx"
    with zipfile.ZipFile(p, "w") as z:
        z.writestr("xl/workbook.xml", WB)
        z.writestr("xl/_rels/workbook.xml.rels", RELS)
        z.writestr("xl/sharedStrings.xml", SS)
        z.writestr("xl/worksheets/sheet1.xml", SHEET)
    assert xlsx.sheet_rows(str(p), "ST4") == [["Locus ID", "", "Pos"], ["1_01", "", "950243"]]


def test_call():
    places = {"G1": ("1", 1_000_000), "G2": ("2", 5)}
    assert CA.call(frozenset(), "1", 10, places) == "no_gene"
    assert CA.call(frozenset({"G9"}), "1", 10, places) == "no_place"
    assert CA.call(frozenset({"G1"}), "1", 1_900_000, places) == "cis"
    assert CA.call(frozenset({"G1"}), "1", 2_100_000, places) == "trans"
    assert CA.call(frozenset({"G2"}), "1", 5, places) == "trans"
