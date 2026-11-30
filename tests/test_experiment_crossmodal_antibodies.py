"""Task `antibodies` of the crossmodal experiment: the name a user looks up, the curated designations a name heads,
the workbook reader, NCBI's synonym route and the reader of a matrix stored by its leading bytes."""
import gzip
import zipfile

from idtrack_reproducibility.experiments.crossmodal.antibodies import check as K
from idtrack_reproducibility.experiments.crossmodal.antibodies import routes as R
from idtrack_reproducibility.experiments.crossmodal.antibodies import units as U


def test_lookup_names_removes_a_second_clone_suffix_only():
    feats = ["CD4-1", "CD4-2", "Notch-1", "Notch-2", "CD8"]
    spec = {"CD4-1": "CD4", "CD4-2": "CD4", "Notch-1": "Notch 1", "Notch-2": "Notch 3", "CD8": "CD8"}
    q = U.lookup_names(feats, spec)
    assert q["CD4-1"] == "CD4" and q["CD4-2"] == "CD4"
    assert q["Notch-1"] == "Notch-1" and q["CD8"] == "CD8"


def test_heads():
    keys = {"CD16A", "CD16B", "CD4", "CD158B1", "CD158B2"}
    assert U.heads("CD4", keys) == ["CD4"]
    assert sorted(U.heads("CD16", keys)) == ["CD16A", "CD16B"]
    assert sorted(U.heads("CD158b", keys)) == ["CD158B1", "CD158B2"]
    assert U.heads("CD3", keys) == []


def test_first_sheet(tmp_path):
    p = tmp_path / "w.xlsx"
    m = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
    r = 'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"'
    with zipfile.ZipFile(p, "w") as z:
        z.writestr("xl/workbook.xml", f'<workbook {m} {r}><sheets><sheet name="a" sheetId="1" r:id="rId9"/></sheets></workbook>')
        z.writestr("xl/_rels/workbook.xml.rels", '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   '<Relationship Id="rId9" Target="worksheets/sheet3.xml"/></Relationships>')
        z.writestr("xl/sharedStrings.xml", f'<sst {m}><si><t>#protein</t></si><si><t>Ensembl Gene Id</t></si><si><t>CD4</t></si></sst>')
        z.writestr("xl/worksheets/sheet3.xml", f'<worksheet {m}><sheetData><row r="1"><c r="A1" t="s"><v>0</v></c>'
                   '<c r="B1" t="s"><v>1</v></c></row><row r="2"><c r="A2" t="s"><v>2</v></c><c r="B2"><v>7</v></c>'
                   '</row></sheetData></worksheet>')
    df = U.first_sheet(str(p))
    assert list(df.columns) == ["#protein", "Ensembl Gene Id"] and df.iloc[0].tolist() == ["CD4", "7"]


def test_ncbi_synonym_takes_one_gene_only():
    class N:
        by_symbol = {"A": {"1"}, "B": {"2", "3"}}
        by_synonym = {"S": {"4"}, "T": {"5", "6"}}
        g2e = {"1": frozenset({"E1"}), "4": frozenset({"E4"})}
    assert R.ncbi_synonym(N, "A") == {"E1"}
    assert R.ncbi_synonym(N, "B") == frozenset()
    assert R.ncbi_synonym(N, "S") == {"E4"}
    assert R.ncbi_synonym(N, "T") == frozenset()


def test_read_partial_mtx_drops_the_cut_cell(tmp_path):
    text = "%%MatrixMarket matrix coordinate integer general\n%\n3 4 6\n1 1 5\n3 1 1\n2 2 7\n1 3 2\n2 3 2\n3 4 9\n"
    data = gzip.compress(text.encode())
    p = tmp_path / "m.mtx.gz.first"
    p.write_bytes(data[: len(data) - 3])  # the leading bytes only
    m = K.read_partial_mtx(str(p))
    assert m.shape[0] == 3 and m.shape[1] <= 3
    assert m[0, 0] == 5 and m[1, 1] == 7
