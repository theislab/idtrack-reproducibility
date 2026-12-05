"""The inputs of the task `guides`, once, into `raw/guides/` (store.py).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.guides.fetch

The rule (docs/experiments/crossmodal.md, `guides`) rests on Europe PMC's article counts of the library families
(`EPMC`, stored); the libraries' files come from the plasmid repository's library pages (each page stored, the
library's file read from the address the page links), those fetched before by the trials taken in with their address,
time and sha256 (`IMPORTED`). The dependency map's guide table is the `connected` experiment's (read where it lies).
The target release's transcripts are the task `arrays`' (`raw/arrays/ensembl/release-<target>/`).
"""
import re

from idtrack_reproducibility.experiments.crossmodal import store as S
from idtrack_reproducibility.experiments.crossmodal.arrays import fetch as AF

TASK = "guides"
EPMC_ADDRESS = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EPMC = {"gecko": '"GeCKO" AND (screen OR library)', "brunello_brie": '("Brunello" OR "Brie library") AND CRISPR',
        "tko": '("TKOv3" OR "TKOv1" OR "Toronto KnockOut") AND CRISPR', "yusa": '"Yusa" AND CRISPR AND library',
        "avana": '"Avana" AND CRISPR', "sabatini_lander": '"Wang" AND "Sabatini" AND CRISPR AND library'}
ADDGENE = "https://www.addgene.org/pooled-library"
MEDIA = "https://media.addgene.org/cms/filer_public"
# library: (organism, page of the plasmid repository, the files it links, by the end of their names)
LIBRARIES = {
    "geckov2_human": ("homo_sapiens", "zhang-human-gecko-v2", ("human_geckov2_library_a_09mar2015.csv",
                                                               "human_geckov2_library_b_09mar2015.csv")),
    "brunello": ("homo_sapiens", "broadgpp-human-knockout-brunello", ("broadgpp-brunello-library-contents.txt",)),
    "geckov2_mouse": ("mus_musculus", "zhang-mouse-gecko-v2", ("mouse_geckov2_library_a_2.csv",
                                                               "mouse_geckov2_library_b_1.csv")),
    "brie": ("mus_musculus", "broadgpp-mouse-knockout-brie", ("broadgpp-brie-library-contents.txt",)),
}
AVANA = ("connected", "ccle/depmap_24q4/AvanaGuideMap.csv")  # the dependency map's guide table, another store's
F = "functional_cancer/fetched"
IMPORTED = [
    ("guides", "addgene/geckov2_human_page.html", f"{ADDGENE}/zhang-human-gecko-v2/",
     "7ae61297303f01d779524de97ce280fef12592fbba571596ef04377b419d5672", f"{F}/addgene_gecko_v2_page.html"),
    ("guides", "addgene/brunello_page.html", f"{ADDGENE}/broadgpp-human-knockout-brunello/",
     "8fef19246cb927d3921500791e5742c9d1b347f23f7826605dd3ca2fcbd5c928", f"{F}/addgene_brunello_page.html"),
    ("guides", "libraries/human_geckov2_library_a_09mar2015.csv",
     f"{MEDIA}/a4/b8/a4b8d181-c489-4dd7-823a-fe267fd7b277/human_geckov2_library_a_09mar2015.csv",
     "45137a796b89652db81fd5fd0ec7ea0fb0c46270b39a7066baf972f68f41bc39", f"{F}/human_geckov2_library_a_09mar2015.csv"),
    ("guides", "libraries/human_geckov2_library_b_09mar2015.csv",
     f"{MEDIA}/2d/8b/2d8baa42-f5c8-4b63-9c6c-bd98f333b29e/human_geckov2_library_b_09mar2015.csv",
     "1485d4e722f07a39eef1decb3d0798898af891eefc3e5ebe325e64c7c9654846", f"{F}/human_geckov2_library_b_09mar2015.csv"),
    ("guides", "libraries/broadgpp-brunello-library-contents.txt",
     f"{MEDIA}/8b/4c/8b4c89d9-eac1-44b2-bb2f-8fea95672705/broadgpp-brunello-library-contents.txt",
     "77001ee17860df41fb5f6df87081379cf5f92e51d88614b9fbe8ccca3367905c",
     f"{F}/broadgpp-brunello-library-contents.txt"),
]


PAGES = {"geckov2_human": "addgene/geckov2_human_page.html", "brunello": "addgene/brunello_page.html",
         "geckov2_mouse": "addgene/mouse_gecko_v2_page.html", "brie": "addgene/brie_page.html"}


def page_path(lib):
    return PAGES[lib]


def library_files(lib):
    """The stored paths of a library's files."""
    return [f"libraries/{name}" for name in LIBRARIES[lib][2]]


def main():
    for k, q in EPMC.items():
        S.fetch(TASK, EPMC_ADDRESS, f"epmc/{k}.json", params=dict(query=q, format="json", pageSize=1,
                                                                 resultType="lite"))
    AF.take_in(TASK, IMPORTED)
    for lib, (organism, page, names) in LIBRARIES.items():
        p = S.stored(TASK, page_path(lib)) or S.fetch(TASK, f"{ADDGENE}/{page}/", page_path(lib))
        links = set(re.findall(r"https://media\.addgene\.org/[^\"' ]+", open(p, errors="replace").read()))
        for name in names:
            url = next((u for u in sorted(links) if u.endswith("/" + name)), None)
            if url is None:
                raise SystemExit(f"{lib}: the page links no file {name}")
            S.fetch(TASK, url, f"libraries/{name}")
        print(lib, organism, names)


if __name__ == "__main__":
    main()
