"""The practice experiment's store and fetcher (docs/experiments/practice.md, "The store").

The store is the survey's (`survey.store.Store`: every file kept as fetched under its own name, a failed or partial
response under a name of its own, an index appended to and never rewritten), in the area `<experiments>/practice/raw/`
of the data root:

- `epmc/search/<name>.json`: the answers of Europe PMC's search (the frame's counts and pages);
- `epmc/fulltext/<PMCID>.xml`: an article's full text as Europe PMC serves it (JATS XML);
- `geo/<accession>/<file name>`: a GEO series' or sample's file (the inputs of a paper), laid out as the survey lays
  them out under its own area;
- `code/<host>/<path>`: a page or file of a paper's linked code.

The client is family G's (`families/g/client.py`), with the hosts of this module (`HOSTS`); the User-Agent is family
G's generic client name and no contact address is sent.
"""
import os
import urllib.parse

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.survey import store as SS
from idtrack_reproducibility.families.g import client as K

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"

# Europe PMC's REST service documents no rate for anonymous use in the pages read (docs/experiments/practice.md, "The
# store"): one request per second, as family G asks a host without a documented rate. NCBI's file server as the survey
# asks it. Code hosts: one request per second.
HOSTS = {
    "epmc": K.Host("epmc", 1.0, "Europe PMC REST: no rate documented; one per second"),
    "ncbi_ftp": SS.HOSTS["ncbi_ftp"],
    "code": K.Host("code", 1.0, "code hosts (GitHub, Zenodo): one per second"),
}
CODE_HOSTS = ("github.com", "raw.githubusercontent.com", "api.github.com", "zenodo.org", "gitlab.com")


def group_of(url):
    h = urllib.parse.urlparse(url).hostname or ""
    if (h == "www.ebi.ac.uk" and urllib.parse.urlparse(url).path.startswith("/europepmc/")) or h == "europepmc.org":
        return "epmc"
    if h == "ftp.ncbi.nlm.nih.gov":
        return "ncbi_ftp"
    if h in CODE_HOSTS:
        return "code"
    raise ValueError(f"{url}: a host the practice experiment does not ask (add it to HOSTS with its documented rate)")


def area():
    return os.path.join(CFG.get().experiments, "practice")


def raw_root():
    return os.path.join(area(), "raw")


def records_root():
    return os.path.join(area(), "records")


HERE = os.path.dirname(os.path.abspath(__file__))
# The readers' codings: tables read by hand from the stored texts, inputs of the steps kept in this package.
READINGS = os.path.join(HERE, "reader_r1.jsonl")  # the first reading of the frame's second version
READINGS_V1 = os.path.join(HERE, "reader_r1_frame_v1.jsonl")  # the articles read under the frame's first version


class Store(SS.Store):
    tool = "practice"


class Fetcher(SS.Fetcher):
    """The survey's fetcher with this module's hosts (`client` is for tests)."""

    def __init__(self, store=None, client=None, log=None):
        super().__init__(store=store or Store(raw_root()),
                         client=client or K.Client(hosts=HOSTS, group_of=group_of, log=log))

    def epmc_search(self, name, params):
        return self.get(EPMC + "search", f"epmc/search/{name}.json", "_epmc", params=dict(params, format="json"),
                        ext="json")

    def fulltext(self, pmcid):
        return self.get(EPMC + f"{pmcid}/fullTextXML", f"epmc/fulltext/{pmcid}.xml", pmcid, ext="xml")
