"""Fetch every outside file the experiment reads, once, into the store's `raw/`.

Usage: python -m idtrack_reproducibility.experiments.knowledge.fetch [--only <name> ...] [--list] [--retry-absent]

Each source (`SOURCES`: a name, its address, what it is) is fetched once: a name with a stored file is never asked
again. HGNC's quarterly file of the target release is named by the archive's listing once that is stored
(`paths.hgnc_target_name`; `--only hgnc_target` asks it alone). The body is kept as it came, under its name in `raw/`,
and a row is appended to `raw/index.tsv`: name, address, what was asked, time (UTC), bytes, sha256, the server's
Last-Modified, the HTTP status. A response that is not a 200 (or that breaks off, or ends before its announced length)
is kept under `raw/failed/<name>.<time>` (or the first free `raw/failed/<name>.<time>.<n>` where that is taken) with
its own row. A request that gives no file is read by the rule of `experiments/failure.py` (`failure`): the source's
answer that it holds no such record (HTTP 404 or 410, absent) is that day's answer and is fetched once: a later run
does not ask the name again, and prints the absent names; `--retry-absent` asks them again by hand, the later answer
kept beside the earlier one. A stored response is fetched once, and a run from stored files sends no request: asking
again is a deliberate act. A passing failure (a transfer that broke off or a request that got no answer, a row
`error:<kind>`; a 5xx, a 408 or a 429) and a refused one (any other status) are no answer and are asked again on the
next run. Whether a name is absent is read from the index's rows (the last row of the name), so a store seeded from
another reads as that store does. Every file is written as `idtrack_reproducibility.rawfile` says: under a temporary
name of its own, then renamed, never into a file that is there; a file found under its name without its row (a run
stopped between the two) is recorded from its bytes and not asked again. A source a step reads that cannot be had,
whatever its class, ends the run with a non-zero exit naming each with its status, after the other names were asked;
an absent one is named as kept, so that the run ends so until `--retry-absent` has it. Nothing in `raw/` is
overwritten or removed.

Records: the entries of `RECORDS` are read by no step; they are the stored evidence of what the experiment's page and
its casebook cite (the toolkit's commits, issues and files at a commit, the casebook's documents and counts, the
release pages and listings that name a file read elsewhere). A record is asked and classed like any other source, and
only an absent answer is kept; a passing or refused failure of a record is printed with its class and asked again by
the next fetch, and does not end the step, since nothing computed depends on it. The entries of `CANDIDATES` are read
by a step that takes their absence as an answer (`tables.release_dates` reads Ensembl's FTP listing of the human GTFs
of releases 48 to 53 where it is stored, and dates a release without one from the other tables): an absent one is
passed over, a passing or refused failure ends the fetch. Every other source is read by a step (or by another
experiment from this store): any failure of it ends the fetch non-zero.

Politeness: a generic client name and no contact address; one connection at a time; a pause of `PAUSE` seconds
between two requests to one host.
"""
import argparse
import datetime
import hashlib
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments import failure as FA
from idtrack_reproducibility.experiments.knowledge import paths as P

USER_AGENT = "gene-id-benchmark-client/1.0"
PAUSE = 3.0
INDEX_COLUMNS = ("name", "address", "what", "time", "bytes", "sha256", "last_modified", "status")

GH = "https://api.github.com/repos/satijalab/seurat"
HGNC_Q = "https://storage.googleapis.com/public-download-files/hgnc/archive/archive/quarterly/tsv"
GCS = "https://storage.googleapis.com/storage/v1/b/public-download-files/o"
MSIG = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release"
BIOC = "https://bioconductor.org/packages"
CLINVAR = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited"
GWAS = "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest"

SOURCES = [
    # (a) the usual repair: the toolkit's cell-cycle lists, where they were made and since when they are shipped
    ("seurat_commits_cc_genes_updated_2019.json", f"{GH}/commits?path=data/cc.genes.updated.2019.rda&per_page=100",
     "the commits that touched the updated cell-cycle object in the toolkit's public repository"),
    ("seurat_commits_cc_genes.json", f"{GH}/commits?path=data/cc.genes.rda&per_page=100",
     "the commits that touched the original cell-cycle object"),
    ("seurat_data.R", "https://raw.githubusercontent.com/satijalab/seurat/main/R/data.R",
     "the documentation source of the toolkit's data objects (main branch)"),
    ("seurat_d28233a_cc.genes.updated.2019.rda",
     "https://raw.githubusercontent.com/satijalab/seurat/d28233a843ede385acdee1cae7e9fb9d70e76078/data/cc.genes.updated.2019.rda",
     "the updated cell-cycle object at the commit 'Update cc.genes.updated.2019 using UpdateSymbolList' (2019-09-13)"),
    ("seurat_3df6e71_cc.genes.updated.2019.rda",
     "https://raw.githubusercontent.com/satijalab/seurat/3df6e7157aa9c5946682964ee88e0f9a3599b2ac/data/cc.genes.updated.2019.rda",
     "the updated cell-cycle object at the commit that added it (2019-09-12)"),
    ("seurat_d28233a_utilities.R",
     "https://raw.githubusercontent.com/satijalab/seurat/d28233a843ede385acdee1cae7e9fb9d70e76078/R/utilities.R",
     "the toolkit's utilities (UpdateSymbolList, GeneSymbolThesarus) as they stood at that commit"),
    ("seurat_d28233a_commit.json", f"{GH}/commits/d28233a843ede385acdee1cae7e9fb9d70e76078",
     "the commit record (files changed)"),
    ("seurat_issues_MCM7.json", "https://api.github.com/search/issues?q=repo:satijalab/seurat+MCM7&per_page=100",
     "the toolkit's issues and pull requests that mention MCM7"),
    ("seurat_issues_cc_genes_updated_2019.json",
     "https://api.github.com/search/issues?q=repo:satijalab/seurat+%22cc.genes.updated.2019%22&per_page=100",
     "the toolkit's issues and pull requests that mention the updated object"),
    ("seurat_issue_2076.json", f"{GH}/issues/2076", "the toolkit's issue or pull request #2076"),
    ("seurat_issue_2076_comments.json", f"{GH}/issues/2076/comments?per_page=100", "its comments"),
    ("seurat_issue_4545.json", f"{GH}/issues/4545", "the toolkit's issue or pull request #4545"),
    ("seurat_issue_4545_comments.json", f"{GH}/issues/4545/comments?per_page=100", "its comments"),
    ("seurat_issue_8179.json", f"{GH}/issues/8179", "the toolkit's issue or pull request #8179"),
    ("seurat_issue_8179_comments.json", f"{GH}/issues/8179/comments?per_page=100", "its comments"),
    # the casebook: documented incidents, each read in its source
    ("case_hgnc_blog_2021-10-21.html", "https://blog.genenames.org/hgnc/2021/10/21/The-risks-of-using-unapproved-gene-symbols",
     "HGNC's blog: the risks of using unapproved gene symbols"),
    ("case_epmc_30344759.json", "https://www.ebi.ac.uk/europepmc/webservices/rest/article/MED/30344759?resultType=core&format=json",
     "Europe PMC record of the retraction notice of PMID 29731861"),
    ("case_epmc_29731861.json", "https://www.ebi.ac.uk/europepmc/webservices/rest/article/MED/29731861?resultType=core&format=json",
     "Europe PMC record of the retracted article"),
    ("case_epmc_PMC6176339_fulltext.xml", "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6176339/fullTextXML",
     "full text of the retraction notice"),
    ("case_epmc_PMC459209_fulltext.xml", "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC459209/fullTextXML",
     "full text: Zeeberg et al. 2004, Mistaken identifiers"),
    ("case_epmc_PMC4994289_fulltext.xml", "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4994289/fullTextXML",
     "full text: Ziemann et al. 2016, Gene name errors are widespread"),
    ("case_epmc_PMC7494048_fulltext.xml", "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7494048/fullTextXML",
     "full text: Bruford et al. 2020, guidelines for human gene nomenclature"),
    ("case_msigdb_7.0_release_notes.html", "https://docs.gsea-msigdb.org/MSigDB/Release_Notes/MSigDB_7.0",
     "MSigDB 7.0 release notes"),
    ("epmc_count_cc_genes_updated_2019.json",
     "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22cc.genes.updated.2019%22&format=json&pageSize=1000&resultType=lite",
     "Europe PMC: the articles whose text names the updated cell-cycle object"),
    (P.HGNC_LISTING, f"{GCS}?prefix={urllib.parse.quote(P.HGNC_QUARTERLY, safe='')}&maxResults=1000"
     "&fields=items%28name%2Csize%2Cmd5Hash%2Cupdated%29%2CnextPageToken",
     "the listing of HGNC's quarterly files in its archive (the bucket's own listing): it names the file of the "
     "target release (`paths.hgnc_target_name`)"),
    ("ensembl_ftp_pub_listing.html", "https://ftp.ensembl.org/pub/",
     "Ensembl's FTP listing: the date of each release-<n>/ folder (dates the releases the archive index does not list)"),
    ("ensembl_ftp_release-48_gtf_homo_sapiens.html", "https://ftp.ensembl.org/pub/release-48/gtf/homo_sapiens/",
     "Ensembl's FTP listing of release 48's human GTF (its file date dates the release)"),
    ("ensembl_ftp_release-49_gtf_homo_sapiens.html", "https://ftp.ensembl.org/pub/release-49/gtf/homo_sapiens/",
     "Ensembl's FTP listing of release 49's human GTF (its file date dates the release)"),
    ("ensembl_ftp_release-50_gtf_homo_sapiens.html", "https://ftp.ensembl.org/pub/release-50/gtf/homo_sapiens/",
     "Ensembl's FTP listing of release 50's human GTF (its file date dates the release)"),
    ("ensembl_ftp_release-51_gtf_homo_sapiens.html", "https://ftp.ensembl.org/pub/release-51/gtf/homo_sapiens/",
     "Ensembl's FTP listing of release 51's human GTF (its file date dates the release)"),
    ("ensembl_ftp_release-52_gtf_homo_sapiens.html", "https://ftp.ensembl.org/pub/release-52/gtf/homo_sapiens/",
     "Ensembl's FTP listing of release 52's human GTF (its file date dates the release)"),
    ("ensembl_ftp_release-53_gtf_homo_sapiens.html", "https://ftp.ensembl.org/pub/release-53/gtf/homo_sapiens/",
     "Ensembl's FTP listing of release 53's human GTF (its file date dates the release)"),
    ("hgnc_complete_set_2020-07-01.txt", f"{HGNC_Q}/hgnc_complete_set_2020-07-01.txt",
     "HGNC's complete set of 2020-07-01, the first file of its quarterly archive"),
    # (b) the signatures: genefu (PAM50, the 70-gene and 21-gene lists, with Entrez ids; a public cohort)
    ("bioc_genefu.html", f"{BIOC}/release/bioc/html/genefu.html", "the package's Bioconductor page (its version)"),
    ("genefu_2.46.0.tar.gz", f"{BIOC}/release/bioc/src/contrib/genefu_2.46.0.tar.gz",
     "genefu 2.46.0 (Artistic-2.0): its signatures with their Entrez ids and its small public cohorts"),
    # (c) gene sets over versions: MSigDB, all collections, symbols and NCBI gene ids
    ("msigdb_6.0_listing.html", f"{MSIG}/6.0/", "listing of MSigDB 6.0"),
    ("msigdb_2026.2.Hs_listing.html", f"{MSIG}/2026.2.Hs/", "listing of MSigDB 2026.2 (human)"),
    ("msigdb.v6.0.symbols.gmt", f"{MSIG}/6.0/msigdb.v6.0.symbols.gmt", "MSigDB 6.0, every collection, symbols"),
    ("msigdb.v6.0.entrez.gmt", f"{MSIG}/6.0/msigdb.v6.0.entrez.gmt", "MSigDB 6.0, every collection, NCBI gene ids"),
    ("msigdb.v2026.2.Hs.symbols.gmt", f"{MSIG}/2026.2.Hs/msigdb.v2026.2.Hs.symbols.gmt",
     "MSigDB 2026.2 (human), every collection, symbols"),
    ("msigdb.v2026.2.Hs.entrez.gmt", f"{MSIG}/2026.2.Hs/msigdb.v2026.2.Hs.entrez.gmt",
     "MSigDB 2026.2 (human), every collection, NCBI gene ids"),
    # how studied a gene is: NCBI's links of genes to publications
    ("gene2pubmed.gz", "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz",
     "NCBI gene2pubmed: every (taxon, gene id, PubMed id) link"),
    # (d) the variant archive; (e) the association catalogue
    ("clinvar_submission_summary.txt.gz", f"{CLINVAR}/submission_summary.txt.gz",
     "ClinVar: every submission (SCV) with its submitted gene symbol"),
    ("clinvar_variant_summary.txt.gz", f"{CLINVAR}/variant_summary.txt.gz",
     "ClinVar: every variant with its place on GRCh37 and GRCh38 and its NCBI gene"),
    ("gwas_latest_listing.html", f"{GWAS}/", "listing of the GWAS Catalog's latest release"),
    ("gwas-catalog-associations-full.zip", f"{GWAS}/gwas-catalog-associations-full.zip",
     "the GWAS Catalog's associations, every column (reported genes, each lead variant's place, dates)"),
]
# The sources no step reads (module docstring, "Records"); every other source is opened by a step of this experiment or
# of another that reads this store (tests/test_experiment_knowledge.py keeps both true).
RECORDS = frozenset({
    "seurat_commits_cc_genes_updated_2019.json", "seurat_commits_cc_genes.json", "seurat_data.R",
    "seurat_d28233a_cc.genes.updated.2019.rda", "seurat_3df6e71_cc.genes.updated.2019.rda",
    "seurat_d28233a_utilities.R", "seurat_d28233a_commit.json", "seurat_issues_MCM7.json",
    "seurat_issues_cc_genes_updated_2019.json", "seurat_issue_2076.json", "seurat_issue_2076_comments.json",
    "seurat_issue_4545.json", "seurat_issue_4545_comments.json", "seurat_issue_8179.json",
    "seurat_issue_8179_comments.json", "case_hgnc_blog_2021-10-21.html", "case_epmc_30344759.json",
    "case_epmc_29731861.json", "case_epmc_PMC6176339_fulltext.xml", "case_epmc_PMC459209_fulltext.xml",
    "case_epmc_PMC4994289_fulltext.xml", "case_epmc_PMC7494048_fulltext.xml", "case_msigdb_7.0_release_notes.html",
    "epmc_count_cc_genes_updated_2019.json", "ensembl_ftp_pub_listing.html", "bioc_genefu.html",
    "msigdb_6.0_listing.html", "msigdb_2026.2.Hs_listing.html", "gwas_latest_listing.html",
})
# The sources a step reads that it can do without, an absent answer being read as no file (module docstring, "Records")
CANDIDATES = frozenset(f"ensembl_ftp_release-{r}_gtf_homo_sapiens.html" for r in range(48, 54))
EXTRA = {}  # name -> (address, what): sources found from a listing, added by `add`
HGNC_TARGET = "hgnc_target"  # `--only` name of HGNC's file of the target release, known once the listing is stored


def add(name, address, what):
    EXTRA[name] = (address, what)


def _index_path():
    return P.raw("index.tsv")


def stored():
    """{name: row} of the names fetched with a 200."""
    return {r["name"]: r for r in rawfile.table_rows(_index_path())[1] if r.get("status") == "200"}


_STAMP = r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z(\.\d+)?"


def failure(status):
    """The class of an index row's status (`experiments/failure.py`): None for an answer's file (200, 206), else
    `absent`, `passing` (an `error:<kind>` row, a body cut short among them, has no HTTP status) or `refused`."""
    code = int(status) if status.isdigit() else None
    return None if code in FA.OK_STATUS else FA.of_status(code)


def absent(name):
    """The last row of `name` (its own name, or an answer kept under `failed/<name>.<time>`) where that row is the
    source's answer that it holds no such record (404, 410); else None."""
    kept = re.compile(r"failed/" + re.escape(name.replace("/", "__")) + r"\." + _STAMP)
    rows = [r for r in rawfile.table_rows(_index_path())[1]
            if r.get("name") == name or kept.fullmatch(r.get("name", ""))]
    if not rows:
        return None
    last = rows[-1]
    return last if failure(last.get("status", "")) == "absent" else None


def _append(row):
    rawfile.append_row(_index_path(), "\t".join(str(row.get(k, "")) for k in INDEX_COLUMNS), "\t".join(INDEX_COLUMNS))


def _recover(name, address, what, when=None):
    """The row of a file found under its name without its row (a run stopped between `publish` and the row),
    recorded from its bytes (its time, the file's, unless `when` is given); it is not asked again."""
    got = rawfile.found(P.raw(name))
    row = dict(name=name, address=address, what=what, time=when or got["time"].strftime("%Y-%m-%dT%H:%M:%SZ"),
               bytes=got["bytes"], sha256=got["sha256"], last_modified="", status="200")
    _append(row)
    return row


_last = {}


def get(name, address, what, chunk=1 << 20, headers=None, retry_absent=False):
    """Fetch `address` into raw/<name> unless stored, or absent before (the stored answer's row is returned, nothing
    asked, unless `retry_absent`); return the index row."""
    done = stored()
    if name in done and os.path.exists(P.raw(name)):
        return done[name]
    if os.path.exists(P.raw(name)):
        row = _recover(name, address, what)
        print(f"recovered\t{row['bytes']}\t{name}", flush=True)
        return row
    before = absent(name)
    if before is not None and not retry_absent:
        return before
    os.makedirs(P.raw("failed"), exist_ok=True)
    os.makedirs(os.path.dirname(P.raw(name)), exist_ok=True)
    host = urllib.parse.urlparse(address).hostname
    wait = PAUSE - (time.monotonic() - _last.get(host, -1e9))
    if wait > 0:
        time.sleep(wait)
    stamp = datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
    part = None
    sha, n, status, lm = hashlib.sha256(), 0, "", ""
    req = urllib.request.Request(address, headers={"User-Agent": USER_AGENT, **(headers or {})})
    try:
        with urllib.request.urlopen(req, timeout=120) as resp, rawfile.create(P.raw(name)) as out:
            part = out.name
            status, lm = str(resp.status), resp.headers.get("Last-Modified", "")
            while True:
                b = resp.read(chunk)
                if not b:
                    break
                out.write(b)
                sha.update(b)
                n += len(b)
            rawfile.check_whole(resp)  # a body cut short: a broken transfer
    except urllib.error.HTTPError as e:
        status = str(e.code)
        with rawfile.create(P.raw(name)) as out:
            part = out.name
            b = e.read()
            out.write(b)
            sha.update(b)
            n = len(b)
    except Exception as e:  # noqa: BLE001  a broken transfer is recorded, kept and asked again next run
        status = f"error:{type(e).__name__}"
    _last[host] = time.monotonic()
    kept = name if status == "200" else f"failed/{name.replace('/', '__')}.{stamp}"
    if part is not None and status == "200":
        rawfile.publish(part, P.raw(name))
    elif part is not None:
        kept = os.path.relpath(rawfile.keep(part, P.raw(kept)), P.raw())
    row = dict(name=kept, address=address, what=what, time=stamp, bytes=n, sha256=sha.hexdigest(), last_modified=lm,
               status=status)
    _append(row)
    print(f"{status}\t{n}\t{name}", flush=True)
    return row


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--retry-absent", action="store_true",
                    help="ask again the names the source said it holds no such record of (the later answer kept "
                         "beside the earlier)")
    a = ap.parse_args(argv)
    os.makedirs(P.raw(), exist_ok=True)
    todo = [(n, u, w) for n, u, w in SOURCES] + [(n, u, w) for n, (u, w) in EXTRA.items()]
    if a.only:
        todo = [t for t in todo if t[0] in a.only]
    if a.list:
        done = stored()
        name = P.hgnc_target_name()
        for n, u, _ in todo + ([hgnc_target_source(name)] if name else []):
            print(("stored " if n in done else "absent " if absent(n) else "missing") + f"\t{n}\t{u}")
        return
    rows = {n: get(n, u, w, retry_absent=a.retry_absent) for n, u, w in todo}
    if not a.only or HGNC_TARGET in a.only:
        if P.HGNC_LISTING not in rows:
            get(*next(t for t in SOURCES if t[0] == P.HGNC_LISTING), retry_absent=a.retry_absent)
        name = P.hgnc_target_name()
        if name:
            rows[name] = get(*hgnc_target_source(name), retry_absent=a.retry_absent)
    sys.exit(_outcome(rows))


def hgnc_target_source(name, release=P.TARGET):
    """(name, address, what) of HGNC's quarterly file of the target release (`paths.hgnc_target_name`); what was
    asked names the release, so that the index row of each target's file says which target it serves."""
    month = P.release_month(release).strftime("%B %Y")
    return (name, f"{HGNC_Q}/{name}", f"HGNC's complete set of {name[18:28]}, the quarterly file dated first after "
            f"the month of Ensembl {release} ({month}): its Ensembl column names Ensembl {release}'s genes")


def _outcome(rows):
    """The exit of a fetch: a source a step reads that cannot be had, whatever its class, is an error naming each
    request with its status (an absent one is kept as the source's answer, and `--retry-absent` asks it again; a
    passing or refused one is asked again by the next run); a candidate (`CANDIDATES`) is passed over when absent; a
    record (`RECORDS`) is reported with its class, an absent one kept, another asked again by the next fetch."""
    kinds = {n: failure(r["status"]) for n, r in rows.items()}
    gone = sorted(n for n, k in kinds.items() if k == "absent")
    failed = sorted(f"{n}: {rows[n]['status']}" for n, k in kinds.items()
                    if k and n not in RECORDS and not (k == "absent" and n in CANDIDATES))
    records = sorted(f"{n}: {rows[n]['status']} ({k})" for n, k in kinds.items() if k and n in RECORDS)
    if gone:
        print(f"absent, kept under raw/failed/ as the source's answer and not asked again (--retry-absent asks "
              f"again): {gone}", flush=True)
    if records:
        print(f"records not had (no step reads them; only an absent one is kept): {records}", flush=True)
    return f"knowledge: could not have {failed}; the attempts are kept under raw/failed/ (an absent answer is not " \
        "asked again without --retry-absent): submit the step again" if failed else 0


if __name__ == "__main__":
    main()
