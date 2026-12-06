"""cbGenes (UCSC Cell Browser 1.2.22) as `guessers` runs it, its downloads written as the stores write.

    python -m idtrack_reproducibility.experiments.survey.cbgenes guess <file> <organism>

The tool downloads a signature file it lacks into `$CBDATA` (`<experiments>/survey/raw/_tools/cellbrowserData/`)
through a temporary file of a fixed name (`<file>.download`) that it opens for writing, a file of that name or a link
included. Here its download function (`cellbrowser.downloadStaticFile`) is replaced by one that fetches the same address
the same way and writes the bytes as `idtrack_reproducibility.rawfile` says: under a temporary name of its own, then
renamed. Everything else is the tool's own, run in the environment `environments/survey_guessers.yml`.
"""
import logging
import os
import sys
import urllib.parse

from idtrack_reproducibility import rawfile


def download_static_file(remote_path, local_path):
    """`cellbrowser.downloadStaticFile` with its write by `rawfile`: True when the file came, False when it did not."""
    from cellbrowser import cellbrowser as cb
    os.makedirs(os.path.dirname(local_path), exist_ok=True)
    remote = urllib.parse.urljoin(cb.getDownloadsUrl(), remote_path)
    logging.info("Downloading %s to %s...", remote, local_path)
    data = cb.downloadUrlBinary(remote)
    if data is None:
        return False
    rawfile.write_new(local_path, data)
    return True


def main(argv=None):
    from cellbrowser import cellbrowser as cb
    from cellbrowser.genes import cbGenesCli
    cb.downloadStaticFile = download_static_file  # `getStaticFile` calls it by the module's name
    sys.argv = ["cbGenes", *(sys.argv[1:] if argv is None else argv)]
    return cbGenesCli()


if __name__ == "__main__":
    sys.exit(main())
