#!/usr/bin/env python3
"""
Step 1 - fetch raw count matrices and guide calls from NCBI GEO.

Two public single-cell CRISPR screens, plus the gene annotation:
  GSE273677  Perturb-seq, EndoC-betaH1 human beta cells, 61 T2D + 40 RQC genes
  GSE261283  CRISPRi screen, hFOB 1.19 human fetal osteoblasts, 89 BMD GWAS elements
  GENCODE    gene coordinates, for the gene-proximity check in 12_pathways.R

Standard library only. Resumable, idempotent, and paced for NCBI.
Re-running skips files that are already complete.

Usage:
    python3 scripts/01_download.py                 # everything
    python3 scripts/01_download.py GSE273677       # one dataset
    python3 scripts/01_download.py GENCODE         # annotation only (43 MB)
    python3 scripts/01_download.py --check         # verify, download nothing
"""

import hashlib
import os
import sys
import time
import urllib.error
import urllib.request

# NCBI asks for no more than 3 requests/second. We use one request every 0.7 s
# and a single connection, which stays well inside that and keeps our IP in
# good standing. Do not parallelise this against ftp.ncbi.nlm.nih.gov.
REQUEST_INTERVAL_S = 0.7
CHUNK = 1 << 20
RETRIES = 4
TIMEOUT_S = 120
UA = "perturbseq-bone-crispr/1.0 (research; contact via GitHub)"

DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")

GEO = "https://ftp.ncbi.nlm.nih.gov/geo"

# GENCODE release 32 is the annotation Cell Ranger's GRCh38-2020-A reference is
# built from, so its gene coordinates line up with the Ensembl ids in the count
# matrices. A newer release would move genes that these matrices do not have.
# Hosted by EMBL-EBI, not NCBI, so it is not subject to the NCBI pacing above;
# it is paced anyway, because one extra second on one file costs nothing.
# Two sources for it, tried in order. GENCODE 32 and Ensembl 98 are the same
# release of the same annotation under two names, so either satisfies the
# proximity check; only the file name and the "chr" prefix on chromosome names
# differ, and 12_pathways.R compares chromosomes within one file, never across.
# ftp.ebi.ac.uk refuses connections for minutes at a time, which is the whole
# reason for the second entry.
GENCODE_SOURCES = [
    ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
     "release_32/gencode.v32.annotation.gtf.gz",
     os.path.join("annotation", "gencode.v32.annotation.gtf.gz")),
    ("https://ftp.ensembl.org/pub/release-98/gtf/homo_sapiens/"
     "Homo_sapiens.GRCh38.98.gtf.gz",
     os.path.join("annotation", "Homo_sapiens.GRCh38.98.gtf.gz")),
]


def _sample_url(gsm, filename):
    """GEO puts GSM8434996 under .../samples/GSM8434nnn/GSM8434996/suppl/"""
    return "{}/samples/{}nnn/{}/suppl/{}".format(GEO, gsm[:-3], gsm, filename)


def _series_url(gse, filename):
    return "{}/series/{}nnn/{}/suppl/{}".format(GEO, gse[:-3], gse, filename)


# (GSM accession, library label) -- library label is the file-name infix
GSE273677_LIBRARIES = [
    ("GSM8434996", "GWAS-rep1"),
    ("GSM8434997", "GWAS-rep2"),
    ("GSM8434998", "GWAS-rep3"),
    ("GSM8434999", "GWAS-rep4"),
    ("GSM8435000", "GWAS-rep5"),
    ("GSM8435001", "GWAS-rep6"),
    ("GSM8435002", "GWAS-rep7"),
    ("GSM8435003", "RQC-rep1"),
    ("GSM8435004", "RQC-rep2"),
]


def build_targets():
    """Return {dataset: [candidates, ...]} in download order.

    Each entry is a LIST of (url, relative_path) alternatives for one file.
    Nearly every file has exactly one; the annotation has two mirrors, and the
    first that already exists on disk, or that answers, is used.
    """
    targets = {"GSE273677": [], "GSE261283": [], "GENCODE": []}

    # GSE273677 ships one 10x triplet per library. We take the per-sample files
    # rather than GSE273677_RAW.tar: same bytes, no archive to unpack.
    for gsm, lib in GSE273677_LIBRARIES:
        for kind in ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"):
            name = "{}_{}_{}".format(gsm, lib, kind)
            targets["GSE273677"].append(
                [(_sample_url(gsm, name), os.path.join("GSE273677", lib, kind))]
            )

    # GSE261283 deposits NOTHING at sample level -- all 16 GSMs are empty.
    # The only route to expression is the series-level h5seurat (~3.9 GB).
    # The guide calls and the guide library are small, separate CSVs.
    for name, dest in [
        ("GSE261283_protospacer_calls_per_cell.csv.gz", "protospacer_calls_per_cell.csv.gz"),
        ("GSE261283_feature_reference.csv.gz", "feature_reference.csv.gz"),
        ("GSE261283_aggr.post_qc.h5seurat", "aggr.post_qc.h5seurat"),
    ]:
        targets["GSE261283"].append(
            [(_series_url("GSE261283", name), os.path.join("GSE261283", dest))]
        )

    # Only 12_pathways.R reads this, and only for the proximity check.
    targets["GENCODE"].append(list(GENCODE_SOURCES))

    return targets


# Which directory under data/ each dataset owns. Used to refresh that dataset's
# manifest rows without touching the rows of a dataset this run did not fetch.
PREFIX = {"GSE273677": "GSE273677/", "GSE261283": "GSE261283/",
          "GENCODE": "annotation/"}

DATASETS = ["GSE273677", "GSE261283", "GENCODE"]


def read_manifest(path):
    """Existing manifest as {relative path: (bytes, sha256)}, or empty."""
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        header = fh.readline()
        if not header.startswith("path\t"):
            return out
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 3:
                out[parts[0]] = (int(parts[1]), parts[2])
    return out


_last_request = [0.0]


def _pace():
    wait = REQUEST_INTERVAL_S - (time.time() - _last_request[0])
    if wait > 0:
        time.sleep(wait)
    _last_request[0] = time.time()


def _open(url, offset=0):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    if offset:
        req.add_header("Range", "bytes={}-".format(offset))
    _pace()
    return urllib.request.urlopen(req, timeout=TIMEOUT_S)


def remote_size(url):
    """Content-Length, or None if the server will not say.

    Retried like the download itself. It used to be a single unguarded
    request, so one refused connection here -- ftp.ebi.ac.uk refuses one now
    and then -- aborted the whole run before a single byte was fetched, even
    though the retry loop below would have ridden it out. Returning None is
    safe: it only means the progress line cannot show a percentage and the
    size cannot be checked at the end, and the sha256 in the manifest still
    records exactly what arrived.
    """
    for attempt in range(1, RETRIES + 1):
        req = urllib.request.Request(url, headers={"User-Agent": UA}, method="HEAD")
        _pace()
        try:
            with urllib.request.urlopen(req, timeout=TIMEOUT_S) as r:
                length = r.headers.get("Content-Length")
            return int(length) if length else None
        except (urllib.error.URLError, urllib.error.HTTPError, OSError) as exc:
            if attempt == RETRIES:
                print("    note   no size from server ({}); continuing".format(exc))
                return None
            time.sleep(2 ** attempt)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def human(n):
    if n is None:
        return "?"
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return "{:.1f} {}".format(n, unit)
        n /= 1024.0


def fetch(url, dest, expected=None):
    """Download url to dest, resuming a partial file. Returns bytes on disk."""
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    part = dest + ".part"

    if expected is None:
        expected = remote_size(url)

    if os.path.exists(dest) and expected is not None and os.path.getsize(dest) == expected:
        print("    have   {}  {}".format(os.path.basename(dest), human(expected)))
        return expected

    for attempt in range(1, RETRIES + 1):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if expected is not None and have == expected:
            break
        if expected is not None and have > expected:
            os.remove(part)
            have = 0
        try:
            resp = _open(url, offset=have)
            # A server that ignores Range replies 200 and restarts the body.
            mode = "ab" if (have and resp.status == 206) else "wb"
            if mode == "wb":
                have = 0
            with resp, open(part, mode) as out:
                while True:
                    block = resp.read(CHUNK)
                    if not block:
                        break
                    out.write(block)
                    have += len(block)
                    if expected:
                        pct = 100.0 * have / expected
                        sys.stdout.write(
                            "\r    fetch  {}  {} / {}  {:.0f}%".format(
                                os.path.basename(dest), human(have), human(expected), pct
                            )
                        )
                        sys.stdout.flush()
            if expected is None or have == expected:
                break
        except (urllib.error.URLError, urllib.error.HTTPError, OSError) as exc:
            if attempt == RETRIES:
                sys.stdout.write("\n")
                raise
            back = 2 ** attempt
            sys.stdout.write(
                "\n    retry  {} after {} ({}s)\n".format(os.path.basename(dest), exc, back)
            )
            time.sleep(back)

    if expected is not None and os.path.getsize(part) != expected:
        raise IOError(
            "{}: got {} bytes, expected {}".format(dest, os.path.getsize(part), expected)
        )

    os.replace(part, dest)
    sys.stdout.write("\r    done   {}  {}{}\n".format(os.path.basename(dest), human(expected), " " * 20))
    return os.path.getsize(dest)


def main(argv):
    check_only = "--check" in argv
    named = [a for a in argv if not a.startswith("-")]
    unknown = [a for a in named if a not in DATASETS]
    if unknown:
        sys.exit("unknown dataset {}; choose from {}".format(
            ", ".join(unknown), ", ".join(DATASETS)))
    wanted = named or DATASETS
    targets = build_targets()

    # Start from the manifest already on disk and replace only the rows of the
    # datasets this run covers. Rewriting it from scratch would mean that
    # `01_download.py GSE273677` silently deleted the checksums of every file
    # it did not fetch, which is how a record of what was downloaded stops
    # being a record.
    path = os.path.join(DATA, "manifest.tsv")
    kept = read_manifest(path)
    for dataset in wanted:
        for rel in [r for r in kept if r.startswith(PREFIX[dataset])]:
            del kept[rel]
    manifest = []
    for dataset in wanted:
        items = targets[dataset]
        print("\n{}  ({} files)".format(dataset, len(items)))
        for cands in items:
            # A file already on disk wins over any mirror: re-running must not
            # depend on a host that happens to be down.
            here = [(u, r) for u, r in cands if os.path.exists(os.path.join(DATA, r))]
            if check_only:
                rel = here[0][1] if here else cands[0][1]
                print("    {}  {}".format("ok  " if here else "MISS", rel))
                if here:
                    dest = os.path.join(DATA, rel)
                    manifest.append((rel, os.path.getsize(dest), sha256(dest)))
                continue
            for i, (url, rel) in enumerate(here + [c for c in cands if c not in here]):
                dest = os.path.join(DATA, rel)
                try:
                    size = fetch(url, dest)
                except (urllib.error.URLError, urllib.error.HTTPError, OSError) as exc:
                    if i == len(cands) - 1:
                        raise
                    print("    mirror {} unreachable ({}); trying the next".format(
                        url.split("/")[2], exc))
                    continue
                manifest.append((rel, size, sha256(dest)))
                break

    rows = dict(kept)
    for rel, size, digest in manifest:
        rows[rel] = (size, digest)
    os.makedirs(DATA, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("path\tbytes\tsha256\n")
        for rel in sorted(rows):
            fh.write("{}\t{}\t{}\n".format(rel, rows[rel][0], rows[rel][1]))

    total = sum(s for _, s, _ in manifest)
    carried = len(rows) - len(manifest)
    print("\n{} files this run, {} on disk{}".format(
        len(manifest), human(total),
        "; {} earlier rows kept in the manifest".format(carried) if carried else ""))
    print("manifest: {}".format(path))
    print("\nGEO data from NCBI. NCBI disclaimer and copyright:")
    print("https://www.ncbi.nlm.nih.gov/home/about/policies/")
    if "GENCODE" in wanted:
        # Name the source that actually supplied the file, not the one we
        # asked first: the two mirrors have different terms pages.
        used = [r for r in rows if r.startswith("annotation/")]
        if any("Homo_sapiens" in r for r in used):
            print("Gene annotation from Ensembl (EMBL-EBI), release 98, the "
                  "same annotation as GENCODE 32:")
            print("https://www.ensembl.org/info/about/legal/disclaimer.html")
        else:
            print("Gene annotation from GENCODE (EMBL-EBI), free to use with "
                  "attribution:")
            print("https://www.gencodegenes.org/pages/data_access.html")


if __name__ == "__main__":
    main(sys.argv[1:])
