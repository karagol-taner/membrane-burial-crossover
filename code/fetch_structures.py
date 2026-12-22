#!/usr/bin/env python3
import csv
import hashlib
import os
import urllib.request

ROOT = os.environ.get("PAPER_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DMS_DIR = os.path.join(ROOT, "dms")
ANNOT_TSV = os.path.join(DMS_DIR, "dms_uniprot_annotations.tsv")
BASE_URL = "https://alphafold.ebi.ac.uk/files/"


def structure_dir():
    return os.environ.get("AF_STRUCTURE_DIR", os.path.join(DMS_DIR, "structures"))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_annotations():
    out = {}
    with open(ANNOT_TSV, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            spans = []
            for tok in row["transmem_spans"].split(";"):
                if "-" in tok:
                    a, b = tok.split("-", 1)
                    spans.append((int(a), int(b)))
            out[row["accession"]] = {
                "gene": row["gene"],
                "sequence": row["sequence"],
                "tm_spans": spans,
                "cif_name": row["alphafold_cif"],
                "sha256": row["alphafold_sha256"],
            }
    return out


def ensure_structures(dest_dir=None):
    target = dest_dir or structure_dir()
    os.makedirs(target, exist_ok=True)
    annots = load_annotations()
    paths = {}
    for acc, meta in annots.items():
        cif_path = os.path.join(target, meta["cif_name"])
        if not os.path.isfile(cif_path):
            url = BASE_URL + meta["cif_name"]
            urllib.request.urlretrieve(url, cif_path)
        got = sha256_file(cif_path)
        if got != meta["sha256"]:
            raise RuntimeError(f"SHA256 mismatch for {meta['cif_name']}: got {got}, expected {meta['sha256']}")
        paths[acc] = cif_path
    return paths


def main():
    paths = ensure_structures()
    for acc, p in sorted(paths.items()):
        print(acc, p)


if __name__ == "__main__":
    main()
