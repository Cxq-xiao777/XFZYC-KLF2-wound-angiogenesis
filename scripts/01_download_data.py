#!/usr/bin/env python3
"""
Step 1: Download retained public GEO ischemic skeletal muscle transcriptomes
(GSE289574, GSE324978, GSE287118) and parse sample metadata / expression tables
for downstream R analysis and visualization.
"""

import csv
import gzip
import os
import time
import zipfile
import xml.etree.ElementTree as ET
import requests

BASE_DIR = "."
RAW_DIR = os.path.join(BASE_DIR, "data", "raw")
PROC_DIR = os.path.join(BASE_DIR, "data", "processed")

for d in [
    RAW_DIR,
    PROC_DIR,
    os.path.join(BASE_DIR, "scripts"),
    os.path.join(BASE_DIR, "figures", "panels"),
    os.path.join(BASE_DIR, "supplementary_tables", "csv"),
]:
    os.makedirs(d, exist_ok=True)


def download_file(url: str, dest_path: str, timeout: int = 120) -> str:
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 0:
        print(f"[SKIP] Exists ({os.path.getsize(dest_path)} bytes): {os.path.basename(dest_path)}")
        return dest_path
    print(f"[GET ] {url} -> {os.path.basename(dest_path)}")
    for attempt in range(3):
        try:
            r = requests.get(url, timeout=timeout, stream=True)
            r.raise_for_status()
            tmp_path = dest_path + ".tmp"
            with open(tmp_path, "wb") as f:
                for chunk in r.iter_content(chunk_size=65536):
                    if chunk:
                        f.write(chunk)
            os.replace(tmp_path, dest_path)
            print(f"[ OK ] Downloaded {os.path.getsize(dest_path)} bytes")
            return dest_path
        except Exception as exc:
            print(f"[WARN] Attempt {attempt + 1} failed for {url}: {exc}")
            time.sleep(2)
    raise RuntimeError(f"Failed to download {url}")


def col_letters_to_idx(col_ref: str) -> int:
    letters = "".join(ch for ch in col_ref if ch.isalpha())
    idx = 0
    for ch in letters:
        idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
    return idx - 1


def parse_xlsx_first_sheet(xlsx_path: str) -> list[list[str]]:
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(xlsx_path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall(f".//{ns}si"):
                texts = [t.text for t in si.findall(f".//{ns}t") if t.text]
                shared.append("".join(texts))
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        rows = []
        for row_el in sheet.findall(f".//{ns}row"):
            cells = {}
            max_idx = -1
            for c in row_el.findall(f"{ns}c"):
                ref = c.attrib.get("r", "")
                c_idx = col_letters_to_idx(ref) if ref else (max_idx + 1)
                if c_idx > max_idx:
                    max_idx = c_idx
                t_attr = c.attrib.get("t", "")
                if t_attr == "inlineStr":
                    is_el = c.find(f"{ns}is")
                    val = "".join(t.text for t in is_el.findall(f".//{ns}t") if t.text) if is_el is not None else ""
                else:
                    v_el = c.find(f"{ns}v")
                    val = v_el.text if (v_el is not None and v_el.text is not None) else ""
                    if t_attr == "s" and val.isdigit():
                        val = shared[int(val)]
                cells[c_idx] = val
            if max_idx >= 0:
                rows.append([cells.get(i, "") for i in range(max_idx + 1)])
        return rows


def parse_gse289574_meta(matrix_gz_path: str, out_tsv: str) -> None:
    titles, accs, libs, treats = [], [], [], []
    with gzip.open(matrix_gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.rstrip("\n")
            if s.startswith("!Sample_title\t"):
                titles = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_geo_accession\t"):
                accs = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_description\t") and "Library name:" in s:
                libs = [x.strip('"').replace("Library name: ", "").strip() for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_characteristics_ch1\t") and "treatment:" in s:
                treats = [x.strip('"').replace("treatment: ", "").strip() for x in s.split("\t")[1:]]
    assert len(titles) == len(accs) == len(libs) == 40, f"Unexpected sample count in GSE289574: {len(titles)}"
    with open(out_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["library_id", "geo_accession", "group", "treatment", "sample_title"])
        for lb, ac, ti, tr in zip(libs, accs, titles, treats or ["NA"] * len(libs)):
            grp = ti.split(",")[0].strip()
            w.writerow([lb, ac, grp, tr, ti])
    print(f"[ OK ] Wrote {out_tsv} (40 samples)")


def parse_gse287118_meta(matrix_gz_path: str, out_tsv: str) -> None:
    titles, accs, disease_states = [], [], []
    with gzip.open(matrix_gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.rstrip("\n")
            if s.startswith("!Sample_title\t"):
                titles = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_geo_accession\t"):
                accs = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_characteristics_ch1\t") and "disease state:" in s:
                disease_states = [x.strip('"').replace("disease state: ", "").strip() for x in s.split("\t")[1:]]
    assert len(titles) == len(accs) == len(disease_states) and len(titles) >= 80
    with open(out_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sample_id", "geo_accession", "disease_state"])
        for ti, ac, ds in zip(titles, accs, disease_states):
            w.writerow([ti, ac, ds])
    print(f"[ OK ] Wrote {out_tsv} ({len(titles)} samples)")


def parse_gse324978_table(xlsx_path: str, out_tsv: str) -> None:
    rows = parse_xlsx_first_sheet(xlsx_path)
    hdr = rows[0]
    idx_gene_id = hdr.index("gene_id")
    idx_gene_name = hdr.index("gene_name")
    fpkm_idxs = [i for i, h in enumerate(hdr) if h.startswith("FPKM.")]
    cnt_idxs = [i for i, h in enumerate(hdr) if h.startswith("count.")]
    assert len(fpkm_idxs) == 20 and len(cnt_idxs) == 20, f"Unexpected cols in GSE324978: {len(fpkm_idxs)}, {len(cnt_idxs)}"
    keep_idxs = [idx_gene_id, idx_gene_name] + fpkm_idxs + cnt_idxs
    with open(out_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([hdr[i] for i in keep_idxs])
        for r in rows[1:]:
            if len(r) <= max(keep_idxs):
                r = r + [""] * (max(keep_idxs) + 1 - len(r))
            w.writerow([r[i] for i in keep_idxs])
    print(f"[ OK ] Wrote {out_tsv} ({len(rows)-1} rows, 20 FPKM + 20 count cols)")


def main() -> None:
    downloads = [
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289574/suppl/GSE289574_norm_counts.txt.gz", "GSE289574_norm_counts.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289574/matrix/GSE289574_series_matrix.txt.gz", "GSE289574_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE324nnn/GSE324978/suppl/GSE324978_genes_fpkm_expression.xlsx", "GSE324978_genes_fpkm_expression.xlsx"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287118/suppl/GSE287118_TPM_values.csv.gz", "GSE287118_TPM_values.csv.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287118/matrix/GSE287118_series_matrix.txt.gz", "GSE287118_series_matrix.txt.gz"),
    ]
    for url, fname in downloads:
        download_file(url, os.path.join(RAW_DIR, fname))

    parse_gse289574_meta(
        os.path.join(RAW_DIR, "GSE289574_series_matrix.txt.gz"),
        os.path.join(PROC_DIR, "GSE289574_sample_meta.tsv"),
    )
    parse_gse287118_meta(
        os.path.join(RAW_DIR, "GSE287118_series_matrix.txt.gz"),
        os.path.join(PROC_DIR, "GSE287118_sample_meta.tsv"),
    )
    parse_gse324978_table(
        os.path.join(RAW_DIR, "GSE324978_genes_fpkm_expression.xlsx"),
        os.path.join(PROC_DIR, "GSE324978_fpkm_counts.tsv"),
    )
    print("\n=== Step 01 completed successfully! ===")


if __name__ == "__main__":
    main()
