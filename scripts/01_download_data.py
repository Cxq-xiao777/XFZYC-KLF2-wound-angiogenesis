#!/usr/bin/env python3
"""
Stage 3 Step 1: Download public GEO multi-omics datasets, JASPAR 2024 PFMs,
Ensembl GRCh38/GRCr8 promoter sequences (-2000 to +200 bp), and UCSC hg19
exon annotations for downstream R analysis and visualization.
"""

import csv
import gzip
import io
import json
import os
import re
import time
import zipfile
import xml.etree.ElementTree as ET
import requests

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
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


def fetch_promoters(out_fasta: str, out_meta: str) -> None:
    targets = [
        ("homo_sapiens", "GRCh38/hg38", "VEGFA"),
        ("homo_sapiens", "GRCh38/hg38", "NOS3"),
        ("homo_sapiens", "GRCh38/hg38", "CD34"),
        ("rattus_norvegicus", "GRCr8", "Vegfa"),
        ("rattus_norvegicus", "GRCr8", "Nos3"),
        ("rattus_norvegicus", "GRCr8", "Cd34"),
    ]
    if os.path.exists(out_fasta) and os.path.exists(out_meta) and os.path.getsize(out_fasta) > 0:
        try:
            with open(out_meta, "r", encoding="utf-8") as mf:
                cached_meta = json.load(mf)
            expected_syms = [t[2] for t in targets]
            expected_builds = [t[1] for t in targets]
            if (
                isinstance(cached_meta, list)
                and [r.get("symbol") for r in cached_meta] == expected_syms
                and [r.get("genome_build") for r in cached_meta] == expected_builds
                and all(r.get("assembly_name") and r.get("canonical_transcript") for r in cached_meta)
            ):
                print("[SKIP] Promoter FASTA and validated metadata already exist.")
                return
            print("[INFO] Cached promoter metadata missing required fields or targets; refreshing.")
        except Exception:
            print("[INFO] Cached promoter metadata unreadable; refreshing.")
    meta_records = []
    fasta_lines = []
    for sp, build, sym in targets:
        lookup_url = f"https://rest.ensembl.org/lookup/symbol/{sp}/{sym}?content-type=application/json"
        r = requests.get(lookup_url, timeout=20)
        r.raise_for_status()
        info = r.json()
        chrom = str(info["seq_region_name"])
        g_start = int(info["start"])
        g_end = int(info["end"])
        strand = int(info["strand"])
        tss = g_start if strand == 1 else g_end
        if strand == 1:
            p_start, p_end = tss - 2000, tss + 200
        else:
            p_start, p_end = tss - 200, tss + 2000
        seq_url = f"https://rest.ensembl.org/sequence/region/{sp}/{chrom}:{p_start}..{p_end}:{strand}?content-type=application/json"
        sr = requests.get(seq_url, timeout=20)
        sr.raise_for_status()
        seq = sr.json()["seq"].upper()
        assert len(seq) == 2201, f"Expected 2201 bp for {sp} {sym}, got {len(seq)}"
        header_id = f"{sp}|{sym}|{build}|chr{chrom}:{p_start}-{p_end}:strand={strand}|TSS={tss}"
        fasta_lines.append(f">{header_id}\n{seq}\n")
        meta_records.append({
            "species": sp,
            "genome_build": build,
            "assembly_name": info.get("assembly_name", build),
            "canonical_transcript": info.get("canonical_transcript", ""),
            "symbol": sym,
            "ensembl_id": info["id"],
            "chrom": f"chr{chrom}",
            "gene_start": g_start,
            "gene_end": g_end,
            "strand": strand,
            "tss": tss,
            "promoter_start": p_start,
            "promoter_end": p_end,
            "promoter_length": len(seq),
            "fasta_id": header_id,
        })
        print(f"[ OK ] Promoter {sp} {sym} ({build}): chr{chrom}:{p_start}-{p_end} (strand={strand}, TSS={tss}, len={len(seq)})")
        time.sleep(0.25)
    with open(out_fasta, "w", encoding="utf-8") as f:
        f.writelines(fasta_lines)
    with open(out_meta, "w", encoding="utf-8") as f:
        json.dump(meta_records, f, indent=2)


def fetch_hg19_gene_models(out_json: str) -> None:
    if os.path.exists(out_json) and os.path.getsize(out_json) > 0:
        print("[SKIP] hg19_gene_models.json already exists.")
        return
    # Canonical RefSeq loci in hg19 (GRCh37)
    loci = {
        "VEGFA": {"chrom": "chr6", "start": 43737946, "end": 43754224, "strand": "+", "tss": 43737946},
        "NOS3": {"chrom": "chr7", "start": 150688144, "end": 150711687, "strand": "+", "tss": 150688144},
        "CD34": {"chrom": "chr1", "start": 208059883, "end": 208084683, "strand": "-", "tss": 208084683},
    }
    models = {}
    for sym, info in loci.items():
        url = (
            f"https://api.genome.ucsc.edu/getData/track?genome=hg19;"
            f"track=ncbiRefSeqCurated;chrom={info['chrom']};start={info['start']};end={info['end']}"
        )
        exons = []
        tx_name = "canonical"
        try:
            r = requests.get(url, timeout=20)
            r.raise_for_status()
            items = r.json().get("ncbiRefSeqCurated", [])
            # Pick transcript matching sym with most exons / NM_ prefix
            cand = [it for it in items if it.get("name2", "").upper() == sym and str(it.get("name", "")).startswith("NM_")]
            if not cand:
                cand = [it for it in items if it.get("name2", "").upper() == sym]
            if cand:
                # Choose longest transcript span / most exons
                best = sorted(cand, key=lambda x: (x.get("exonCount", 0), x.get("txEnd", 0) - x.get("txStart", 0)), reverse=True)[0]
                tx_name = best.get("name", "canonical")
                starts = [int(x) for x in str(best["exonStarts"]).strip(",").split(",") if x]
                ends = [int(x) for x in str(best["exonEnds"]).strip(",").split(",") if x]
                exons = [{"start": s, "end": e} for s, e in zip(starts, ends)]
                info["start"] = int(best["txStart"])
                info["end"] = int(best["txEnd"])
                info["strand"] = best.get("strand", info["strand"])
                info["tss"] = info["start"] if info["strand"] == "+" else info["end"]
                print(f"[ OK ] UCSC hg19 {sym} ({tx_name}): {len(exons)} exons, TSS={info['tss']}")
        except Exception as exc:
            print(f"[WARN] UCSC query failed for {sym}: {exc}")
        if not exons:
            exons = [{"start": info["start"], "end": info["start"] + 500}, {"start": info["end"] - 500, "end": info["end"]}]
        models[sym] = {**info, "transcript": tx_name, "exons": exons}
        time.sleep(0.2)
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(models, f, indent=2)


def main() -> None:
    downloads = [
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289574/suppl/GSE289574_norm_counts.txt.gz", "GSE289574_norm_counts.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289574/matrix/GSE289574_series_matrix.txt.gz", "GSE289574_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE324nnn/GSE324978/suppl/GSE324978_genes_fpkm_expression.xlsx", "GSE324978_genes_fpkm_expression.xlsx"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287118/suppl/GSE287118_TPM_values.csv.gz", "GSE287118_TPM_values.csv.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287118/matrix/GSE287118_series_matrix.txt.gz", "GSE287118_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE266nnn/GSE266589/suppl/GSE266589_raw_counts.txt.gz", "GSE266589_raw_counts.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152897/suppl/GSE152897_LSS_siKLF_vs_siC.RNAseq.geneCounts.matrix.gz", "GSE152897_LSS_siKLF_vs_siC.RNAseq.geneCounts.matrix.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152889/suppl/GSE152889_ATAC.LSS.siKLF_vs_siCon.union.peaks.bed.gz", "GSE152889_ATAC.LSS.siKLF_vs_siCon.union.peaks.bed.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199832/suppl/GSE199832_HiChIP_KLF_RNAi_DiffLoops.bed.gz", "GSE199832_HiChIP_KLF_RNAi_DiffLoops.bed.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE195nnn/GSE195926/suppl/GSE195926_H_K2FLAG.narrowPeak.gz", "GSE195926_H_K2FLAG.narrowPeak.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE195nnn/GSE195926/suppl/GSE195926_L_K2FLAG.narrowPeak.gz", "GSE195926_L_K2FLAG.narrowPeak.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE195nnn/GSE195926/suppl/GSE195926_H_K4FLAG.narrowPeak.gz", "GSE195926_H_K4FLAG.narrowPeak.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE195nnn/GSE195926/suppl/GSE195926_L_K4FLAG.narrowPeak.gz", "GSE195926_L_K4FLAG.narrowPeak.gz"),
        ("https://jaspar.elixir.no/api/v1/matrix/MA1515.2/?format=json", "JASPAR_MA1515.2_KLF2.json"),
        ("https://jaspar.elixir.no/api/v1/matrix/MA0039.5/?format=json", "JASPAR_MA0039.5_KLF4.json"),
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
    fetch_promoters(
        os.path.join(RAW_DIR, "promoters_hg38_grcr8.fa"),
        os.path.join(RAW_DIR, "promoters_meta.json"),
    )
    fetch_hg19_gene_models(os.path.join(RAW_DIR, "hg19_gene_models.json"))
    print("\n=== Step 01 completed successfully! ===")


if __name__ == "__main__":
    main()
