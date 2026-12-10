#!/usr/bin/env python3
"""
Stage 3 Step 6: Export cleanly formatted multi-sheet Supplementary Tables (.xlsx)
using pure Python stdlib OOXML generation, plus UTF-8 CSV backups.
"""

import csv
import os
import zipfile
from xml.sax.saxutils import escape

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROC_DIR = os.path.join(BASE_DIR, "data", "processed")
SUPP_DIR = os.path.join(BASE_DIR, "supplementary_tables")
CSV_DIR  = os.path.join(SUPP_DIR, "csv")

os.makedirs(SUPP_DIR, exist_ok=True)
os.makedirs(CSV_DIR, exist_ok=True)


def col_name(idx_1based: int) -> str:
    res = ""
    n = idx_1based
    while n > 0:
        n, rem = divmod(n - 1, 26)
        res = chr(65 + rem) + res
    return res


def is_number(val: str) -> bool:
    if val is None or val == "" or val in {"NA", "NaN", "Inf", "-Inf", "nan", "inf", "-inf"}:
        return False
    try:
        float(val)
        return True
    except ValueError:
        return False


def build_styles_xml() -> str:
    return """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <fonts count="2">
    <font><sz val="10"/><color rgb="FF000000"/><name val="Times New Roman"/></font>
    <font><b/><sz val="10"/><color rgb="FF000000"/><name val="Times New Roman"/></font>
  </fonts>
  <fills count="2">
    <fill><patternFill patternType="none"/></fill>
    <fill><patternFill patternType="gray125"/></fill>
  </fills>
  <borders count="1">
    <border><left/><right/><top/><bottom/><diagonal/></border>
  </borders>
  <cellStyleXfs count="1">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0"/>
  </cellStyleXfs>
  <cellXfs count="3">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
    <xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1" applyAlignment="1">
      <alignment vertical="center" wrapText="1"/>
    </xf>
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0" applyFont="1" applyAlignment="1">
      <alignment vertical="center" wrapText="1"/>
    </xf>
  </cellXfs>
</styleSheet>
"""


def build_sheet_xml(rows: list[list[str]]) -> str:
    if not rows:
        rows = [["No records"]]
    ncols = max(len(r) for r in rows)
    col_widths = [10.0] * ncols
    for r_idx, row in enumerate(rows[:500]):
        for c_idx, val in enumerate(row):
            s = str(val)
            w = min(max(len(s) + 3, 12), 62)
            if w > col_widths[c_idx]:
                col_widths[c_idx] = float(w)

    parts = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">',
        '<sheetViews><sheetView workbookViewId="0">',
        '<pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/>',
        '</sheetView></sheetViews>',
        '<sheetFormatPr defaultRowHeight="18"/>',
        '<cols>',
    ]
    for idx, w in enumerate(col_widths, start=1):
        parts.append(f'<col min="{idx}" max="{idx}" width="{w:.1f}" customWidth="1"/>')
    parts.append("</cols><sheetData>")

    for r_idx, row in enumerate(rows, start=1):
        if r_idx == 1:
            max_hdr_lines = max(
                (max(1, (len(str(v)) + int(col_widths[c_idx]) - 3) // max(1, int(col_widths[c_idx]) - 2))
                 for c_idx, v in enumerate(row)),
                default=1,
            )
            hdr_ht = max(30, 14 * max_hdr_lines + 6)
            ht = f' ht="{hdr_ht}" customHeight="1"'
        else:
            max_lines = 1
            for c_idx, raw_v in enumerate(row):
                s = "" if raw_v is None else str(raw_v)
                if not is_number(s) and len(s) > col_widths[c_idx] - 2:
                    eff_w = max(10, int(col_widths[c_idx]) - 2)
                    max_lines = max(max_lines, (len(s) + eff_w - 1) // eff_w)
            if max_lines > 1:
                body_ht = min(140, max(18, 14 * max_lines + 6))
                ht = f' ht="{body_ht}" customHeight="1"'
            else:
                ht = ""
        parts.append(f'<row r="{r_idx}"{ht}>')
        for c_idx, raw_val in enumerate(row, start=1):
            ref = f"{col_name(c_idx)}{r_idx}"
            val = "" if raw_val is None else str(raw_val)
            if r_idx == 1:
                style_id = 1
                parts.append(f'<c r="{ref}" t="inlineStr" s="{style_id}"><is><t>{escape(val)}</t></is></c>')
            else:
                style_id = 2
                if is_number(val):
                    parts.append(f'<c r="{ref}" s="{style_id}"><v>{escape(val)}</v></c>')
                else:
                    parts.append(f'<c r="{ref}" t="inlineStr" s="{style_id}"><is><t>{escape(val)}</t></is></c>')
        parts.append("</row>")
    parts.append("</sheetData></worksheet>")
    return "".join(parts)


def write_xlsx(xlsx_path: str, sheets: list[tuple[str, list[list[str]]]], csv_prefix: str) -> None:
    clean_sheets = []
    for name, rows in sheets:
        safe_name = name[:31]
        clean_sheets.append((safe_name, rows))
        csv_path = os.path.join(CSV_DIR, f"{csv_prefix}_{safe_name}.csv")
        with open(csv_path, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f)
            w.writerows(rows)

    content_types = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">',
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>',
        '<Default Extension="xml" ContentType="application/xml"/>',
        '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>',
        '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>',
    ]
    for i in range(1, len(clean_sheets) + 1):
        content_types.append(
            f'<Override PartName="/xl/worksheets/sheet{i}.xml" '
            'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        )
    content_types.append("</Types>")

    rels_root = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
        "</Relationships>"
    )

    wb_parts = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">',
        "<sheets>",
    ]
    wb_rels = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">',
    ]
    for i, (sname, _) in enumerate(clean_sheets, start=1):
        wb_parts.append(f'<sheet name="{escape(sname)}" sheetId="{i}" r:id="rId{i}"/>')
        wb_rels.append(
            f'<Relationship Id="rId{i}" '
            'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
            f'Target="worksheets/sheet{i}.xml"/>'
        )
    wb_rels.append(
        f'<Relationship Id="rId{len(clean_sheets) + 1}" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
        'Target="styles.xml"/>'
    )
    wb_parts.append("</sheets></workbook>")
    wb_rels.append("</Relationships>")

    with zipfile.ZipFile(xlsx_path, "w", compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", "".join(content_types))
        z.writestr("_rels/.rels", rels_root)
        z.writestr("xl/workbook.xml", "".join(wb_parts))
        z.writestr("xl/_rels/workbook.xml.rels", "".join(wb_rels))
        z.writestr("xl/styles.xml", build_styles_xml())
        for i, (_, rows) in enumerate(clean_sheets, start=1):
            z.writestr(f"xl/worksheets/sheet{i}.xml", build_sheet_xml(rows))
    print(f"[ OK ] Exported {os.path.basename(xlsx_path)} ({len(clean_sheets)} sheets)")


def read_tsv_filtered(fname: str, filter_fn=None) -> list[list[str]]:
    path = os.path.join(PROC_DIR, fname)
    with open(path, "r", encoding="utf-8") as f:
        r = csv.reader(f, delimiter="\t")
        rows = list(r)
    if not rows:
        return rows
    hdr = rows[0]
    if filter_fn is None:
        return rows
    out = [hdr]
    for row in rows[1:]:
        rec = dict(zip(hdr, row))
        if filter_fn(rec):
            out.append(row)
    return out


def main() -> None:
    targets_upper = {"KLF2", "KLF4", "VEGFA", "NOS3", "CD34", "PECAM1", "DLL4", "NOTCH1", "ANGPT2", "ANGPT1", "ATF3", "ESM1", "CXCR4", "PGF", "UNC5B", "SOX17", "APLN"}

    # Table S1: Public Datasets Overview
    s1_rows = [
        ["Dataset_ID", "Database", "Species", "Tissue_or_Cell_Type", "Assay_Type", "Groups_and_Sample_Size", "Reference_Genome", "Biological_Role_in_Study", "Source_URL"],
        ["GSE289574", "NCBI GEO", "Homo sapiens", "Gastrocnemius skeletal muscle", "Total RNA-seq", "30 independent individuals (Control n=10, IC n=10, CLI n=10) + 10 paired IC-post follow-up samples (total 40 samples)", "GRCh38 / Ensembl", "Clinical PAD/CLI microvascular impairment; KLF2/KLF4 elevation and VEGFA suppression", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289574"],
        ["GSE324978", "NCBI GEO", "Rattus norvegicus", "Gastrocnemius & soleus skeletal muscle", "Poly(A) RNA-seq", "Sham Gastro (n=5), PAD Gastro (n=5), Sham Soleus (n=5), PAD Soleus (n=5)", "Rat Ref / Ensembl", "Cross-species rat hindlimb ischemia validation of Klf2/Klf4 upregulation", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE324978"],
        ["GSE287118", "NCBI GEO", "Homo sapiens", "Calf skeletal muscle", "Bulk RNA-seq (TPM)", "Control (n=24), PAD (n=32), PAD+CKD (n=14), CKD (n=16); total n=86", "GRCh38 / Ensembl", "Independent large-cohort validation of KLF2-KLF4 co-expression correlation", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287118"],
        ["GSE266589", "NCBI GEO", "Homo sapiens", "Human umbilical vein endothelial cells (HUVECs)", "Bulk RNA-seq", "Ad-GFP Control (n=3), Ad-SRSF1 Pro-angiogenic (n=3)", "GRCh38 / HGNC", "Pro-angiogenic endothelial activation repressing KLF2/KLF4 and elevating ATF3/ANGPT2/ANGPT1", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266589"],
        ["GSE152897", "NCBI GEO", "Homo sapiens", "Human pulmonary artery endothelial cells (PAECs)", "Bulk RNA-seq under LSS", "LSS + siControl (n=3), LSS + siKLF2/4 double knockdown (n=3)", "GRCh37 / Ensembl", "Loss-of-function perturbation linking KLF2/4 depletion to ANGPT2, DLL4, and sprouting angiogenesis gene programs", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152897"],
        ["GSE152889", "NCBI GEO", "Homo sapiens", "Human PAECs (siKLF2/4 vs siControl)", "ATAC-seq", "Union accessible chromatin peaks across siControl & siKLF2/4 (n=6)", "GRCh37 / hg19", "Accessible chromatin peaks across gene body ±25 kb at VEGFA, NOS3, CD34, DLL4, NOTCH1, and ANGPT2 loci", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152889"],
        ["GSE199832", "NCBI GEO", "Homo sapiens", "Human PAECs (siKLF2/4 vs siControl)", "H3K27ac HiChIP", "siControl (n=2), siKLF2/4 (n=2) pre-called differential H3K27ac chromatin loops", "GRCh37 / hg19", "3D H3K27ac-associated chromatin looping remodeling across gene body ±100 kb at VEGFA, CD34, DLL4, and NOTCH1 loci", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199832"],
        ["GSE195926", "NCBI GEO", "Mus musculus", "Primary heart and lung endothelial cells", "KLF2-FLAG & KLF4-FLAG ChIP-seq", "Heart & Lung K2-FLAG and K4-FLAG ChIP-seq narrowPeaks", "GRCm38 / mm10", "In vivo endothelial chromatin occupancy of KLF2 and KLF4 across gene body ±50 kb near Vegfa, Cd34, Dll4, and Notch1", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE195926"],
        ["MA1515.2 / MA0039.5", "JASPAR 2024 CORE & Ensembl REST", "Homo sapiens & Rattus norvegicus", "Target gene promoters (-2000 to +200 bp)", "TFBS PWM Scanning + Shuffled Null", "KLF2 (MA1515.2) & KLF4 (MA0039.5) on VEGFA/Vegfa, NOS3/Nos3, CD34/Cd34 (1,000 mononucleotide shuffles & 1,000 first-order Markov dinucleotide/CpG-approximating nulls)", "GRCh38/hg38 & GRCr8", "Putative cross-species KLF2/KLF4 promoter binding motifs with 1,000-permutation mononucleotide and first-order Markov dinucleotide/CpG-approximating null enrichment tests", "https://jaspar.elixir.no/matrix/MA1515.2/"],
    ]
    write_xlsx(os.path.join(SUPP_DIR, "Table_S1_Public_Datasets_Overview.xlsx"), [("Datasets_Summary", s1_rows)], "Table_S1")

    # Table S2: Ischemic Tissue DEGs & Enrichment
    s2_sheets = [
        ("GSE289574_Target_Group_Stats", read_tsv_filtered("GSE289574_target_group_stats.tsv")),
        ("GSE289574_CLI_vs_Ctrl_DEGs", read_tsv_filtered(
            "GSE289574_CLI_vs_Control_limma.tsv",
            lambda r: (is_number(r.get("P.Value")) and float(r["P.Value"]) < 0.05) or r.get("symbol", "").upper() in targets_upper
        )),
        ("GSE289574_Mixed_CLI_vs_IC", read_tsv_filtered(
            "GSE289574_limma_mixed_CLI_vs_IC.tsv",
            lambda r: (is_number(r.get("P.Value")) and float(r["P.Value"]) < 0.05) or r.get("symbol", "").upper() in targets_upper
        )),
        ("GSE289574_GSEA_GOBP", read_tsv_filtered(
            "GSE289574_CLI_GSEA_GOBP.tsv",
            lambda r: is_number(r.get("padj")) and float(r["padj"]) < 0.05
        )),
        ("GSE289574_ORA_Enrichment", read_tsv_filtered(
            "GSE289574_CLI_ORA_enrichment.tsv",
            lambda r: is_number(r.get("p.adjust")) and float(r["p.adjust"]) < 0.05
        )),
        ("GSE324978_Rat_PAD_Stats", read_tsv_filtered("GSE324978_rat_limb_ischemia_stats.tsv")),
        ("Core_Gene_Correlations", read_tsv_filtered("core_gene_correlations_tissue.tsv")),
        ("Partial_Gene_Correlations", read_tsv_filtered("core_gene_partial_correlations.tsv")),
        ("Subgroup_Gene_Correlations", read_tsv_filtered("core_gene_subgroup_correlations.tsv")),
    ]
    write_xlsx(os.path.join(SUPP_DIR, "Table_S2_Ischemic_Tissue_DEGs_Enrichment.xlsx"), s2_sheets, "Table_S2")

    # Table S3: EC KLF2/KLF4 DEGs & Enrichment
# Fix #14: ensure GO:0016525 is included in Table S3
    s3_sheets = [
        ("GSE266589_DESeq2_DEGs", read_tsv_filtered(
            "GSE266589_DESeq2_results.tsv",
            lambda r: (is_number(r.get("pvalue")) and float(r["pvalue"]) < 0.05) or r.get("symbol", "").upper() in targets_upper
        )),
        ("GSE152897_siKLF_DESeq2_DEGs", read_tsv_filtered(
            "GSE152897_DESeq2_results.tsv",
            lambda r: (is_number(r.get("pvalue")) and float(r["pvalue"]) < 0.05) or r.get("symbol", "").upper() in targets_upper
        )),
        ("GSE152897_UP_ORA_GOBP", read_tsv_filtered(
            "GSE152897_siKLF_ORA_UP_GOBP.tsv",
            lambda r: is_number(r.get("p.adjust")) and float(r["p.adjust"]) < 0.05
        )),
        ("GSE152897_GSEA_GOBP", read_tsv_filtered(
            "GSE152897_siKLF_GSEA_GOBP.tsv",
            lambda r: (is_number(r.get("padj")) and float(r["padj"]) < 0.05) or r.get("GO_ID") == "GO:0016525"
        )),
    ]
    write_xlsx(os.path.join(SUPP_DIR, "Table_S3_EC_KLF2_KLF4_DEGs_GSEA.xlsx"), s3_sheets, "Table_S3")

    # Table S4: Chromatin & JASPAR Motifs
    s4_sheets = [
        ("JASPAR_Shuffled_Null_Test", read_tsv_filtered("JASPAR_promoter_shuffled_null.tsv")),
        ("JASPAR_Promoters_Hg38_GRCr8", read_tsv_filtered("JASPAR_promoter_binding_sites.tsv")),
        ("GSE152889_ATAC_Peaks_hg19", read_tsv_filtered("chromatin_ATAC_peaks_hg19.tsv")),
        ("GSE199832_HiChIP_Loops_hg19", read_tsv_filtered("chromatin_HiChIP_loops_hg19.tsv")),
        ("GSE195926_ChIP_Peaks_mm10", read_tsv_filtered("chromatin_ChIP_peaks_mm10.tsv")),
    ]
    write_xlsx(os.path.join(SUPP_DIR, "Table_S4_Chromatin_And_JASPAR_Motifs.xlsx"), s4_sheets, "Table_S4")
    print("\n=== Step 06 completed successfully! ===")


if __name__ == "__main__":
    main()
