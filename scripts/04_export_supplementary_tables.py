#!/usr/bin/env python3
"""
Step 4: Export cleanly formatted borderless, fill-free black-and-white
Supplementary Tables (Table S1-S2 .xlsx) using pure Python stdlib OOXML
generation, plus UTF-8 CSV backups.
"""

import csv
import glob
import os
import zipfile
from xml.sax.saxutils import escape

BASE_DIR = "."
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
    for row in rows[:500]:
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
                parts.append(f'<c r="{ref}" t="inlineStr" s="1"><is><t>{escape(val)}</t></is></c>')
            else:
                if is_number(val):
                    parts.append(f'<c r="{ref}" s="2"><v>{escape(val)}</v></c>')
                else:
                    parts.append(f'<c r="{ref}" t="inlineStr" s="2"><is><t>{escape(val)}</t></is></c>')
        parts.append("</row>")
    parts.append("</sheetData></worksheet>")
    return "".join(parts)


def write_xlsx(xlsx_path: str, sheets: list[tuple[str, list[list[str]]]], csv_prefix: str) -> None:
    clean_sheets = []
    for name, rows in sheets:
        if len(name) > 31:
            raise ValueError(f"Sheet name exceeds 31 chars: {name}")
        clean_sheets.append((name, rows))
        csv_path = os.path.join(CSV_DIR, f"{csv_prefix}_{name}.csv")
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
    for old_csv in glob.glob(os.path.join(CSV_DIR, "*.csv")):
        os.remove(old_csv)

    targets_upper = {"KLF2", "KLF4", "VEGFA", "NOS3", "CD34", "PECAM1", "DLL4", "NOTCH1", "ANGPT2", "ANGPT1", "FOS", "FOSB", "EPAS1", "FLT1", "NRP1", "PPARGC1A"}

    # Table S1: Retained Public Transcriptomic Datasets Overview
    s1_rows = [
        ["Dataset_ID", "Database", "Species", "Tissue_or_Target", "Assay_Type", "Groups_and_Sample_Size", "Reference_Genome", "Primary_Analysis_and_Role", "Source_URL"],
        ["GSE289574", "NCBI GEO", "Homo sapiens", "Gastrocnemius skeletal muscle", "RiboFree Total RNA-seq (GEO normalized CPM-scale matrix)", "30 independent individuals (Control n=10, IC n=10, CLI n=10) + 10 paired IC-post follow-up samples (total 40 samples)", "GRCh38 / Ensembl", "Consistent RLE secondary reanalysis + blocked limma-trend + correlation-aware CAMERA/fry; VEGFA suppression, KLF2/KLF4 trends, vascular/shear pathway shifts, and co-expression", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289574"],
        ["GSE324978", "NCBI GEO", "Rattus norvegicus", "Gastrocnemius & soleus skeletal muscle", "Poly(A) RNA-seq (raw counts & FPKM)", "Sham Gastro (n=5), PAD Gastro (n=5), Sham Soleus (n=5), PAD Soleus (n=5)", "Rat Ref / Ensembl", "Parallel rat hindlimb ischemia DESeq2 reanalysis (soleus Klf4 and Cd34 upregulation; Klf2 NS)", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE324978"],
        ["GSE287118", "NCBI GEO", "Homo sapiens", "Calf skeletal muscle", "Bulk RNA-seq (TPM)", "Control (n=24), PAD (n=32), PAD+CKD (n=14), CKD (n=16); total n=86", "GRCh38 / Ensembl", "Independent large-cohort validation of KLF2-KLF4 and CD34-PECAM1 co-expression and rank partial correlations", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287118"],
    ]
    write_xlsx(os.path.join(SUPP_DIR, "Table_S1_Public_Datasets_Overview.xlsx"), [("Datasets_Summary", s1_rows)], "Table_S1")

    # Table S2: Ischemic Tissue DEGs, CAMERA/fry, M2 Sensitivities & Correlations
    s2_sheets = [
        ("GSE289574_Target_Group_Stats", read_tsv_filtered("GSE289574_target_group_stats.tsv")),
        ("GSE289574_RLE_CLI_vs_Ctrl_DEGs", read_tsv_filtered(
            "GSE289574_RLE_CLI_vs_Control_limma.tsv",
            lambda r: (is_number(r.get("adj.P.Val")) and float(r["adj.P.Val"]) < 0.05) or r.get("symbol", "").upper() in targets_upper
        )),
        ("GSE289574_RLE_CLI_vs_IC_DEGs", read_tsv_filtered(
            "GSE289574_RLE_CLI_vs_IC_limma.tsv",
            lambda r: (is_number(r.get("adj.P.Val")) and float(r["adj.P.Val"]) < 0.05) or r.get("symbol", "").upper() in targets_upper
        )),
        ("GSE289574_CAMERA_Fry_GOBP", read_tsv_filtered("GSE289574_CAMERA_Fry_GOBP.tsv")),
        ("GSE289574_M2_Sensitivities", read_tsv_filtered("GSE289574_M2_Normalization_Sex_Sensitivity.tsv")),
        ("GSE289574_InferredSex_Audit", read_tsv_filtered("GSE289574_inferred_sex_audit.tsv")),
        ("GSE289574_Secondary_ORA", read_tsv_filtered(
            "GSE289574_CLI_ORA_enrichment.tsv",
            lambda r: is_number(r.get("p.adjust")) and float(r["p.adjust"]) < 0.05
        )),
        ("GSE324978_Rat_PAD_Stats", read_tsv_filtered("GSE324978_rat_limb_ischemia_stats.tsv")),
        ("Core_Gene_Correlations", read_tsv_filtered("core_gene_correlations_tissue.tsv")),
        ("Partial_Gene_Correlations", read_tsv_filtered("core_gene_partial_correlations.tsv")),
        ("Subgroup_Gene_Correlations", read_tsv_filtered("core_gene_subgroup_correlations.tsv")),
    ]
    write_xlsx(os.path.join(SUPP_DIR, "Table_S2_Ischemic_Tissue_DEGs_Enrichment.xlsx"), s2_sheets, "Table_S2")

    print("\n=== Step 04 (Table S1-S2 export) completed successfully! ===")


if __name__ == "__main__":
    main()
