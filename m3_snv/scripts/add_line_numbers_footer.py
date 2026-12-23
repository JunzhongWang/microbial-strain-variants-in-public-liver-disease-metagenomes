#!/usr/bin/env python3
"""Add continuous line numbers (manuscript margins) and a "Page X of Y" footer
to a .docx produced by the md->html->docx pipeline.

Usage: add_line_numbers_footer.py IN.docx OUT.docx [--no-line-numbers]
"""
import re
import shutil
import sys
import zipfile

FOOTER_TYPE = "http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer"
FOOTER_CT = "application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"

FOOTER_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:ftr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:p><w:pPr><w:jc w:val="center"/><w:spacing w:before="0" w:after="0"/></w:pPr><w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman"/><w:sz w:val="20"/></w:rPr><w:t xml:space="preserve">Page </w:t></w:r><w:fldSimple w:instr=" PAGE "><w:r><w:rPr><w:sz w:val="20"/></w:rPr><w:t>1</w:t></w:r></w:fldSimple><w:r><w:rPr><w:sz w:val="20"/></w:rPr><w:t xml:space="preserve"> of </w:t></w:r><w:fldSimple w:instr=" NUMPAGES "><w:r><w:rPr><w:sz w:val="20"/></w:rPr><w:t>1</w:t></w:r></w:fldSimple></w:p></w:ftr>"""


def build_sectpr(line_numbers: bool) -> str:
    ln = '<w:lnNumType w:countBy="1" w:restart="continuous" w:distance="360"/>' if line_numbers else ""
    return (
        '<w:sectPr><w:footerReference w:type="default" r:id="rIdFtr1"/>'
        '<w:pgSz w:w="12240" w:h="15840"/>'
        '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" '
        'w:header="720" w:footer="720" w:gutter="0"/>'
        + ln
        + '<w:cols w:space="720"/>'
        '<w:docGrid w:linePitch="360"/></w:sectPr>'
    )


def main():
    src, dst = sys.argv[1], sys.argv[2]
    line_numbers = "--no-line-numbers" not in sys.argv
    zin = zipfile.ZipFile(src)
    names = zin.namelist()
    data = {n: zin.read(n) for n in names}
    zin.close()

    # --- document.xml: replace the (empty) sectPr with a real one
    doc = data["word/document.xml"].decode("utf-8")
    if "<w:sectPr" in doc:
        doc_new, n = re.subn(r"<w:sectPr(?:\s[^>]*)?/>|<w:sectPr(?:\s[^>]*)?>.*?</w:sectPr>", build_sectpr(line_numbers), doc, count=1, flags=re.S)
    else:
        doc_new, n = re.subn(r"</w:body>\s*</w:document>", build_sectpr(line_numbers) + "</w:body></w:document>", doc, count=1)
    assert n == 1, "sectPr insertion failed"
    # make Word update PAGE / NUMPAGES fields
    data["word/document.xml"] = doc_new.encode("utf-8")

    # --- settings.xml: updateFields
    st = data["word/settings.xml"].decode("utf-8")
    if "updateFields" not in st:
        st = re.sub(r"(<w:settings[^>]*>)", r'\1<w:updateFields w:val="true"/>', st, count=1)
    data["word/settings.xml"] = st.encode("utf-8")

    # --- relationships
    rels = data["word/_rels/document.xml.rels"].decode("utf-8")
    ids = re.findall(r'Id="rId(\d+)"', rels)
    new_id_num = max(int(i) for i in ids) + 1
    new_rid = f"rId{new_id_num}"
    if 'Target="footer1.xml"' not in rels:
        rels = rels.replace(
            "</Relationships>",
            f'<Relationship Id="{new_rid}" Type="{FOOTER_TYPE}" Target="footer1.xml" /></Relationships>',
        )
    else:
        m = re.search(r'Id="(rId\d+)"[^>]*Target="footer1\.xml"', rels)
        new_rid = m.group(1)
    data["word/_rels/document.xml.rels"] = rels.encode("utf-8")
    # keep document's r:id consistent with what we just reserved
    if f'w:type="default" r:id="{new_rid}"' not in data["word/document.xml"].decode("utf-8"):
        d2 = data["word/document.xml"].decode("utf-8").replace('w:type="default" r:id="rIdFtr1"', f'w:type="default" r:id="{new_rid}"')
        data["word/document.xml"] = d2.encode("utf-8")

    # --- content types
    ct = data["[Content_Types].xml"].decode("utf-8")
    if "/word/footer1.xml" not in ct:
        ct = ct.replace("</Types>", f'<Override PartName="/word/footer1.xml" ContentType="{FOOTER_CT}"/></Types>')
    data["[Content_Types].xml"] = ct.encode("utf-8")

    data["word/footer1.xml"] = FOOTER_XML.encode("utf-8")

    order = [n for n in names if n in data] + [n for n in data if n not in names]
    with zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as zout:
        for n in order:
            zout.writestr(n, data[n])
    print("written", dst, "line_numbers=", line_numbers, "footer rId=", new_rid)


if __name__ == "__main__":
    main()
