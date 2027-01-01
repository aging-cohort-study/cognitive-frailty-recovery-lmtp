"""Verify unmodified JPEG pixels and clean document-level PDF metadata."""

import argparse
from io import BytesIO
from pathlib import Path

import pymupdf
from PIL import Image, ImageCms


def verify_jpeg(path):
    """Validate marker structure, density and the single Little CMS sRGB profile."""
    with Image.open(path) as im:
        assert im.format == "JPEG" and im.mode == "RGB"
        assert abs(im.width - 2833) <= 3 and im.info["dpi"] == (400, 400)
        assert not im.getexif() and not im.info.get("comment")
        extra = [k for k, _ in im.applist]
        assert extra == ["APP0", "APP2"], (path, extra)
        assert im.applist[0][1].startswith(b"JFIF\0")
        profile = im.info["icc_profile"]
        assert im.applist[1][1] == b"ICC_PROFILE\0\1\1" + profile
        assert profile[4:8] == b"lcms" and profile[16:20] == b"RGB "
        assert len(profile) == int.from_bytes(profile[:4], "big")
        desc = ImageCms.getProfileDescription(ImageCms.ImageCmsProfile(BytesIO(profile)))
        assert "srgb" in desc.lower()
        im.load()
    return profile


def set_colour(doc, profile):
    """Use the same ICC profile in the PDF output intent and the RGB colour space."""
    assert len(doc) == 1
    ref = doc.get_new_xref()
    doc.update_object(ref, "<< /N 3 /Alternate /DeviceRGB >>")
    doc.update_stream(ref, profile)
    intent = doc.get_new_xref()
    doc.update_object(intent, f"""<< /Type /OutputIntent /S /GTS_PDFA1
        /OutputConditionIdentifier (sRGB) /Info (sRGB)
        /DestOutputProfile {ref} 0 R >>""")
    doc.xref_set_key(doc.pdf_catalog(), "OutputIntents", f"[{intent} 0 R]")
    page = doc[0]
    kind, res = doc.xref_get_key(page.xref, "Resources")
    resources, key = (int(res.split()[0]), "") if kind == "xref" else (page.xref, "Resources/")
    doc.xref_set_key(resources, key + "ColorSpace/DefaultRGB", f"[/ICCBased {ref} 0 R]")


def clean_pdf(path, jpeg=None):
    """Clean in place. An optional JPEG is the paired artwork, never a replacement page."""
    path = Path(path)
    with pymupdf.open(path) as doc:
        before = [page.read_contents() for page in doc]
        if jpeg is not None:
            set_colour(doc, verify_jpeg(jpeg))
        doc.set_metadata({})
        doc.del_xml_metadata()
        doc.xref_set_key(-1, "Info", "null")
        # Newly assembled documents can also have a direct information
        # dictionary on the catalogue, separate from the trailer.
        if doc.xref_get_key(doc.pdf_catalog(), "Info")[0] != "null":
            doc.xref_set_key(doc.pdf_catalog(), "Info", "null")
        doc.xref_set_key(doc.pdf_catalog(), "Metadata", "null")
        for i in range(1, doc.xref_length()):
            if doc.xref_get_key(i, "Metadata")[0] != "null":
                doc.xref_set_key(i, "Metadata", "null")
        clean = doc.tobytes(garbage=4, deflate=True, no_new_id=True)
    with pymupdf.open(stream=clean, filetype="pdf") as doc:
        assert doc.xref_get_key(-1, "Info")[0] == "null" and not doc.get_xml_metadata()
        assert doc.xref_get_key(doc.pdf_catalog(), "Info")[0] == "null"
        assert all(not doc.metadata[k] for k in (
            "creator", "producer", "creationDate", "modDate", "title", "author"))
        assert before == [page.read_contents() for page in doc]
        if jpeg is not None:
            assert len(doc) == 1 and len(doc[0].get_text()) > 50
            assert doc[0].rect.width == 510
            page = doc[0]
            assert all(5 <= x0 < x1 <= page.rect.width - 5 and
                       5 <= y0 < y1 <= page.rect.height - 5
                       for x0, y0, x1, y1, *_ in page.get_text("words"))
            assert doc.xref_get_key(doc.pdf_catalog(), "OutputIntents")[0] == "array"
    path.write_bytes(clean)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path)
    parser.add_argument("--jpeg", type=Path)
    args = parser.parse_args()
    if args.jpeg and len(args.files) != 1:
        parser.error("--jpeg requires exactly one PDF")
    for name in args.files:
        clean_pdf(name, args.jpeg)
