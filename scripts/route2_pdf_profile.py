"""Tag the vector Cairo output with the same sRGB profile as its JPEG pair."""
from io import BytesIO
from pathlib import Path
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ArrayObject, DecodedStreamObject, DictionaryObject, NameObject, NumberObject

def tag(path, jpeg=None):
    # The figure writer inserts a single ICC APP2 segment just after JFIF.
    data = (jpeg or path.with_suffix('.jpg')).read_bytes()
    offset = 4 + int.from_bytes(data[4:6], 'big')
    assert data[offset:offset+2] == b'\xff\xe2'
    size = int.from_bytes(data[offset+2:offset+4], 'big')
    segment = data[offset+4:offset+2+size]
    assert segment.startswith(b'ICC_PROFILE\x00\x01\x01')
    profile = segment[14:]
    assert profile[16:20] == b'RGB ' and len(profile)==int.from_bytes(profile[:4], 'big')
    reader = PdfReader(BytesIO(path.read_bytes()))
    writer = PdfWriter(clone_from=reader)
    writer.pdf_header = '%PDF-1.7'
    writer.metadata = None
    assert len(writer.pages)==1
    stream = DecodedStreamObject()
    stream.set_data(profile)
    stream[NameObject('/N')] = NumberObject(3)
    stream[NameObject('/Alternate')] = NameObject('/DeviceRGB')
    resources = writer.pages[0]['/Resources']
    space = resources.setdefault(NameObject('/ColorSpace'), DictionaryObject()).get_object()
    space[NameObject('/DefaultRGB')] = ArrayObject([NameObject('/ICCBased'), writer._add_object(stream)])
    # Leave all drawing commands, fonts and page dimensions intact.
    output = BytesIO()
    writer.write(output)
    page = PdfReader(BytesIO(output.getvalue()), strict=True).pages[0]
    assert page.get_contents().get_data()==reader.pages[0].get_contents().get_data()
    path.write_bytes(output.getvalue())

if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("files",nargs="+",type=Path)
    cli.add_argument("--jpeg",type=Path)
    args=cli.parse_args()
    if args.jpeg and len(args.files)!=1:
        cli.error("--jpeg requires exactly one PDF")
    for name in args.files:
        tag(name,args.jpeg)
