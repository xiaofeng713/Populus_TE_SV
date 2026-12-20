"""Set PDF/PNG physical print sizes after draw.R; does not redraw content."""
from pathlib import Path
from pypdf import PdfReader,PdfWriter
from PIL import Image
import os,struct,zlib
base=Path(os.environ.get("FIG4_BUILD",str(Path(__file__).resolve().parent/"rebuild")))
for name,h in [('Figure4',295),('Supplement_Figure4_material_matrix',287)]:
    pdf=base/(name+'.pdf'); w=PdfWriter(clone_from=pdf);page=w.pages[0]
    factor=(210*72/25.4)/float(page.mediabox.width)
    if abs(factor-1)>1e-7:
        page.scale_by(factor);temp=pdf.with_suffix('.tmp.pdf');w.write(temp);os.replace(temp,pdf)
    mb=PdfReader(pdf).pages[0].mediabox
    assert abs(float(mb.width)*25.4/72-210)<0.001 and abs(float(mb.height)*25.4/72-h)<0.001
    png=base/(name+'.png');im=Image.open(png)
    assert im.size==(3150,h*15)
    im.close();a=png.read_bytes();buf=bytearray(a[:8]);pos=8
    phy=b'pHYs'+struct.pack('>IIB',15000,15000,1)
    while pos<len(a):
        n=struct.unpack('>I',a[pos:pos+4])[0];k=a[pos+4:pos+8];end=pos+n+12
        if k!=b'pHYs':buf.extend(a[pos:end])
        if k==b'IHDR':buf.extend(struct.pack('>I',9)+phy+struct.pack('>I',zlib.crc32(phy)&0xffffffff))
        pos=end
    png.write_bytes(buf)
    assert abs(Image.open(png).info['dpi'][0]-381)<.01
    print(name,210,h)
