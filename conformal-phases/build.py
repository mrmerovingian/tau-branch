"""Build both language editions with pinned Python packages. No network needed."""
from pathlib import Path
import typst
from pypdf import PdfReader

root = Path(__file__).resolve().parent
target = root/'output'/'pdf'
target.mkdir(parents=True,exist_ok=True)
for lang in ('ru','en'):
    data = typst.compile(str(root/'article.typ'),root=str(root),sys_inputs={'lang':lang},timestamp=0)
    path=target/f'conformal-phases.{lang}.pdf'
    path.write_bytes(data)
    pdf=PdfReader(path)
    print('Built',path.name,len(pdf.pages),'pages')

# Bundle the two Typst files together so the printed equations rebuild offline.
from zipfile import ZipFile, ZIP_DEFLATED, ZipInfo
with ZipFile(root/'sources.zip','w') as archive:
    for name in ('article.typ','endpoint.typ','integral.pdf','integral.svg',
                 'figure.py','requirements.txt','build.py'):
        info=ZipInfo(name,(2026,12,14,0,0,0))
        info.external_attr=0o100644<<16
        archive.writestr(info,(root/name).read_bytes(),compress_type=ZIP_DEFLATED)
