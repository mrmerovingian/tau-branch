"""Run analytic identity checks, rebuild the paper and validate the local edition."""
import hashlib
import re
import subprocess
import sys
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urlsplit
from pypdf import PdfReader

root=Path(__file__).resolve().parent

class Links(HTMLParser):
    def handle_starttag(self, tag, attrs):
        for key, value in attrs:
            if key in ('href', 'src'):
                check_link(value)

def check_link(target):
    url=urlsplit(target)
    if url.scheme=='https':
        return
    assert not url.scheme and not url.netloc
    name=(root/url.path).resolve()
    assert (name.is_relative_to(root) or target in ('../index.html','../index.ru.html')) and name.is_file(), target

def run(name):
    subprocess.run([sys.executable, '-B', str(root/name)], cwd=root, check=True)

def audit():
    if not __debug__: raise RuntimeError('Run without -O.')
    for test in sorted((root/'tests').glob('check_*.py')):
        run(test)
    run('build.py')
    for lang,suffix in (('ru','.ru'),('en','')):
        Links().feed((root/f'index{suffix}.html').read_text(encoding='utf8'))
        for url in re.findall(r'\]\(([^)]+)\)',(root/f'README{suffix}.md').read_text(encoding='utf8')):
            check_link(url)
        file=root/f'output/pdf/conformal-phases.{lang}.pdf'
        doc=PdfReader(file)
        assert len(doc.pages)==17
        links=[]
        for i,page in enumerate(doc.pages,1):
            txt=page.extract_text()
            assert len(txt)>800 and '\ufffd' not in txt
            targets={a.get_object()['/A']['/URI'] for a in page['/Annots'] if '/A' in a.get_object()}
            targets.remove('https://github.com/mrmerovingian/tau-branch')
            assert all(url.startswith('https:') for url in targets)
            links.append(targets)
        assert len(links[-1])==11,links[-1]
        print(lang,len(doc.pages),'pages, 11 bibliographic links, local links OK')
        print(file.name,hashlib.sha256(file.read_bytes()).hexdigest())

if __name__=='__main__':
    audit()
