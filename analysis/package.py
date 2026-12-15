"""Validate and package the complete local review edition, without any network access."""
from html.parser import HTMLParser
from pathlib import Path
import hashlib,re,sys,posixpath,io,os
from urllib.parse import urlsplit,unquote
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED
ROOT=Path(__file__).resolve().parents[1]

class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids=set()
        self.links=[]
    def handle_starttag(self,tag,attrs):
        attrs=dict(attrs)
        if 'id' in attrs:
            if attrs['id'] in self.ids: raise ValueError('Duplicate id '+attrs['id'])
            self.ids.add(attrs['id'])
        for attr in ['href','src']:
            if attr in attrs and attrs[attr]:
                self.links.append(attrs[attr])

def collect():
    files={}
    dirs={'models','history','experiment','analysis','data','notes','output','assets','papers','tests','origins','conformal-phases'}
    for p in ROOT.rglob('*'):
        rel=p.relative_to(ROOT)
        if p.is_symlink() or not p.is_file() or any(k in ['.git','.serena','.venv','tmp','__pycache__','node_modules','.DS_Store'] for k in rel.parts):continue
        if len(rel.parts)==1 and p.suffix not in {'.html','.md'} and p.name not in ['.gitignore','.nojekyll','.gitattributes']:continue
        if len(rel.parts)>1 and rel.parts[0] not in dirs:continue
        if p.suffix in ['.pyc','.log','.tmp']:continue
        if p.name.startswith('.') and p.name not in ('.gitignore','.nojekyll','.gitattributes'):raise ValueError(rel)
        files[rel.as_posix()]=p.read_bytes()
    return files

def check(files):
    ids={};links={};errors=set()
    for n,b in files.items():
        if n.endswith(('.js','.html','.md','.py','.cpp','.json','.css','.typ')):
            s=b.decode()
            if str(Path.home())+'/' in s or re.search(r'BEGIN [A-Z ]*PRIVATE KEY|gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[a-zA-Z0-9_]{30,}',s):errors.add('Private path or token in '+n)
        if n.endswith('.html'):
            page=Links()
            try:page.feed(s)
            except Exception as err:raise ValueError(n,err)
            ids[n]=page.ids;links[n]=page.links
        elif n.endswith('.md'):
            links[n]=re.findall(r'\]\(((?:\.\.?/)*[\w/.+-]+\.[a-zA-Z0-9]{1,9}(?:#[^\s)]*)?)\)',s)
            links[n]+=re.findall(r'(?:href|src)="((?:\.\.?/)*[\w/.+-]+\.[a-zA-Z0-9]{1,9}(?:#[^"]*)?)"',s)
        elif n.endswith('.css'):
            links[n]=re.findall(r'url\([\'"]?([^\s\'")]+)',s)
    count=0
    for n,refs in links.items():
        for ref in refs:
            url=urlsplit(ref)
            if url.scheme in ('https','http','data','mailto','tel'):continue
            target=posixpath.normpath(posixpath.join(posixpath.dirname(n),unquote(url.path))) if url.path else n
            if target in files and target in ids and url.fragment and b'data-moved-to="' in files[target]:
                target=re.search(rb'data-moved-to="([^"]+)"',files[target])[1].decode()
            if target not in files or (url.fragment and target in ids and unquote(url.fragment) not in ids[target]):
                errors.add(n+' -> '+ref)
            count+=1
    if errors:
        print('\n'.join(sorted(errors)));raise SystemExit(f'{len(errors)} errors')
    print(f'{len(ids)} HTML pages, {count} internal links checked')
def seal(files):
    return ''.join(hashlib.sha256(b).hexdigest()+'  '+n+'\n' for n,b in sorted(files.items())).encode()
def main():
    files=collect()
    supplemental=ROOT/'stress-data.zip'
    extra={'stress-data.zip':supplemental.read_bytes()} if supplemental.exists() else {}
    check({**files,**extra,'materials.zip':b''})
    if '--check' in sys.argv:return
    dist=files.copy()
    for n,b in files.items():
        if n in ('README.md','README.ru.md'):
            # Preserve clickable GitHub Pages links in the repo and relative targets offline.
            dist[n]=b.replace(b'https://mrmerovingian.github.io/tau-branch/',b'')
        if n.endswith('.html') and (b'materials.zip"' in b or b'stress-data.zip"' in b):
            ru=n.endswith('.ru.html')
            s=b.decode()
            if n.startswith(('index.','library.','atlas.','threshold.')):
                s=re.sub(r'<a href="(?:materials|stress-data)\.zip">.*?</a>','',s)
            else:
                relative=posixpath.relpath('library.ru.html' if ru else 'library.html',posixpath.dirname(n) or '.')
                def local_link(match):
                    button='class="button download"' in match[0]
                    cls=' class="button download"' if button else ''
                    label=('Архив' if button else 'Библиотека') if ru else ('Archive' if button else 'Library')
                    return f'<a{cls} href="{relative}">{label} ↗</a>'
                s=re.sub(r'<a\b[^>]*href="(?:\.\./)*materials\.zip"[^>]*>.*?</a>',local_link,s,flags=re.S)
            dist[n]=s.encode()
    check(dist)
    dist['SHA256SUMS']=seal(dist)
    target=ROOT/'materials.zip'
    tmp=target.with_suffix('.zip.tmp')
    with ZipFile(tmp,'w') as archive:
        for n,b in sorted(dist.items()):
            i=ZipInfo('tau-branch/'+n,(2026,12,15,0,0,0))
            i.external_attr=0o100644<<16
            archive.writestr(i,b,compress_type=ZIP_DEFLATED)
    with ZipFile(tmp) as archive:
        assert archive.testzip() is None
        for n,b in dist.items():assert archive.read('tau-branch/'+n)==b
    os.replace(tmp,target)
    files.update(extra)
    files['materials.zip']=target.read_bytes()
    (ROOT/'SHA256SUMS').write_bytes(seal(files))
    print(len(dist),'archive entries,',target.stat().st_size,'bytes')
if __name__=='__main__':main()
