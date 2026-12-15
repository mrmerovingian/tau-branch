"""Public citations from the edition. No HTTP requests or private session data."""
from collections import defaultdict
from html import escape
from html.parser import HTMLParser
import csv, json
import re
from urllib.parse import urlsplit

class Anchors(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links=[]
        self.href=None
    def handle_starttag(self,tag,attrs):
        if tag=='a':
            self.href=dict(attrs).get('href')
            self.parts=[]
    def handle_data(self,content):
        if self.href:
            self.parts.append(content)
    def handle_endtag(self,tag):
        if tag=='a' and self.href:
            self.links.append((self.href,''.join(self.parts)))
            self.href=None

def data_links(value):
    if isinstance(value,(list,dict)):
        for item in value.values() if isinstance(value,dict) else value:
            yield from data_links(item)
    elif isinstance(value,str) and re.fullmatch(r'https?://[^"<>\s{}]+',value):
        yield value, ''

def references(root):
    result=defaultdict(lambda:defaultdict(set))
    for file in sorted(root.rglob('*')):
        path=file.relative_to(root)
        if file.suffix not in ('.html','.md','.typ','.csv','.json') or {'tmp','.git','.serena','node_modules'} & set(path.parts):continue
        if path.as_posix() in ('sources.html','sources.ru.html'):continue
        if file.suffix in ('.csv','.json'):
            if path.parts[0] not in ('data','experiment'):continue
            if file.suffix=='.json':
                links=list(data_links(json.loads(file.read_text())))
            else:
                links=[]
                with file.open(newline='') as f:
                    for row in csv.reader(f):
                        links.extend((u,'') for u in row if u.startswith(('https://','http://')) and re.fullmatch(r'https?://[^"<>\s{}]+',u))
        else:
            body=file.read_text()
        if file.suffix=='.html':
            parser=Anchors()
            parser.feed(body)
            links=parser.links
        elif file.suffix in ('.md','.typ'):
            links=[(url.replace('&amp;','&'),title) for title,url in re.findall(r'\[([^\]\n]*)\]\((https?://(?:[^\s()]|\([^()]*\))+)\)',body)]
            links += [(url.replace('&amp;','&'),'') for url in re.findall(r'(?:<|#link\(")(https?://[^\s<>"]+)(?:>|")',body)]
            links += [(url.rstrip('.,;').replace('&amp;','&'),'') for url in re.findall(r'(?<![("=<>])(https?://[^\s"<>\x60\])]+)',body)]
        for url,title in links:
            u=urlsplit(url.strip())
            if u.scheme not in ('http','https') or not u.netloc:continue
            if u.netloc=='mrmerovingian.github.io' or url.startswith('https://github.com/mrmerovingian'):continue
            assert not u.username and not u.password
            title=' '.join(title.strip(' ↗→').split())
            if title.startswith('http'):title=''
            result[url][path.as_posix()].add(title[:160])
    return result

def index(entries,t,suffix):
    groups=[(t('Граница R2','Radius bound R2'),[]),(t('Эксперименты','Experiments'),[]),(t('Другие работы','Other papers'),[]),(t('Данные и обзоры','Data and surveys'),[])]
    key_works={
        '1008.0524': 'J. D. E. Grant · Areas and volumes for null cones',
        '2005.03434': 'J. L. Costa · '+t('Образование захваченных поверхностей при Λ > 0','Formation of trapped surfaces with positive Λ'),
        '9712029': 'Maeda, Koike, Narita & Ishibashi · '+t('Граница энтропии в асимптотике де Ситтера','Entropy bound in asymptotically de Sitter spacetime'),
        '1805.09339': 'Y. Nomura & G. N. Remmen · Area Law Unification and the Holographic Event Horizon',
        '1407.6995': 'T. Kovachy et al. · Matter wave lensing to picokelvin temperatures',
        '2507.12995': 'M. L. Mattana et al. · Trap-to-trap free falls with an optically levitated nanoparticle',
        '1807.06209': 'Planck Collaboration · Planck 2018 results VI. Cosmological parameters'}
    for url,refs in entries.items():
        host=urlsplit(url).netloc
        name=url.replace('https://','').replace('http://','')
        if any(p.startswith(('experiment/referee/','experiment/review/ray','r2.','notes/affine')) for p in refs):group=0
        elif any(p.startswith(('experiment/','index.')) for p in refs):group=1
        elif host in ('arxiv.org','doi.org','journals.aps.org','www.nature.com','link.springer.com','academic.oup.com','www.numdam.org') or '.pdf' in url:group=2
        else:group=3
        default=t('.ru.html','.html')
        def rank(p):
            same=p.endswith(default) and (default!='.html' or not p.endswith('.ru.html'))
            return (not same,not p.startswith('experiment/'),not p.endswith('.html'),len(p),p)
        key=min(refs,key=rank)
        labels={label for values in refs.values() for label in values if label}
        def score(label):
            cyr=bool(re.search('[а-яА-Я]',label))
            return (len(label)>9,cyr==t(True,False),len(label),label)
        title=max(labels,key=score) if labels else host
        if url.startswith('https://academic.oup.com/book/2256/chapter-abstract/142355317'):title=t('Ханс Рингстрём · глава 23','Hans Ringström · Chapter 23')
        if not t(True,False) and re.search('[а-яА-Я]',title):
            title=next((v for v in sorted(labels,key=score,reverse=True) if not re.search('[а-яА-Я]',v) and len(v)>5),host)
        if title==host and host=='arxiv.org':title='arXiv · '+re.sub('^(abs|pdf|html)/','',urlsplit(url).path.lstrip('/'))
        if title==host and host=='doi.org':title='DOI · '+urlsplit(url).path[1:]
        if title==host and 'irsa' in host:title='NASA/IPAC · WISE'
        if title==host and host=='james.as.arizona.edu':title='Steward Observatory'
        if host=='arxiv.org':
            title=next((label for ident,label in key_works.items() if ident in url),title)
        aliases=' '.join([title,*sorted(labels)])
        haystack=' '.join([name,aliases,*sorted(refs)])
        row=f'<div class="citation" data-entry="{escape(haystack)}"><a href="{escape(url)}">{escape(title)} ↗<span>{escape(name)}</span></a>'
        row+=f'<a href="{escape(key)}" class="where">{escape(key)} →</a></div>'
        priority=next((i for i,w in enumerate(('1008.0524','2005.03434','9712029','1805.09339','9309004','9408002','p04-s.pdf','ssc-n-835.pdf','2507.12995','1407.6995','1807.06209')) if w in url),99)
        groups[group][1].append(((priority,name),row))
    return [(name,len(items),''.join(row for _,row in sorted(items))) for name,items in groups if items]
