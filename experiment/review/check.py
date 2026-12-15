"""Offline integrity checks for rendered pages. Python 3.9+, no dependencies."""
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import urlsplit, unquote
import re
from xml.etree.ElementTree import fromstring

class Report(HTMLParser):
    def __init__(self):
        super().__init__()
        self.refs=[]
        self.current=[]
        self.headings=0
    def handle_starttag(self,name,attrs):
        a=dict(attrs)
        if name=='a':
            self.refs.append(a['href'])
            if 'aria-current' in a:
                self.current.append(a['href'])
        if name=='h1':
            self.headings+=1
        assert name not in {'script','iframe','object','embed','link','img','merror'},name

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    pages=sorted(Path('.').glob('*.html'))
    assert len(pages)==9
    count=local=0
    literature=set()
    for file in pages:
        data=file.read_text()
        doc=Report()
        doc.feed(data)
        doc.close()
        assert doc.headings==1 and doc.current==[file.name],file
        assert 'MATHITEM' not in data and '$$' not in data
        expressions=re.findall(r'<math .*?</math>',data,re.S)
        assert expressions and len(expressions)==data.count('<math ')
        for expr in expressions:
            tree=fromstring(expr)
            assert tree.attrib.get('title')
            assert '\\' not in ''.join(tree.itertext()),(file,expr[:180])
        count+=len(expressions)
        for href in doc.refs:
            u=urlsplit(href)
            if u.scheme:
                assert u.scheme=='https' and u.netloc,href
                literature.add(href)
            elif u.path:
                assert Path(unquote(u.path)).is_file(),(file,href)
                local+=1
            else:
                assert u.fragment=='top'
    print(len(pages),'pages,',count,'MathML expressions,',local,'existing local links,',len(literature),'unique HTTPS references (offline syntax check only)')
