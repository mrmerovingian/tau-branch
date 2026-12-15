"""Build local report. Inputs are the reviewed Markdown manuscripts alongside this file."""
from pathlib import Path
from html import escape
import re
import xml.etree.ElementTree as ET
import mistune
from latex2mathml.converter import convert

pages = {'README':'Итоги', 'ray':'Луч', 'extension':'Геометрия', 'literature':'Статьи',
         'conformal':'Фазы', 'sharp':'Масса', 'neck':'Сигнал', 'verification':'Код', 'EN':'English'}
def link(slug):
    return ('index' if slug=='README' else slug)+'.html'

style="""
:root{color-scheme:light dark;--bg:#fcfcfb;--fg:#171716;--muted:#55554f;--rule:#d9d9d4;--accent:#066541}
@media(prefers-color-scheme:dark){:root{--bg:#101111;--fg:#eee;--muted:#b4b4b4;--rule:#393a3b;--accent:#8fdfb3}}
*{box-sizing:border-box}
body{background:var(--bg);color:var(--fg);margin:0 auto;padding:0 5vw;font:18px/1.59 Georgia,"Times New Roman",serif}
header,footer,nav,h1,h2,h3,table,summary,.stamp{font-family:-apple-system,BlinkMacSystemFont,system-ui,sans-serif}
header,footer{max-width:1130px;margin:auto;font-size:14px}
header,.stamp,footer{display:flex;gap:14px;justify-content:space-between;align-items:baseline;flex-wrap:wrap}
header{border-bottom:1px solid var(--rule);padding:25px 0 17px}
header strong{font-size:20px;letter-spacing:-.6px}nav{display:flex;gap:6px 16px;flex-wrap:wrap}
nav a{padding-bottom:5px;text-decoration:none;color:var(--muted)}
a{color:var(--accent);text-decoration:underline;text-underline-offset:3px;text-decoration-thickness:1px}
nav a[aria-current]{color:var(--fg);box-shadow:inset 0 -2px var(--accent)}
a:hover,a:focus-visible{text-decoration:underline}
main{max-width:840px;margin:0 auto;padding:46px 0 60px;overflow-wrap:anywhere}
.stamp,footer{color:var(--muted);font-size:13px}footer{padding:18px 0 30px;border-top:1px solid var(--rule)}
h1{font-size:clamp(31px,4.6vw,56px);letter-spacing:-.04em;line-height:1.05;margin:16px 0 24px;text-wrap:balance}
h2{font-size:clamp(22px,3vw,29px);letter-spacing:-.025em;margin:48px 0 14px;border-top:1px solid var(--rule);padding-top:20px;line-height:1.2}
h3{font-size:19px}p{margin:1.05em 0}li{margin:.6em 0}
table{width:100%;border-collapse:collapse;font-size:15px;line-height:1.5}
td,th{vertical-align:top;text-align:left;border-bottom:1px solid var(--rule);padding:12px 8px 12px 0}
th:first-child,td:first-child{width:32%;padding-right:18px}
pre,.equation{overflow-x:auto;padding:16px 0;margin:18px 0;background:color-mix(in srgb,var(--fg) 3%,transparent)}
pre{font:14px/1.6 ui-monospace,monospace;padding:14px}
.equation{display:flex;align-items:center;gap:14px;padding-inline:12px}
.equation math{margin-inline:auto;flex-shrink:0}.number{font-size:14px;color:var(--muted)}
math{font-size:1.06em}
@media(max-width:650px){body{font-size:17px}main{padding-top:30px}table{font-size:14px}ul,ol{padding-left:21px}math[display=inline]{max-width:100%;overflow-x:auto;display:inline-block;vertical-align:middle}nav{gap:8px 15px}}
@media print{nav,.stamp{display:none}main{max-width:none;padding:0}.equation,pre{break-inside:avoid}a{color:inherit}}
"""
md=mistune.create_markdown(plugins=['table'])
def page(slug):
    source=Path(slug+'.md').read_text()
    title=source.splitlines()[0].lstrip('# ')
    math=[]
    def equation(m):
        display=(m[1]=='$$')
        raw=m[2].strip()
        expr=raw.replace(r'\fint','⨍').replace(r'\Box','□').replace(r'\tfrac12',r'\frac{1}{2}')
        expr=expr.replace(r'\begin{aligned}',r'\begin{array}{rl}').replace(r'\end{aligned}',r'\end{array}')
        number=re.search(r'\\tag\{(.*?)\}',expr)
        if number:
            expr=expr.replace(number[0],'')
        out=convert(expr, display='block' if display else 'inline')
        ET.fromstring(out)
        out=out.replace('<math ', '<math title="'+escape(raw,quote=True)+'" ', 1)
        if display:
            tag='<span class="number">('+number[1]+')</span>' if number else ''
            out='<div class="equation" tabindex="0">'+out+tag+'</div>'
        math.append(out)
        code='MATHITEM'+str(len(math)-1)+'END'
        return '\n\n'+code+'\n\n' if display else code
    raw=re.sub(r'(\$\$|\$)(.*?)\1',equation,source,flags=re.S)
    assert '$' not in raw
    result=md(raw)
    for i,markup in enumerate(math):
        key='MATHITEM'+str(i)+'END'
        assert result.count(key)==1,(slug,key)
        if markup.startswith('<div'):
            key='<p>'+key+'</p>'
            assert key in result
        result=result.replace(key,markup)
    for other in pages:
        result=result.replace('href="'+other+'.md"', 'href="'+link(other)+'"')
    en=slug=='EN'
    lang='en' if en else 'ru'
    seq=list(pages)
    navlabels=['Findings','Ray','Geometry','Prior work','Phases','Mass','Signal','Code','English'] if en else list(pages.values())
    nav=''
    for i,k in enumerate(seq):
        current=' aria-current="page"' if k==slug else ''
        nav+=f'<a href="{link(k)}"{current}>{navlabels[i]}</a>'
    label='Internal review' if en else 'Внутренняя проверка'
    top='Top' if en else 'Наверх'
    orig='Study' if en else 'Исследование'
    site='index.html' if en else 'index.ru.html'
    html=f"""<!doctype html>
<html lang="{lang}"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{escape(title)} · Branch τ</title><style>{style}</style></head>
<body id="top">
<header><strong>Branch τ</strong><nav>{nav}</nav></header>
<main><div class="stamp"><span>{label} · 0.78 &nbsp; / &nbsp; 15.12.2026</span>
<a href="{slug}.md">Markdown ↗</a></div>
{result}</main>
<footer><a href="../../{site}">← {orig} 0.79</a><a href="#top">{top} ↑</a></footer>
</body></html>"""
    Path(link(slug)).write_text(html)
    print(link(slug),len(math))

if __name__=='__main__':
    for slug in pages:
        page(slug)
