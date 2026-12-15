"""Generate offline MathML pages from the two proof texts and certified rows.
Python 3.10+, mistune 3.4.0, latex2mathml 3.81.1. Rebuild before analysis/edition.py.
"""
from pathlib import Path
from html import escape
import csv
import math
import re
import xml.etree.ElementTree as ET
import mistune
from latex2mathml.converter import convert

HERE = Path(__file__).resolve().parent
CSS = """
.ray-note{overflow-wrap:anywhere}.ray-note h1{line-height:1.08;text-wrap:balance}
.ray-note a,.ray-note strong{color:var(--mint)}.ray-note a{text-decoration:underline;text-underline-offset:.15em}
.ray-note a:hover{text-decoration:none}.bar .langs{margin-left:auto}
.formula-box,pre{overflow-x:auto;background:color-mix(in srgb,currentColor 4%,transparent);margin:20px 0;padding:17px 14px}
.formula-box{display:flex;font-size:21px;border-left:2px solid var(--mint)}
.formula-box math{margin-inline:auto;flex:none}
math[display=inline]{max-width:100%;overflow-x:auto;vertical-align:middle;display:inline-block}
figure{margin:35px 0 16px;color:inherit}figure svg{width:100%;display:block}
figure figcaption{position:static;display:block;text-transform:none;letter-spacing:normal;
font:15px/1.5 system-ui,sans-serif;color:var(--f);margin-top:12px}
.alt{color:#af9cff}[data-theme=light] .alt{color:#6443a2}
.plot-label{font:17px system-ui,sans-serif;fill:currentColor}
@media(max-width:560px){.formula-box{font-size:18px}.plot-label{font-size:20px}.ray-note h1{font-size:32px}}
"""


def plot(ru):
    with (HERE/'certificates.csv').open() as handle:
        rows = list(csv.DictReader(handle))
    desc = ('Дефицит D и ошибка профиля E в логарифмических шкалах. При G = 2 показаны по 11 примеров для каждого режима.'
            if ru else 'Deficit D and profile error E on logarithmic scales. Each series shows 11 examples at G = 2.')
    def x(t):
        return 83+119*(t+5)
    def y(t):
        return 351-23*(t+16)
    def label(u,v,s,anchor='middle'):
        return f'<text class="plot-label" x="{u}" y="{v}" text-anchor="{anchor}">{s}</text>'
    def power(n):
        return '10'+str(n).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
    out = [f'<figure><svg role="img" aria-label="{desc}" viewBox="0 0 610 405">']
    for u in range(-5,0):
        out.append(f'<path d="M{x(u)},30V351" stroke="currentColor" opacity=".16"/>')
        out.append(label(x(u),382,power(u)))
    for v in range(-16,-3,3):
        out.append(f'<path d="M83,{y(v)}H559" stroke="currentColor" opacity=".16"/>')
        out.append(label(73,y(v)+6,power(v),'end'))
    out.extend([label(83,20,'D'),label(586,357,'E')])
    for key, style, caption in [('half','style="color:var(--mint)"','x = ½  ·  p = 2'),
                                ('endpoint','class="alt"','x = ⅕  ·  p = 3')]:
        pts = [(x(math.log10(float(r['E_lo']))),y(math.log10(float(r['D_lo']))))
               for r in rows if r['case']==key]
        if len(pts)!=11:
            raise ValueError(key)
        coords = ' '.join(f'{u:.3f},{v:.3f}' for u,v in pts)
        out.append(f'<g {style}><polyline points="{coords}" stroke="currentColor" stroke-width="2" fill="none"/>')
        out.extend(f'<circle cx="{u:.3f}" cy="{v:.3f}" r="4.5" fill="currentColor"/>' for u,v in pts)
        out.append(label(115,100,caption,'start') if key=='half' else label(363,268,caption,'start'))
        out.append('</g>')
    out.append(f'</svg><figcaption>{desc}</figcaption></figure>')
    return ''.join(out)


def render(ru):
    lang, suffix = ('ru','.ru') if ru else ('en','')
    md = 'README'+suffix+'.md'
    source = (HERE/md).read_text()
    title = escape(source.splitlines()[0][2:])
    equations = []

    def mark(match):
        display = match[1]=='$$'
        raw = match[2].strip()
        obj = convert(raw,display='block' if display else 'inline')
        ET.fromstring(obj)
        obj = obj.replace('<math ',f'<math title="{escape(raw,quote=True)}" ',1)
        if display:
            obj = '<div class="formula-box" tabindex="0">'+obj+'</div>'
        equations.append(obj)
        tag = 'EXPR'+str(len(equations))+'END'
        return '\n\n'+tag+'\n\n' if display else tag

    text = re.sub(r'(\$\$|\$)(.*?)\1',mark,source,flags=re.S)
    if '$' in text:
        raise ValueError('unbalanced math')
    body = mistune.create_markdown()(text)
    for i, obj in enumerate(equations,1):
        tag = 'EXPR'+str(i)+'END'
        if obj.startswith('<div'):
            tag = '<p>'+tag+'</p>'
        if body.count(tag)!=1:
            raise ValueError(tag)
        body = body.replace(tag,obj)
    for other in ['', '.ru']:
        body = body.replace('href="README'+other+'.md"','href="index'+other+'.html"')
    body = body.replace('href="../review/ray.md"','href="../review/ray.html"')
    body = body.replace('<h2>2.',plot(ru)+'<h2>2.',1)
    langs = ''.join(f'<a href="index{s}.html" lang="{key}"'+(' aria-current="page"' if key==lang else '')+
                    f'>{key.upper()}</a>' for key,s in [('en',''),('ru','.ru')])
    label = 'Устойчивость профиля' if ru else 'Profile stability'
    page = f"""<!doctype html><html lang="{lang}"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><meta name="theme-color" content="#080909">
<title>{title} · Branch τ</title><link rel="icon" href="../../assets/mark.svg">
<link rel="stylesheet" href="../../assets/edition.css"><link rel="stylesheet" href="../../assets/theme.css">
<script src="../../assets/theme.js"></script><style>{CSS}</style></head>
<body><header class="mast"><div class="wrap bar"><a class="word" href="../../index{suffix}.html">Branch <i>τ</i></a>
<a href="../../r2{suffix}.html">R2</a><div class="langs">{langs}</div></div></header>
<main class="wrap"><article class="ray-note"><div class="label">R2 / {label} · 15.12.2026</div>
{body}</article></main><footer class="wrap"><a href="../../r2{suffix}.html">← R2</a>
<a href="{md}">Markdown ↗</a><a href="certificates.csv">CSV ↗</a></footer></body></html>
"""
    (HERE/('index'+suffix+'.html')).write_text(page)
    print(lang, len(equations),'MathML expressions')


if __name__=='__main__':
    render(False)
    render(True)
