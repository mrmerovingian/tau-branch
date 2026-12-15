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
.probe{border-block:1px solid color-mix(in srgb,currentColor 22%,transparent);padding:22px 0}
.probe label{display:flex;gap:16px;align-items:center;flex-wrap:wrap;font:15px system-ui,sans-serif}
.probe select{font:inherit;color:inherit;border:1px solid currentColor;border-radius:5px;background:transparent;padding:8px}
.probe option{color:CanvasText;background:Canvas}.probe svg{margin-block:18px}
.probe input{flex:1;accent-color:var(--mint);cursor:pointer;max-width:100%}
.probe output{display:block;margin-top:12px;font:clamp(15px,3vw,24px) ui-monospace,monospace;color:var(--mint);font-variant-numeric:tabular-nums}
.plot-label{font:17px system-ui,sans-serif;fill:currentColor}
@media(max-width:560px){.formula-box{font-size:18px}.plot-label{font-size:20px}.ray-note h1{font-size:32px}}
"""


def plot(ru):
    with (HERE/'results'/'crossing.csv').open() as handle:
        lines = list(csv.DictReader(handle))
    with (HERE.parent/'stability'/'certificates.csv').open() as handle:
        inputs = list(csv.DictReader(handle))
    def tr(a,b):
        return a if ru else b
    assert len(lines)==len(inputs)==66
    names=dict(half=tr('Базовый','Reference'),early=tr('Ранний','Early'),
               late=tr('Поздний','Late'),transition=tr('Переход','Transition'),
               endpoint=tr('Конец','Endpoint'),weak=tr('Слабый','Weak'))
    desc=tr('Первый нуль Rᵤ вдоль исходящего луча. По вертикали аффинный параметр в логарифмической шкале. При каждом шаге n ширина слоя ε уменьшается вдвое, а начальный наклон ν = ε⁴ уменьшается в 16 раз.',
            'First zero of Rᵤ along the outgoing ray. The affine parameter is plotted on a logarithmic scale. Each step in n halves the layer width ε and divides the initial slope ν = ε⁴ by 16.')
    tab=tr('Профиль','Profile')
    def x(n):
        return 94+46*(n-6)
    def y(val):
        return 45+20*(-math.log10(val)-5)
    def label(u,v,s,anchor='middle'):
        return f'<text class="plot-label" x="{u}" y="{v}" text-anchor="{anchor}">{s}</text>'
    def power(n):
        return str(n).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
    options=[]
    graphs=[]
    initial=''
    for key,title in names.items():
        ref=next(a for a in inputs if a['case']==key)
        data=[r for r in lines if r['case']==key]
        assert [int(r['n']) for r in data]==list(range(6,17))
        text=f'{title} · p = {ref["power"]} · G = {float(ref["G_lo"]):g}'
        options.append(f'<option value="{key}">{text}</option>')
        pts=[]
        marks=[]
        for r in data:
            n=int(r['n'])
            value=(float(r['affine_lo'])+float(r['affine_hi']))/2
            u,v=x(n),y(value)
            pts.append(f'{u},{v:.4f}')
            a,p=f'{value:.7e}'.split('e')
            show='λ* ≈ '+(a.replace('.',',') if ru else a)+' × 10'+power(int(p))
            if not initial:
                initial=show
            marks.append(f'<circle data-show="{show}" cx="{u}" cy="{v:.4f}" r="4.5"/>')
        graphs.append(f'<g id="curve-{key}" style="color:var(--mint)" fill="currentColor" display="'+
                      ('inline' if key=='half' else 'none')+'"><polyline fill="none" stroke="currentColor" stroke-width="2" points="'+
                      ' '.join(pts)+'"/>'+''.join(marks)+'</g>')
    out=[f'<figure class="probe"><label>{tab} <select id="pick">{"".join(options)}</select></label>',
         f'<svg role="img" aria-label="{desc}" viewBox="0 0 610 377">']
    for n in range(6,17,2):
        out.append(f'<path d="M{x(n)},45V325" stroke="currentColor" opacity=".15"/>')
        out.append(label(x(n),356,n))
    for i in range(5,20,2):
        v=45+20*(i-5)
        out.append(f'<path d="M94,{v}H554" stroke="currentColor" opacity=".15"/>')
        out.append(label(78,v+6,'10'+power(-i),'end'))
    out.extend([label(94,23,'λ*'),label(584,354,'n'),*graphs])
    out.append('<circle id="track" r="10" fill="none" stroke="currentColor" stroke-width="2" visibility="hidden"/></svg>')
    out.append(f'<label>n <input id="order" type="range" min="6" max="16" value="6" step="1"></label><output id="reading" for="pick order">n = 6 · {initial}</output>')
    out.append(f'<figcaption>{desc}</figcaption></figure>')
    out.append("""<script>
(()=>{
 const get=id=>document.getElementById(id), pick=get('pick'), order=get('order'), ring=get('track');
 function update(){
   const g=get('curve-'+pick.value), pt=g.querySelectorAll('circle')[Number(order.value)-6];
   document.querySelectorAll('[id^="curve-"]').forEach(o=>o.setAttribute('display',o===g?'inline':'none'));
   for(const a of ['cx','cy'])ring.setAttribute(a,pt.getAttribute(a));
   ring.setAttribute('visibility','visible');
   get('reading').textContent='n = '+order.value+' · '+pt.dataset.show;
 }
 pick.addEventListener('change',update);order.addEventListener('input',update);update();
})();
</script>""")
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
        body = body.replace('href="../stability/README'+other+'.md"','href="../stability/index'+other+'.html"')
    body = body.replace('href="../review/extension.md"','href="../review/extension.html"')
    body = body.replace('href="../review/ray.md"','href="../review/ray.html"')
    body = body.replace('<h2>1.',plot(ru)+'<h2>1.',1)
    langs = ''.join(f'<a href="index{s}.html" lang="{key}"'+(' aria-current="page"' if key==lang else '')+
                    f'>{key.upper()}</a>' for key,s in [('en',''),('ru','.ru')])
    label = 'Нелинейная эволюция' if ru else 'Nonlinear evolution'
    page = f"""<!doctype html><html lang="{lang}"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><meta name="theme-color" content="#080909">
<title>{title} · Branch τ</title><link rel="icon" href="../../assets/mark.svg">
<link rel="stylesheet" href="../../assets/edition.css"><link rel="stylesheet" href="../../assets/theme.css">
<script src="../../assets/theme.js"></script><style>{CSS}</style></head>
<body><header class="mast"><div class="wrap bar"><a class="word" href="../../index{suffix}.html">Branch <i>τ</i></a>
<a href="../../r2{suffix}.html">R2</a><div class="langs">{langs}</div></div></header>
<main class="wrap"><article class="ray-note"><div class="label">R2 / {label} · 15.12.2026</div>
{body}</article></main><footer class="wrap"><a href="../../r2{suffix}.html">← R2</a>
<a href="{md}">Markdown ↗</a><a href="results/crossing.csv">CSV ↗</a></footer></body></html>
"""
    (HERE/('index'+suffix+'.html')).write_text(page)
    print(lang, len(equations),'MathML expressions')


if __name__=='__main__':
    render(False)
    render(True)
