"""Build the bilingual local edition. Python 3.10+ standard library."""
import json,re,html
from pathlib import Path
from collections import Counter
from urllib.parse import unquote
from posixpath import normpath,dirname,join
ROOT=Path(__file__).resolve().parents[1]
def read(s):return (ROOT/s).read_text()
def data(s):return json.loads(read('data/'+s+'.json'))
def save(p,t):
 f=ROOT/p
 f.parent.mkdir(exist_ok=True,parents=True)
 f.write_text(t.strip()+'\n')
paths_by_key=data('model-paths')
groups=data('guide')
items={i:(t,e) for r,u,g in groups for i,t,e in g}
info=data('experiment')
esc=html.escape
def sl(i):return i.split('/')[0]
def text(pair):return pair[L]
def T(a,b):return text([a,b])
def model(i):return paths_by_key.get(i,i)+suffix
def nav(i,k=None,cl=''):return f'<a class="{cl}" href="{model(i)}">{esc(k or text(items[i]))}<span aria-hidden="true"> ↗</span></a>'
def ref(p,name):return f'<a href="{p}">{esc(name)} <span aria-hidden="true">↗</span></a>'
def stage(i):return f'{i:02d}'
def head(page,title,extra=''):
 navs=[('index#limit','Результат','Finding'),('index#runs','Расчёты','Simulations'),('index#labtest','Проверка','Next tests'),('index#case','История','Story'),('index#numbers','Статистика','Stats'),('atlas','Атлас','Atlas'),('library','Архив','Library')]
 urls=''.join(f'<a href="{pageof(q)}"'+(' aria-current="page"' if q==page else '')+'>'+T(r,e)+'</a>' for q,r,e in navs)
 langs=''.join(f'<a lang="{k}" href="{page}{f}"'+(' aria-current="page"' if k==lang else '')+'>'+k.upper()+'</a>' for k,f in [('en','.html'),('ru','.ru.html')])
 return f"""<!doctype html><html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta name="theme-color" content="#080909"><title>{title} · Branch τ</title><link rel="icon" href="assets/mark.svg"><link rel="stylesheet" href="assets/edition.css"><link rel="alternate" hreflang="{'en' if not L else 'ru'}" href="{page}{'.html' if not L else '.ru.html'}"><script src="assets/guide.js" defer></script>{extra}<link rel="stylesheet" href="assets/theme.css"><script src="assets/theme.js"></script></head>
<body><header class="mast"><div class="wrap bar"><a class="word" href="index{suffix}"><img src="assets/mark.svg" width="36" height="36" alt="">Branch <i>τ</i></a><nav id="menu">{urls}</nav><div class="langs">{langs}</div><button class="menu" aria-label="{T("Меню","Menu")}" aria-controls="menu" aria-expanded="false"><span></span><span></span></button></div></header><main class="wrap">"""
def pageof(q):
 p,_,frag=q.partition('#')
 return p+suffix+('#'+frag if frag else '')
def end():
 return f"""</main><footer class="wrap"><a href="index{suffix}">Branch τ &nbsp; / &nbsp; 0.82</a><span>{T("До внешней рецензии","Awaiting independent review")}</span><a href="#">{T("Наверх","Back to top")} ↑</a></footer></body></html>"""
def section(id,k,title,body):
 return f'<section id="{id}" class="chapter"><div class="label">{k}</div><div class="body"><h2>{title}</h2>{body}</div></section>'
def credits():
 return f'<dl class="by"><div><dt>{s[5]}</dt><dd><a href="https://github.com/mrmerovingian">@mrmerovingian ↗</a></dd></div><div><dt>{s[6]}</dt><dd>GPT-6.3 Astra · Ultra</dd></div></dl>'
def share_card(title):
 base='https://mrmerovingian.github.io/tau-branch/'
 image=base+'assets/banner-'+lang+'.png'
 name=esc(title+' · Branch τ')
 desc=esc(T('Какой фокусировки света требует захваченная сфера? Исследование с ИИ, интерактивные модели, математические выводы и код.',
            'How much light focusing does a trapped sphere require? An AI-assisted study with interactive models, mathematical arguments and code.'))
 alt=esc(T('Branch τ. Профиль радиуса вдоль светового луча до захваченной сферы.',
           'Branch τ. The radius profile along a light ray ending at a trapped sphere.'))
 return f"""
<meta name="description" content="{desc}">
<meta property="og:type" content="website">
<meta property="og:site_name" content="Branch τ">
<meta property="og:locale" content="{T('ru_RU','en_US')}">
<meta property="og:url" content="{base}index{suffix}">
<meta property="og:title" content="{name}">
<meta property="og:description" content="{desc}">
<meta property="og:image" content="{image}">
<meta property="og:image:type" content="image/png">
<meta property="og:image:width" content="1200">
<meta property="og:image:height" content="630">
<meta property="og:image:alt" content="{alt}">
<meta name="twitter:card" content="summary_large_image">
<meta name="twitter:title" content="{name}">
<meta name="twitter:description" content="{desc}">
<meta name="twitter:image" content="{image}">
<meta name="twitter:image:alt" content="{alt}">
"""
def home():
 from statistics_view import statistics
 from presentation import presentation
 title=T('Предел радиуса захваченной сферы','The radius limit of a trapped sphere')
 h=head('index',title,share_card(title)+'<link rel="stylesheet" href="assets/presentation.css"><link rel="stylesheet" href="assets/statistics.css"><script src="assets/statistics.js" defer></script><script src="assets/measured.js" defer></script><script src="assets/presentation.js" defer></script>')
 h+=presentation(L,suffix,model)
 h+=section('case',T('04 / Эксперимент','04 / Experiment'),T('Может ли ИИ сделать открытие в физике?','Can AI make a discovery in physics?'),f'<p class="lead">{s[1]}</p><p>{s[2]}</p><p class="signed">{T("Постановка эксперимента в пересказе модели","The organiser’s brief, as retold by the model")}</p>'+credits()+'<div class="links">'+ref('origins/THEORY.md',T("Первый текст","Original notes · RU"))+ref('origins/cosmos.html',T("Исходная модель","Initial model · RU"))+nav('review')+'</div>')
 steps=''
 for v,r,e,a,b,*ids in info['steps']:
  steps+=f'<article class="step"><small>0.{v}</small><div><h3>{T(r,e)}</h3><p>{T(a,b)}</p><div class="links">' + ''.join(nav(i) for i in ids)+'</div></div></article>'
 steps+='<article class="step"><small>0.79</small><div><h3>'+T('Сколько фокусировки нужно','How much focusing is required')+'</h3><p>'+T('После проверки доказательств появилась оценка R2. Затем мы провели пилот, основную серию и повторный расчёт с контролем точности.','The proof review led to bound R2, followed by a pilot, a main sweep and a higher-resolution check.')+'</p><div class="links">'+ref('#runs',T('Симуляции','Simulations'))+ref('experiment/review/index.html' if not L else 'experiment/review/EN.html',T('Разбор доказательств','Review'))+'</div></div></article>'
 steps+='<article class="step"><small>0.80</small><div><h3>'+T('Проверка возражений','Testing objections')+'</h3><p>'+T('Нашли классические аналоги формул, повторили вывод другим способом, проверили сеточные артефакты и уточнили 90 спорных случаев.','We traced classical precedents, derived the result a second way, tested sampling artefacts and refined 90 disputed cases.')+'</p><div class="links">'+ref('#critique',T('Что возразил критик','What the reviewer challenged'))+'</div></div></article>'
 steps+='<article class="step"><small>0.81</small><div><h3>'+T('Возможные применения','Potential applications')+'</h3><p>'+T('Разделили проверку расчётов в общей теории относительности и опыты с управляемой фокусировкой. Собрали ссылки на публикации и исходные данные.', 'We separated numerical tests in general relativity from proposed experiments in controlled focusing and indexed the references and source files.')+'</p><div class="links">'+ref('#applications',T('Применения','Applications'))+ref('sources'+suffix,T('Источники','Sources'))+'</div></div></article>'
 steps+='<article class="step"><small>0.82</small><div><h3>'+T('Поле и геометрия','Field and geometry')+'</h3><p>'+T('Для локальной нелинейной системы вывели оба коэффициента и оценили, как быстро исчезает захват. Сопоставили две численные схемы.','We derived both coefficients for the local nonlinear system, bounded the first loss of trapping and compared two numerical methods.')+'</p><div class="links">'+ref('experiment/nonlinear/index'+suffix,T('Доказательство и график','Proof and plot'))+'</div></div></article>'
 h+=section('timeline',T("05 / История","05 / Timeline"),T('Как менялся вопрос','How the question changed'),f'<p class="lead">{s[4]}</p>'+steps+ref(history,T("Подробная хронология","Detailed history")))
 results=''
 for j,(r,e,a,b,c,d,key,notes) in enumerate(info['findings']):
  results+=f'<article class="finding"><small>0{j+1} &nbsp; / &nbsp; {T(r,e)}</small><h3>{T(a,b)}</h3><p>{T(c,d)}</p><div class="links">'+nav(key,T('Модель','Model'))+ref(notes+(md if j==0 else ''),T('Проверка' if j==0 else 'Вывод','Review notes' if j==0 else 'Derivation · RU'))+ref('atlas'+suffix+'#m-'+sl(key),T('Эссе','Essay'))+'</div></article>'
 h+=section('related',T('06 / Другие результаты','06 / Other findings'),T('Что ещё удалось установить','Other results of the experiment'),'<p class="lead">'+T('Мы проверили основные доказательства и сопоставили их с публикациями. Допущения у моделей разные. Их выводы нельзя соединять без отдельного доказательства.','We reviewed the main arguments and compared them with published results. Combining conclusions from different models would require a separate proof.')+'</p>'+results+f'<p class="warning">{s[7]} {T("Передача памяти из родительской вселенной в дочернюю не доказана.","Memory transfer from a parent universe to a daughter universe remains unproved.")}</p>')
 a=info['proof']
 argument='<p>'+text(a[1])+'</p>'+''.join('<div class="expr"><div class="formula">'+esc(m[0])+'</div><p>'+esc(m[L+1])+'</p></div>' for m in a[2:5])+'<p style="margin-top:22px">'+text(a[5])+'</p><div class="links">'+ref("notes/affine.ru.html#affine-2",T("Доказательство","Proof · RU"))+ref(book+"#page=119","PDF · 119")+'</div>'
 h+=section('argument',T("06.1 / Пример","06.1 / Example"),text(a[0]),argument)
 a=info["review"]
 review=''.join('<details><summary>'+esc(m[L])+'</summary><p>'+esc(m[L+2])+'</p>'+ (ref('https://arxiv.org/abs/gr-qc/9309004','Hayward, Shiromizu & Nakao (1994)') if idx==3 else '')+'</details>' for idx,m in enumerate(a[1:],1))
 review='<p>'+T('Расчёты проверялись разными способами в рамках одной системы ИИ. Внешней рецензии пока нет. Для проверки R2 важны два вопроса. Сохраняются ли строгие знаки при сглаживании предельного профиля? Следует ли эта оценка из более общей опубликованной теоремы?', 'The calculations were checked by different methods within one AI system. External review is pending. Two questions matter for R2. Does smoothing the limiting profile preserve the strict signs? Does a more general published theorem already imply this bound?')+'</p><div class="links">'+ref('r2'+suffix,T('Доказательство R2','Proof of R2'))+ref('experiment/review/ray.html',T('Полный вывод','Full derivation · RU'))+ref('experiment/referee/README'+md,T('Возражения и источники','Objections and sources'))+ref('experiment/referee/reports/crosscheck.txt',T('Второй расчёт','Second calculation'))+'</div>'+review
 h+=section('review',T("06.2 / Рецензия","06.2 / Review"),text(a[0]),review)
 h+=section('models',T('07 / Атлас','07 / Atlas'),T('112 разборов моделей','112 model essays'),'<div class="topicgrid">'+''.join(f'<a href="atlas{suffix}#g-{n}"><small>{stage(n)}</small>{T(r,e)}<b>{len(g)} ↗</b></a>' for n,(r,e,g) in enumerate(groups,1))+'</div><div class="links">'+ref('atlas'+suffix,T('Все модели и формулы','All models and equations'))+ref('library'+suffix,T('Код и таблицы','Code and data'))+'</div>')
 h+=statistics(ROOT,T,ref,book)
 return h+end()
def threshold():
 title=text(items['threshold'])
 h=head('threshold',title)
 h+=f"""<div class="front"><div class="label">0.78 &nbsp; / &nbsp; {T('Рабочая теорема','Proposed theorem')}</div><h1>{title}</h1><p>{T('Когда строго захваченная сфера может послать свет в область неограниченного расширения? Проверим необходимое условие по наибольшей массе на начальном срезе.','When can light from a strictly trapped sphere reach unbounded expansion? Test a necessary condition on the largest mass on the initial slice.')}</p></div>
 <div class="lab"><div><div class="label">{T("Радиус и масса","Radius and mass")}</div><svg viewBox="0 0 440 235" aria-hidden="true"><g fill="none" stroke="#35393b"><path d="M30 10V200H420M30 55H420M30 128H420M225 10V200" /></g><path id="massPath" fill="none" stroke="#e6e7ea" stroke-width="2"/><path id="massLine" stroke="#b195f4" stroke-dasharray="6 3" /><circle cx="225" cy="55" r="5" fill="#7befbd"/><g fill="white" font-size="13"><text x="2" y="59">⅓</text><text x="28" y="222">0</text><text x="223" y="222">1</text><text x="397" y="222">r√Λ</text><text x="233" y="45">q(1) = ⅓</text></g></svg><p class="formula">q(b) = b(1 − b²/3) / 2</p></div><div>
 <label for="cap">{T("Предел начальной массы","Initial mass cap")} &nbsp; m̄√Λ <output id="amount"></output></label><input id="cap" type="range" min="15" max="135" step="1" value="100">
 <label for="ray">{T("Доля прошлого","Past fraction")} &nbsp; x <output id="ratio"></output></label><input id="ray" type="range" min="1" max="99" value="50">
 <p class="formula">B(x) = √[3/(1+x+x²)] = <output id="B"></output></p>
 <p id="status" aria-live="polite"></p><button class="primary" id="exact">{T("Ровно на пороге","At threshold")} &nbsp; ⅓</button></div></div>"""
 h+=section("proof","01 / "+T("Условия","Assumptions"),T('Что проверяет порог','What the threshold tests'),f"""<p>{T("Положительная Λ, сферическая симметрия, одно свободное безмассовое скалярное поле. На полном начальном срезе один регулярный центр. Радиус растёт наружу, исходящие лучи расширяются. Здесь m — геометрическая масса Мизнера и Шарпа за вычетом вклада Λ. Размеры заданы в единицах 1/√Λ.","Positive Λ, spherical symmetry and a free massless scalar field. The complete initial slice has one regular centre, increasing areal radius and positive outgoing expansion. Here m is geometric Misner–Sharp mass with the Λ term subtracted. Lengths are in units of 1/√Λ.")}</p>
 <p>{T("Пусть b = r(S)√Λ. Если b ≤ 1, оба световых направления продолжают сжиматься, пока решение регулярно. Если b ≥ 1, на начальном основании прошлого сферы есть точка с m√Λ > ⅓. Внешняя масса сама по себе не решает вопрос.","Write b = r(S)√Λ. At b ≤ 1 both null directions continue to contract while the solution stays regular. At b ≥ 1 some point on the initial slice in the past of the sphere must have m√Λ > ⅓. The exterior mass alone cannot decide the question.")}</p>
 <p>{T("Величина x = P/(P+L) задаётся аффинной длиной входящего луча до среза и от среза до сферы соответственно. При 0 < x < 1 специальное семейство с пределом массы выше ⅓ допускает приближение к B. В нём уже есть антизахват и неполнота в прошлом. При x = 1 доступ исключён.","The fraction x = P/(P+L) uses the incoming ray’s affine lengths before the slice and from the slice to the sphere, respectively. For 0 < x < 1 a special family with a cap above ⅓ can approach B. It already includes anti-trapping and past incompleteness. Access at x = 1 is excluded.")}</p>
 <div class="links">{nav("affine")}{ref("notes/threshold.ru.html",T("Рукопись","Manuscript · RU"))}{ref("notes/threshold.ru.html#mass-check-3",T("Запрет выхода","No-escape argument · RU"))}{ref("data/mass-threshold.csv","CSV")}{ref("tests/check_mass_threshold.py",T("Проверка","Check"))}</div>""")
 h+=section('limit','02 / '+T("Статус","Status"),T("Что ещё нужно проверить","What still needs checking"),f"""<p>{T("Доказательство необходимости использует уравнения вдоль световых лучей. Утверждение о достижимости предела требует дополнительной проверки глобальной конструкции. В отдельном черновике при фиксированном x предложен порядок роста максимальной плотности log(1/Δ), где Δ = B − b → 0. Точный коэффициент неизвестен. График показывает функцию q и выбранный предел массы. Он не моделирует прохождение сигнала через горизонт.","The necessary condition uses the null evolution equations. Sharpness depends on a global construction that needs further checking. A separate draft proposes logarithmic growth of the peak density, log(1/Δ), for fixed x as Δ = B − b → 0. The sharp coefficient is unknown. The plot displays q and the chosen mass cap. It does not simulate signal transmission across a horizon.")}</p>
 <div class="links">{ref('notes/threshold.ru.html#density-bound',T("Плотность · черновик","Density draft · RU"))}{ref('notes/threshold.ru.html#dust-bound',T("Два потока · черновик","Two-stream draft · RU"))}{ref("https://arxiv.org/abs/gr-qc/9408002","Hayward (1996)")}{ref("atlas"+suffix+"#m-threshold",T("Эссе","Essay"))}</div>""")
 return h+end()
def refs(key):
 key=paths_by_key.get(key,key)
 paths=[]
 for suff in ('.ru.html','.html'):
  for file in re.findall(r'href="([^"]+)"',read(key+suff)):
   file=normpath(join(dirname(key),file.split('#')[0]))
   if file.startswith(('notes/','tests/','analysis/','data/','conformal-phases/')) and (ROOT/file).is_file() and file not in paths and not file.startswith('conformal-phases/index'):
    paths.append(file)
 return paths
def sourceentry(p):
 q=ROOT/p
 if p.endswith('.md'):
  n=next((t[2:].strip() for t in read(p).splitlines() if t.startswith('# ')),q.stem)
 elif p.endswith('.ru.html'):
  n=re.search('<title>(.*?)</title>',read(p)).group(1) if '<title>' in read(p) else q.name
 else:n=q.name
 return n[:145]
def searchlayout(h,segments):
 return h+'<div class="shelf"><aside><input type="search" id="search" aria-label="'+T('Поиск','Search')+'" placeholder="'+T('Найти в разделе…','Search this section…')+'"><span class="count" id="count" role="status"></span><nav>'+''.join(f'<a href="#g-{i}">{n} <span>{l}</span></a>' for i,(n,l,_) in enumerate(segments,1))+'</nav></aside><div><button hidden id="empty">'+T("Ничего не найдено. Сбросить поиск","No matches. Clear search")+'</button>'+''.join(f'<section class="group" id="g-{i}"><h2>{n}</h2>{content}</section>' for i,(n,l,content) in enumerate(segments,1))+'</div></div>'+end()
def front(key,t,d):
 return head(key,t)+f'<div class="front"><div class="label">Branch τ &nbsp; / &nbsp; 0.82</div><h1>{t}</h1><p>{d}</p><div class="links">'+ref(book,T("Сборник · PDF","Collected essays · PDF"))+ref('materials.zip',T('Архив · ZIP','Archive · ZIP'))+ref("index"+suffix+"#results",T('Итоги','Results'))+(ref("sources"+suffix,T('Источники','Sources')) if key!='sources' else ref("library"+suffix,T('Код и данные','Code and data')))+'</div></div>'
def atlas():
 h=front('atlas',T('Атлас моделей','Model atlas'),T('112 эссе по восьми темам. Откройте строку, чтобы увидеть постановку, результат, ключевую формулу или число и материалы проверки.','112 essays across eight topics. Open an entry for the question, finding, a key equation or number, and supporting files.'))
 segments=[]
 j=0
 essays=data('essays')
 assert set(essays)==set(items)
 for r,e,group in groups:
  content=''
  for key,title,en in group:
   j+=1
   a=essays[key]
   p,f,note=map(esc,(a[L],a[2],a[3+L]))
   links=refs(key)
   assert links,key
   doc=next((a for a in links if a.startswith('notes/') or a.endswith('.pdf')),links[0])
   table=next((a for a in links if a.startswith('data/')),None)
   formula=ref(doc,T("Вывод","Derivation · RU") if not doc.endswith('.pdf') else T("Статья","Paper"))
   if table and doc!=table:formula+=ref(table,T("Данные","Data"))
   label=' '.join([title,en,r,e,key,str(j),a[L],a[2],*links])
   content+=f'<details data-entry="{esc(label)}" id="m-{sl(key)}"><summary><small>{j:03d}</small>{esc(T(title,en))}</summary><div class="essay"><p>{p}</p><div class="expr"><div class="formula">{f}</div><p>{note}</p></div><div class="actions">'+nav(key,T("Открыть модель","Open model"),"primary")+ref(book+'#page='+str(j+6),f'PDF · {j+6}')+'</div><div class="links">'+formula+ref("library"+suffix+"?q="+sl(key),T("Поиск файлов","Find files"))+'</div></div></details>'
  segments.append((T(r,e),len(group),content))
 return searchlayout(h,segments)
def files():
 sections=[
 (T("Рукописи","Manuscripts"),"notes/*.html"),
 (T("Заметки и формулы","Notes and equations"),"notes/*.md"),
 (T("Расчёты","Calculations"),"analysis/*"),
 (T("Проверки","Checks"),"tests/*"),
 (T("Данные","Data"),"data/**/*"),
 (T("Статья о границе","Boundary paper"),"conformal-phases/**/*"),
 (T("Приложения","Model scripts"),"assets/*.js"),
 (T("Первые материалы","Original material"),"origins/*"),
 (T("Хронология","History"),"*.md"),
 (T("Эксперимент R2","Experiment R2"),"experiment/**/*"),
 (T("Предыдущие версии","Earlier versions"),"history/*.md")]
 for title,pat in sections:
  l=[]
  for p in sorted(ROOT.glob(pat)):
   if p.is_file() and p.name[0]!='.' and '__pycache__' not in p.parts and p.suffix not in ('.pyc',):
    l.append(p.relative_to(ROOT).as_posix())
  yield title,l
def library():
 h=front('library',T('Библиотека','Research library'),T('Поиск по заголовку, имени файла или связанной модели. Подробные математические записи преимущественно на русском языке.','Search by title, filename or linked model. Most detailed mathematical notes are in Russian.'))
 assoc={}
 for i in items:
  for p in refs(i):assoc.setdefault(p,[]).extend([i,*items[i]])
 sections=[]
 for name,paths in files():
  content=''
  for p in paths:
   title=sourceentry(p)
   text=' '.join([p,title,*assoc.get(p,[])])
   content+=f'<a href="{p}" class="asset" data-entry="{esc(text)}">{esc(title)}<small>{esc(p if p.endswith((".html",".md")) else p.split("/")[0])} ↗</small></a>'
  sections.append((name,len(paths),content))
 return searchlayout(h,sections)
def legacy_paths():
 # Preserve the original anchors in the manuscripts covered by the 0.78 checksums.
 for key in ('affine','cosmic','neck','reach','tension'):
  target=paths_by_key[key]+'.ru.html'
  save(key+'.ru.html',f"""<!doctype html><html lang="ru"><head><meta charset="utf-8">
<meta name="robots" content="noindex"><title>{esc(items[key][0])} · Branch τ</title>
<link rel="canonical" href="{target}"></head><body>
<a data-moved-to="{target}" href="{target}">{esc(items[key][0])} →</a>
<script>location.replace("{target}"+location.search+location.hash)</script></body></html>""")
 # Only known old root addresses on the project site should be redirected.
 save("assets/model-paths.js","// Generated by analysis/edition.py from data/model-paths.json.\nwindow.branchModelPaths="+json.dumps(paths_by_key,indent=2)+";")
 save('404.html',"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><meta name="robots" content="noindex">
<title>Page not found · Branch τ</title><style>body{background:#080909;color:#eeefef;font:18px system-ui;margin:12vh 8%}a{color:#99f1c8}</style></head>
<body><h1>Branch τ · 404</h1><a href="index.html">Research / Исследование →</a>
<script src="assets/model-paths.js"></script><script>
const file=location.pathname.split('/').pop();
const match=/^([a-z0-9-]+)([.]ru[.]html|[.]html)$/.exec(file);
let dest;
if(match && Object.hasOwn(window.branchModelPaths,match[1])) dest=window.branchModelPaths[match[1]]+match[2];
if(/^README-(0[3-9]|[12][0-9]|30)([.]ru)?[.]md$/.test(file)) dest='history/'+file;
if(dest && location.pathname==='/tau-branch/'+file) location.replace(dest+location.search+location.hash);
</script></body></html>""")
def model_themes():
 # Keep the standalone paper, archival notes and original inputs unmodified.
 for file in (ROOT/'models').glob('*/*.html'):
  body=file.read_text()
  if 'assets/language.js' in body and 'assets/model-paths.js' not in body:
   body=re.sub(r'<script (?:defer )?src="../../assets/language\.js"',r'<script src="../../assets/model-paths.js" defer></script>\n  \g<0>',body)
   assert 'assets/model-paths.js' in body,file
   file.write_text(body)
  if 'assets/site.css' in body and 'assets/theme.js' not in body:
   assert body.count('</head>')==1
   file.write_text(body.replace('</head>', '<link rel="stylesheet" href="../../assets/theme.css">\n  <script src="../../assets/theme.js" data-model></script>\n</head>'))

if __name__=='__main__':
 from source_index import references, index
 from ray_note import handout
 legacy_paths()
 model_themes()
 for L in [0,1]:
  lang=T('ru','en')
  suffix=T('.ru.html','.html')
  md=T('.ru.md','.md')
  s=list(map(text,info["story"]))
  history='HISTORY'+md
  book=f'output/pdf/branch-tau.{lang}.pdf'
  save("index"+suffix,home())
  save("r2"+suffix,head("r2",T("Оценка R2","The R2 bound"))+handout(T,ref,suffix,md)+end())
  save("threshold"+suffix,threshold())
  save("atlas"+suffix,atlas())
  save("library"+suffix,library())

 entries=references(ROOT)
 for L in [0,1]:
  lang=T('ru','en')
  suffix=T('.ru.html','.html')
  book=f'output/pdf/branch-tau.{lang}.pdf'
  landing=front('sources',T('Источники','Sources'),T(f'{len(entries)} внешних ссылок в текстах и таблицах. Каждая запись ведёт к публикации или данным и указывает файл, где встречается ссылка. Ищите по автору, адресу или имени файла.', f'{len(entries)} external links from documents and data tables. Each entry pairs a source with a document citing it. Search by author, URL or filename.'))
  save("sources"+suffix,searchlayout(landing,index(entries,T,suffix)))
