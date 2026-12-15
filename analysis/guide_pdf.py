"""Generate the English and Russian field guides with ReportLab, one essay per page."""
from edition import ROOT,groups,items,refs,info,data,paths_by_key
import os,math
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont

fonts=Path(os.environ.get('BRANCH_FONTS','/System/Library/Fonts/Supplemental'))
for tag,name in [('Body','Arial Unicode'),('Head','Arial Bold'),('Title','Georgia')]:
 fm.registerFont(TTFont(tag,str(fonts/(name+'.ttf'))))
W,H=A4
ink='#111717'; grey='#485451'; green='#006449'; rule='#cdd6d3'
def clean(s):
 return s.replace('¹ᐟ⁴','^(1/4)').replace('Lᴇᴅᴅ','L(Edd)').replace('ₖₖ','(kk)').replace('ᴍ','(M)').replace('ᴅ','(D)').replace('ᵦ','(β)').replace('ᵣ','(r)').replace('ₑ','(e)').replace('ₛ','(s)').replace('ₚ','(p)').replace('\u202f',' ').replace('\u2009',' ')
def t(r,e):return e if L else r
def wd(s,f,z):return fm.stringWidth(clean(s),f,z)
def at(s,x,y,z=12,f='Body',color=ink,right=False):
 s=clean(s)
 if any(ord(ch) not in fm.getFont(f).face.charWidths for ch in s):f='Body'
 missing=[v for v in s if ord(v) not in fm.getFont(f).face.charWidths]
 if missing:raise ValueError((s,missing))
 c.setFont(f,z);c.setFillColor(HexColor(color))
 assert y<818 and y>=15,(y,s)
 if right:c.drawRightString(x,H-y,s)
 else:
  assert x+wd(s,f,z)<W-20,(s,x,y)
  c.drawString(x,H-y,s)
def para(s,x,y,z=13,w=491,lead=1.48,f='Body',color=ink):
 line=''
 for word in clean(s).split():
  tmp=(line+' '+word).strip()
  if wd(tmp,f,z)>w and line:
   at(line,x,y,z,f,color);line=word;y+=z*lead
  else:line=tmp
 if line:at(line,x,y,z,f,color)
 return y+z*lead
def line(y):
 c.setStrokeColor(HexColor(rule));c.setLineWidth(.65);c.line(51,H-y,W-51,H-y)
def link(k,rect):c.linkRect('',k,(rect[0],H-rect[3],rect[2],H-rect[1]),relative=0,thickness=0)
def page(name,title,level=0):
 global pg
 pg+=1
 c.bookmarkPage(name);c.addOutlineEntry(title,name,level=level,closed=level==0)
 if pg>1:
  at("Branch τ",51,42,13,'Head');at(t("ИССЛЕДОВАТЕЛЬСКИЙ ЭКСПЕРИМЕНТ","RESEARCH EXPERIMENT")+"    /    0.78",W-51,41,9,'Body',grey,True);line(56)
  line(781);at("@mrmerovingian   ×   ChatGPT    /    GPT-6.3 Astra",51,804,9.4,'Body',grey)
  at(t('Оглавление','Contents'),W-105,804,10,'Body',green,True);link('toc1',(355,787,500,812));at('%03d'%pg,W-51,804,11,'Head',ink,True)
def finish():c.showPage()
def cover():
 page('start',s[0]);c.setFillColor(HexColor('#090d0e'));c.rect(0,0,W,H,fill=1,stroke=0)
 at("Branch τ",47,60,22,"Head","#FFFFFF");at("13 – 15   /   12   /   2026",W-47,59,11,'Body','#BDD5CB',True)
 at(t("ЭКСПЕРИМЕНТ С ИИ    /    112 ЭССЕ","AN AI EXPERIMENT    /    112 ESSAYS"),48,128,11,'Body','#9fdfc6')
 for i,q in enumerate(t(['Может ли ИИ сделать','открытие в физике?'],['Can AI make a','discovery in physics?'])):
  at(q,45,190+i*55,43,'Title','#FFFFFF')
 def point(v,a):
  r=30+139*abs(v)**1.96
  x=r*math.cos(a);y=139*v+.35*r*math.sin(a)
  return 295+x*.949-y*.315,349+x*.315+y*.949
 for side,col in [(1,'#bcacfa'),(-1,'#96eecc')]:
  for k in range(41):
   c.setLineWidth(.32 if k!=40 else .85);c.setStrokeColor(HexColor(col))
   path=c.beginPath();path.moveTo(*point(side*k/40,0))
   for j in range(1,121):path.lineTo(*point(side*k/40,math.tau*j/120))
   c.drawPath(path)
  for k in range(56):
   path=c.beginPath();a=k*math.tau/56;path.moveTo(*point(0,a));c.setLineWidth(.2)
   for j in range(1,31):path.lineTo(*point(side*j/30,a+side*j/230))
   c.drawPath(path)
 for j,(cap,val) in enumerate([(s[5],"@mrmerovingian"),(s[6],"ChatGPT · GPT-6.3 Astra")]):
  at(cap,48,737+j*31,10,"Body","#bdd1c8");at(val,W-48,737+j*31,12,"Body","#ffffff",True)
 at(t('Редакция до рецензирования','Pre-review edition')+"    /    0.78",48,808,9,'Body','#b7c2bf')
 finish()
def intro():
 page('case',t('Эксперимент','Experiment'))
 at(t("Постановка эксперимента","The experiment"),51,115,30,'Title')
 y=161
 for a in [1,2,3]:
  y=para(s[a],51,y,13.7,490,1.48)+14
 y=max(470,y+16);line(y-20)
 at(t('Статистика на момент паузы','Counters at the research pause'),51,y+8,16,'Head')
 for i,(v,r,e) in enumerate([('24:56:51','Время работы цели','Goal time (h:m:s)'),('33 372 680','Токены цели','Goal tokens'),('3','Субагента','Subagents'),('608','Повторных поручений','Follow-ups')]):
  x=51+i*125;at(v,x,y+49,17,'Head',green);at(t(r,e),x,y+69,10,'Body',grey)
 y=para(t('От первого события до паузы прошло 30 ч 02 мин 39 с. Активное время и токены относятся к счётчику цели. Статистика основного чата с учётом кэша приведена в data/session.json. Эти величины нельзя складывать. Редакционная работа после паузы исключена.','Elapsed time from the first event to the pause was 30 h 02 min 39 s. Active time and token use come from the goal counter. The separate chat totals including cached input are in data/session.json. The scopes overlap. Editing after the pause is excluded.'),51,y+107,11.2,color=grey)+14
 y=para(s[7],51,y,12.2,color=green);assert y<775
 finish()
 for j in (0,1):
  h=t(['Граница и запись','Радиус и масса'][j],['Boundary and record','Radius and mass'][j])
  page('result'+str(j),h);at(h,51,116,32,'Title')
  for idx,entry in enumerate(info['findings'][j*2:j*2+2]):
   y=176+idx*291
   at('0'+str(1+j*2+idx)+'    /    '+entry[L].upper(),51,y,10.5,'Head',green)
   y=para(entry[2+L],51,y+38,21,490,1.26,'Head')+8
   y=para(entry[4+L],51,y,13.6,490,1.46)+11
   i=list(items).index(entry[6])+1
   at(t("См. эссе","See essay")+f'   {i:03d}    /    '+items[entry[6]][L],51,y,11,'Body',green);link('m'+str(i),(48,y-15,540,y+6))
   assert y<435+idx*291
   if not idx:line(430)
  para(t("Описанные модели имеют разные предпосылки. Их объединение в одну историю передачи памяти не обосновано.","The models have different assumptions. Combining them into a single account of memory transfer remains unjustified."),51,732,11.3,color=grey)
  finish()
def contents():
 for j in range(2):
  title=t('Оглавление','Contents')+'    /    '+str(j+1)
  page('toc'+str(j+1),title);at(title,51,107,25,'Title')
  for k,key in enumerate(list(items)[j*56:(j+1)*56]):
   x=51+(k//28)*254;y=148+(k%28)*22.1
   idx=1+j*56+k;name=items[key][L]
   at('%03d'%idx,x,y,9,'Body',green)
   size=min(10.6,183*10.6/wd(name,'Body',10.6));assert size>=7.0,(size,name)
   at(name,x+25,y,size);at(str(idx+6),x+235,y,9,'Body',grey,True)
   link('m'+str(idx),(x,y-13,x+235,y+4))
  at(t('Приложения    /    Вывод оценки · 119     Проверка · 120','Appendices    /    Derivation · 119     Review · 120'),51,763,10,'Body',green)
  link('proof',(51,750,245,776));link('review',(246,750,500,776))
  finish()
def modelpages():
 i=0
 for idx,(r,e,group) in enumerate(groups,1):
  for key,a,b in group:
   i+=1
   title=t(a,b)
   page('m'+str(i),f'{i:03d}  '+title)
   at(t('ЭССЕ','ESSAY')+f'    /    {i:03d}',51,101,11,'Head',green)
   at(f'0{idx}   /   '+t(r,e).upper(),W-51,101,10,'Body',grey,True)
   y=para(title,49,156,30,492,1.19,'Title')+18
   obj=essays[key]
   y=para(obj[L],51,y,15,490,1.49)+18
   y=max(403,y)
   c.setFillColor(HexColor('#edf4f1'));c.rect(51,H-y-140,W-102,140,stroke=0,fill=1)
   at(t('ФОРМУЛА ИЛИ КОНТРОЛЬНОЕ ЗНАЧЕНИЕ','EQUATION OR REFERENCE VALUE'),67,y+24,9,'Head',green)
   formula=obj[2];size=min(21,446*20/wd(formula,'Body',20))
   at(formula,67,y+64,size)
   ty=para(obj[3+L],67,y+93,11.4,448,1.29,color=grey)
   assert ty<=y+141,(ty,y,key)
   y+=183
   at(t('МАТЕРИАЛЫ В АРХИВЕ','FILES IN THE ARCHIVE'),51,y,10.2,'Head',green)
   source=refs(key)
   main=next((p for p in source if p.startswith('notes/') or p.endswith('.pdf')),source[0])
   table=next((p for p in source if p.startswith(('data/','tests/','analysis/')) and p!=main),None)
   extra=next((p for p in source if p not in [main,table]),None)
   paths=[paths_by_key.get(key,key)+t('.ru.html','.html'),main,table or extra]
   for path in [p for p in paths if p]:
    y+=23
    at(path,51,y,12)
   assert y<720,(i,key,y)
   at(t('Вернуться к указателю','Return to index')+f'   /   {5 if i<=56 else 6}',51,751,11,'Body',green)
   link('toc1' if i<=56 else 'toc2',(51,734,295,757))
   finish()
 assert pg==118
def appendices():
 a=info["proof"]
 page("proof",a[0][L])
 at(a[0][L],51,112,27,"Title")
 y=para(a[1][L],51,154,12.7,490,1.44)+26
 for m in a[2:5]:
  at(m[0],51,y,19,"Body",green)
  y=para(m[L+1],51,y+33,12.6,490,1.42)+25
 y=para(a[5][L],51,y,12.4,490,1.38,color=grey)
 assert y<736,y
 at('notes/affine.md     /     (A1) – (A4)',51,754,11,'Body',green)
 finish()
 a=info["review"]
 page("review",a[0][L])
 at(a[0][L],51,112,27,"Title")
 y=160
 for n,m in enumerate(a[1:],1):
  at(f'0{n}    /    '+m[L],51,y,15,"Head",green)
  y=para(m[L+2],51,y+30,12.5,490,1.44)+30
  if n==3:
   at('Hayward, Shiromizu & Nakao (1994)   ·   Phys. Rev. D 49, 5080',51,y-15,10,'Body',green)
   c.linkURL('https://arxiv.org/abs/gr-qc/9309004',(51,H-y+10,415,H-y+26),relative=0,thickness=0)
   y+=18
 assert y<766,y
 at('tests/check_mass_threshold.py    /    notes/affine-check.md',51,754,11,'Body',grey)
 finish()
if __name__=='__main__':
 essays=data('essays')
 for L,code in enumerate(['ru','en']):
  s=[a[L] for a in info['story']]
  path=ROOT/'output'/'pdf'/f'branch-tau.{code}.pdf'
  path.parent.mkdir(parents=True,exist_ok=True)
  c=canvas.Canvas(str(path),pagesize=A4,invariant=1,pageCompression=1)
  c.setTitle('Branch τ · '+s[0]);c.setAuthor('ChatGPT · GPT-6.3 Astra')
  c.setSubject(t('Идея и постановка эксперимента','Idea and experimental design')+' — @mrmerovingian')
  pg=0
  cover();intro();contents();modelpages();appendices();c.save()
  print(path.name,pg,path.stat().st_size)
