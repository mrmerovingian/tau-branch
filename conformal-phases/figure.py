"""Vector diagram of the exact normal integral, with dimensionless axes."""
import math
from pathlib import Path
from reportlab.graphics.shapes import Drawing, Line, PolyLine, String
from reportlab.graphics import renderPDF, renderSVG
from reportlab.lib.colors import HexColor

def draw():
    d = Drawing(460, 142)
    bg, fg = HexColor('#c9ced5'), HexColor('#161a1d')
    def line(x, y, xx, yy, color):
        d.add(Line(x,y,xx,yy,strokeColor=color,strokeWidth=.55))
    def text(x,y,label,anchor='middle',color=fg):
        d.add(String(x,y,label,fontName="Helvetica", fontSize=9, fillColor=color,textAnchor=anchor))
    # Horizontal variable u = log(R/epsilon), R=1.
    for tick in (0, 2, 4, 6, 8, 10):
        line(28,20+tick*11,388,20+tick*11,bg)
        text(21,17+tick*11,str(tick),'end')
    for tick in (0,1,2,3,4,5):
        line(28+tick*72,20,28+tick*72,130,bg)
        text(28+tick*72,6,str(tick))
    line(28,20,388,20,fg)
    line(28,20,28,130,fg)
    for p,color,pattern in [(1.5,'#1b6257',[4,2]),(2,'#121417',None),(2.25,'#764cb0',[1.5,1.5])]:
        coords=[]
        for i in range(201):
            u=i/40
            energy=u if p==2 else -math.expm1((p-2)*u)/(2-p)
            coords.extend((28+72*u,20+11*energy))
        d.add(PolyLine(coords,strokeColor=HexColor(color),strokeWidth=1.8,strokeDashArray=pattern))
        text(396,coords[-1]-3,'p = '+str(p),'start',HexColor(color))
    return d

if __name__=='__main__':
    base=Path(__file__).resolve().parent
    diagram=draw()
    renderPDF.drawToFile(diagram,str(base/'integral.pdf'),invariant=1)
    renderSVG.drawToFile(diagram,str(base/'integral.svg'))
