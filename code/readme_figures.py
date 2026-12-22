"""Build standalone SVG panels for the repository README."""
from reportlab.graphics import renderSVG
from reportlab.graphics.shapes import Drawing, String, Line, Circle, Rect
from reportlab.lib.colors import HexColor
from analyse import ROOT, read
from collections import Counter

navy, teal, amber, grey, pale, white = map(HexColor,
    ['#142E46','#00766B','#AE491D','#496077','#DFE9EE','#FFFFFF'])
regular, bold = 'Helvetica', 'Helvetica-Bold'
pairs = read('data/results/pairs.csv')
checks = read('data/results/coordinate_checks.csv')
counts = Counter(int(r['shorter_gaps']) for r in read('data/results/selections.csv'))


def label(d, x, y, text, size=10, color=navy, font=regular, align='start'):
    d.add(String(x,y,text,fontName=font,fontSize=size,fillColor=color,textAnchor=align))


def chart(height):
    d = Drawing(500,height)
    d.add(Rect(0,0,500,height,fillColor=white,strokeColor=None))
    return d


def gaps():
    d = chart(280)
    label(d,12,258,'Variant minus wild type',13,navy,bold)
    label(d,488,258,'FAD to haem distance (Å)',10,grey,regular,'end')
    for n in range(-2,6):
        x = 245 + n*37
        d.add(Line(x,40,x,228,strokeColor=grey if n==0 else pale,strokeWidth=0.8))
        label(d,x,233,str(n),9,grey,regular,'middle')
    for i,r in enumerate(pairs):
        y = 212 - 26*i
        v = float(r['delta_distance_A'])
        color = teal if v < 0 else amber
        label(d,12,y-3,r['group'],10,navy,bold)
        label(d,39,y-3,'Cluster '+r['variant'],10,grey)
        x = 245 + 37*v
        d.add(Line(245,y,x,y,strokeColor=color,strokeWidth=2))
        d.add(Circle(x,y,4.2,strokeColor=color,fillColor=color if int(r['selected']) else white,strokeWidth=1.6))
        label(d,x+8 if v>0 else x-8,y-3,f'{v:+.3f}',9,color,bold,'start' if v>0 else 'end')
    label(d,12,13,'Filled circles mark the dissertation selections. Open circles show other final-round clusters.',10,grey)
    return d


def choices():
    d = chart(158)
    label(d,12,135,'How many of the three gaps become shorter?',13,navy,bold)
    for k in range(4):
        y = 107-26*k
        label(d,12,y-3,str(k)+' of 3',10,grey)
        d.add(Rect(64,y-6,counts[k]*58,12,strokeColor=None,fillColor=teal if k==2 else navy))
        label(d,72+counts[k]*58,y-3,str(counts[k])+' selections',10,navy,bold)
    return d


def coverage():
    d = chart(175)
    label(d,12,151,'Reported distances with a coordinate match',13,navy,bold)
    for i,form in enumerate(['WT','variant']):
        subset = [r for r in checks if r['form']==form]
        y=105-i*47
        label(d,12,y,'Wild type' if not i else 'Variant',10,grey,bold)
        for j,r in enumerate(subset):
            x=82+40*j
            ok=bool(r['compatible_files'])
            d.add(Rect(x,y-8,37,24,fillColor=teal if ok else pale,strokeColor=None))
            label(d,x+18.5,y,r['group']+'.'+r['cluster'],9,white if ok else navy,bold,'middle')
        label(d,484,y,f"{sum(bool(r['compatible_files']) for r in subset)} / {len(subset)}",11,navy,bold,'end')
    label(d,12,16,'Each tile identifies group.cluster. Teal indicates agreement within 0.0005 Å for the named pair.',10,grey)
    return d


figures = {'gaps':gaps(), 'selections':choices(), 'coverage':coverage()}
for name, drawing in figures.items():
    renderSVG.drawToFile(drawing,str(ROOT/'figures'/f'{name}.svg'))
