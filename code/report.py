"""Generate the brief and standalone vector figures from the analysis tables."""
from reportlab.graphics import renderPDF, renderSVG
from reportlab.graphics.shapes import Drawing, String, Line, Circle, Rect
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.utils import simpleSplit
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

c = Canvas(str(ROOT/'docs/research_project_2.pdf'),pagesize=(596,842),invariant=True)
c.setTitle('Erv1C and cytochrome c | Model geometry and cluster selection')
c.setAuthor('Jagadrupa Sahoo')


def put(x,y,text,size=11,font=regular,color=navy):
    c.setFillColor(color)
    c.setFont(font,size)
    c.drawString(x,y,text)


def paragraph(y,text):
    for line in simpleSplit(text,regular,11,500):
        put(48,y,line)
        y -= 16
    return y


def page(n, title, section):
    put(48,790,'MANCHESTER    /    MSc BIOINFORMATICS AND SYSTEMS BIOLOGY',9,bold,teal)
    put(48,741,title,25,'Times-Bold')
    put(48,715,section,11,bold,grey)
    c.setStrokeColor(pale)
    c.line(48,57,548,57)
    put(48,37,'Jagadrupa Sahoo     /     Research Project 2     /     Erv1C and cytochrome c',9,regular,grey)
    put(525,37,f'{n} / 4',9,bold)
    c.linkURL('https://github.com/jagadrupa/erv1c-cytochrome-c',(48,27,480,52))


page(1,'Erv1C and cytochrome c','Do lower docking scores consistently coincide with shorter cofactor gaps?')
paragraph(679,'This project compares wild-type and variant Erv1C in complex with cytochrome c. I compared the final-round models to ask whether the choice of a single cluster for each orientation changes the answer. The HADDOCK score describes the whole complex. The gap measures the separation between a reported pair of atoms on FAD and haem.')
renderPDF.draw(figures['gaps'],c,48,310)
put(48,282,'Seven comparisons, two different patterns',15,bold)
paragraph(255,'The variant scored lower in every comparison. The gap shortened in three and lengthened in four. G6 stands out because both retained variant clusters give a longer gap. In G1 and G5, the direction changes with the cluster selected.')
paragraph(177,'A static model cannot establish the rate of electron transfer or the effect on reductase activity. This analysis describes the retained predictions and their sensitivity to selection.')
put(48,103,'Original supervision    Dr Hui Lu and Dr Steve Prince',10,bold,teal)
put(48,84,'Explore the 3D models at jagadrupa.github.io/erv1c-cytochrome-c/',10,regular,grey)
c.showPage()

page(2,'Do the rings meet at a right angle?','A direct measurement of the angle between FAD and haem')
paragraph(676,'The three contact models that also match the printed cofactor gap have angles from 83.7° to 87.7°. All three are wild type. The other six span 23.5° to 69.4°. Looking only at the easiest models to verify would give a misleadingly narrow view of the geometry.')
put(48,586,'Contact model',10,bold,grey)
put(189,586,'Parallel   0°',10,bold,grey)
put(400,586,'90°   Perpendicular',10,bold,grey)
for i,r in enumerate(read('data/results/orientations.csv')):
    y=556-26*i
    v=float(r['angle_deg'])
    color=teal if r['printed_gap_match']=='1' else navy
    put(48,y,r['group']+'   '+r['form'],11,regular,color)
    c.setFillColor(pale)
    c.rect(189,y,297,8,stroke=0,fill=1)
    c.setFillColor(color)
    c.rect(189,y,v*3.3,8,stroke=0,fill=1)
    put(510,y,f'{v:.1f}°',10,bold,color)
put(48,317,'Teal marks a match to the selected gap and atom labels. All nine match a contact report.',10,regular,grey)
put(48,271,'What can we recover from the contact reports?',14,bold)
paragraph(245,'Each of nine contact reports matched a unique candidate within a set of 20 coordinate exports. The check used 129 heavy-atom distances. The G1 variant matched an earlier export, so its identity as the final model remains uncertain.')
paragraph(168,'I fitted planes to the haem and nearer FAD ring systems. Changing the atoms used for either fit moved each angle by less than one degree. The broad range reflects different archived geometries. It cannot establish the frequency of each orientation in solution.')
put(48,86,'Open the interactive structure viewer',11,bold,teal)
c.linkURL('https://jagadrupa.github.io/erv1c-cytochrome-c/',(48,79,310,101))
c.showPage()

page(3,'How much depends on cluster choice?','Dissertation Tables 4 and 7, printed pages 24 and 30')
paragraph(678,'Nine wild-type and seven variant clusters appear in the final-round tables. Only G1, G5 and G6 contain both forms. Each has one wild-type reference. Pairing it with every reported variant in the same orientation yields seven comparisons.')
put(48,602,'Orientation',10,bold,grey)
put(145,602,'Variant cluster',10,bold,grey)
put(260,602,'Score change',10,bold,grey)
put(370,602,'Gap (Å)',10,bold,grey)
put(455,602,'dG (kcal/mol)',10,bold,grey)
for i,r in enumerate(pairs):
    y=578-21*i
    for x,t in zip((48,145,260,370,455),(r['group'],r['variant']+(' *' if int(r['selected']) else ''),
             r['delta_haddock'],f"{float(r['delta_distance_A']):+.3f}",r['delta_predicted_dG_kcal_mol'])):
        put(x,y,t,10,bold if int(r['selected']) else regular)
put(48,423,'* Original selection. All changes are variant minus wild type. Binding energies are predictions.',10,regular,grey)
renderPDF.draw(figures['selections'],c,48,236)
paragraph(217,'Choosing one variant for each orientation gives 2 × 3 × 2 = 12 combinations. Four reproduce the original pattern of two shorter gaps. Six give one shorter gap and two give none. These counts describe the available choices. They do not assign probabilities to structures.')
paragraph(128,'The comparisons reuse wild-type references. Treating clusters as independent biological replicates would overstate the evidence. The reported score spreads are retained in the data without assuming they are standard errors.')
c.showPage()

page(4,'Can the archived files verify the gaps?','Coordinate audit and reconciliation of the dissertation tables')
paragraph(678,'I checked 34 numbered coordinate exports from the HD3 and MD3 folders. Eighteen contained the named cofactor atoms. For each reported pair I calculated the shortest distance between those labels across cofactor copies, then searched the corresponding folder for agreement at the precision of the printed table.')
renderPDF.draw(figures['coverage'],c,48,412)
put(48,387,'Five compatible values, eleven unresolved',14,bold)
paragraph(361,'A numeric match does not establish that the exact original file was recovered. Missing matches could reflect different cluster members, file versions, atom labels or measurement conventions. Only one of the six selected rows in the three matched orientations agreed under this check. No complete selected pair was verified.')
put(48,267,'Where the source tables disagree',14,bold)
paragraph(241,'The G5 wild-type score is -67.8 in Table 4 and -67.5 in Table 8. This changes the paired score difference from -10.2 to -10.5 without reversing it. For G6, Table 7 names C2 and C3C while Table 8 names N3 and C2D for the same variant gap. Both versions are preserved.')
paragraph(150,'The next step is to recover the exact model identifiers and the original ChimeraX atom selections. Until then, the comparison rests on the printed measurements. The repository includes the numerical audit and code, with raw laboratory files kept separate.')
c.showPage()
c.save()
