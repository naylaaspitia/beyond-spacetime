"""Optional one-page Spanish guide. Run from the top level of the archive."""
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from math import sqrt, acos, degrees
from pathlib import Path
import csv,os
ft=Path(os.environ.get('DEJAVU_DIR','/usr/share/fonts/truetype/dejavu'))
for name,filename in [('r','DejaVuSans.ttf'),('b','DejaVuSans-Bold.ttf'),('ser','DejaVuSerif.ttf')]:
    pdfmetrics.registerFont(TTFont(name,str(ft/filename)))
W,H=A4
doc=canvas.Canvas('Beyond_Spacetime_Resumen_165_169.pdf',pagesize=A4,invariant=1)
doc.setTitle('Dos señales distintas, una lectura casi igual')
doc.setAuthor('Nayla Aspitia · Beyond Spacetime')
ink='#132F45'
teal='#006F65'
rust='#AD451D'
gray='#405A69'
soft='#EAF4F2'
linecol='#BCCDD0'
X=39
wide=W-2*X
def txt(xx,yy,st,size=10.5,font='r',color=ink,center=False):
    doc.setFillColor(HexColor(color)); doc.setFont(font,size)
    f=doc.drawCentredString if center else doc.drawString
    f(xx,H-yy,st)
    w=pdfmetrics.stringWidth(st,font,size)
    assert (xx+w/2 if center else xx+w)<W-12, st
def para(y,s,sz=10.6,col=ink,width=wide,x=X,ld=15.3,font='r'):
    lines=simpleSplit(s,font,sz,width)
    for i,a in enumerate(lines):txt(x,y+ld*i,a,sz,font,col)
    assert len(lines) <= {146:3,235:4,497:2,565:4,666:4,753:3}[y]
    return y+len(lines)*ld
def seg(x,y,a,b,c=linecol,w=.7):
    doc.setLineWidth(w);doc.setStrokeColor(HexColor(c))
    doc.line(x,H-y,a,H-b)
def box(x,y,w,h,col):
    doc.setFillColor(HexColor(col));doc.rect(x,H-y-h,w,h,stroke=0,fill=1)
def d(n,dig):
    return f'{n:.{dig}f}'.replace('.',',')
txt(X,39,'BEYOND SPACETIME    /    INVESTIGACIÓN 165–169',9.2,'b',teal)
txt(443,39,'21 de diciembre de 2026',8.65,'r',gray)
seg(X,49,W-X,49,teal,1.1)
txt(X,87,'Dos señales distintas,',25.9,'ser')
txt(X,119,'una lectura casi igual',25.9,'ser')
para(146,'Imaginá tres estaciones fijas que se envían luz láser. Combinamos las seis lecturas para reducir la respuesta a las ondas gravitacionales conocidas. ¿Podemos saber qué produjo la señal que queda?',11.25,gray,ld=16)
txt(X,214,'Lo que encontramos',14,'b',teal)
para(235,'Simulamos ondas que llegan por igual de todo el cielo. En un caso, las habituales se mezclan con una vibración hipotética en la dirección de avance. En el otro, solo hay una vibración hipotética que expande y contrae un anillo. Elegimos intensidades que, a baja frecuencia, dan la misma potencia en la primera aproximación para cualquier triángulo.',10.5)
box(X,299,wide,180,soft)
txt(X+14,319,'Diferencia al hacer el cálculo completo',11.3,'b')
txt(X+14,335,'En partes por millón, respecto de la segunda posibilidad',9.2,'r',gray)
with open('reproduce/results/mixture_precision.csv') as ff:
    rr=[row for row in csv.DictReader(ff) if row['x']=='.01' and row['m']=='12']
for idx,(s,label) in enumerate(zip([1,2**(1/6),(2/3)**(1/6)],['Equilátero','Isósceles más alto','Isósceles más bajo'])):
    xc=X+wide*(idx+.5)/3
    a=1/(2*s*s)
    height=sqrt(s*s-a*a)
    scale=53
    base=402
    V=[(xc-a*scale,base),(xc,base-height*scale),(xc+a*scale,base)]
    for ii in range(3):seg(*V[ii-1],*V[ii],ink,1.45)
    for u,v in V:
        doc.setFillColor(HexColor(teal));doc.circle(u,H-v,3.1,stroke=0,fill=1)
    txt(xc,422,label,9.25,'b',ink,True)
    txt(xc,448,d(float(rr[idx]['case_gap_ppm']),3),18.3,'b',rust,True)
    txt(xc,465,'partes por millón',8.55,'r',gray,True)
para(497,'Usamos la misma escala en las tres figuras. El producto de los lados se mantiene fijo y el parámetro de frecuencia x vale 0,01. Los dibujos muestran las proporciones del cálculo.',9.2,gray,ld=12.4)
txt(X,544,'¿Se pueden distinguir?',13.25,'b',teal)
para(565,'Con mediciones ideales y un cálculo más preciso, sí, para estos tres triángulos juntos. Pero si cada lectura pudiera variar apenas dos partes por millón hacia arriba o abajo, habría valores compatibles con ambas opciones. Ese margen es un ejemplo matemático. Falta medir el ruido de un instrumento real.',10.5)
txt(X,645,'Otra pista para poner a prueba',13.25,'b',teal)
para(666,'Cuando dos lados son iguales, hallamos un ángulo especial entre ellos, de unos 99,84°. A baja frecuencia, los dos patrones de respuesta a las vibraciones hipotéticas dejan de parecerse, en promedio, al comparar todo el cielo. El ángulo cambia si damos más peso a algunas direcciones. Una sola lectura sigue sin alcanzar para identificar las dos vibraciones.',10.45)
seg(X,733,W-X,733,teal,1)
para(753,'Usamos simulaciones y fórmulas. No hay evidencia aquí de ondas nuevas ni de una quinta dimensión. El paso siguiente es que alguien reproduzca la comparación con un programa propio.',10.2,ink,ld=14.4,font='b')
txt(X,807,'Nayla Aspitia    /    Borrador público para revisión    /    Cálculos y redacción con ChatGPT',8.6,'r',gray)
doc.showPage()
doc.save()
