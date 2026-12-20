"""Regenerate the optional vector illustration. Requires ReportLab."""
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor, white
import reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
for face in ("Vera", "VeraBd", "VeraIt"):
    pdfmetrics.registerFont(TTFont(face, str(Path(reportlab.__file__).parent / "fonts" / (face + ".ttf"))))
pdf = Canvas(str(Path(__file__).with_name("transition.pdf")), pagesize=(466,135), initialFontName="Vera",
             invariant=1, pageCompression=1)
pdf.setTitle("A forced exchange of restoring labels")
pdf.setAuthor("Shicheng Cao")
ink = "#192838"
teal = "#145958"
rust = "#893912"
def label(x,y,s,font="Vera",size=10,color=ink):
    pdf.setFillColor(HexColor(color))
    pdf.setFont(font,size)
    pdf.drawString(x,y,s)
def cell(x,y,value,kind):
    color, letter = {"minus":(teal,white),"plus":(rust,white),
                     "free":(ink,HexColor(ink))}[kind]
    pdf.setStrokeColor(HexColor(color))
    pdf.setFillColor(white if kind=="free" else HexColor(color))
    pdf.setLineWidth(.9)
    if kind=="plus":
        pdf.circle(x,y,10,stroke=1,fill=1)
    else:
        pdf.roundRect(x-10,y-10,20,20,2,stroke=1,fill=1)
    pdf.setFillColor(letter)
    pdf.setFont("VeraIt",14)
    pdf.drawCentredString(x,y-4.2,value)
for yy, title, seq, types, desc in [
  (116,"Original","bcdatuv","----+++","Three facet omissions"),
  (77,"Exchange","bcdztuv","---oo++","Only u and v give facets"),
  (38,"Forced","bcdzpuv","---+-++","The new restoring set is b, c, d, p")]:
    label(2,yy-3.4,title,"VeraBd",10)
    for j,(v,k) in enumerate(zip(seq,types)):
        cell(79+j*29,yy,v,{"-":"minus","+":"plus","o":"free"}[k])
    label(282,yy-3.3,desc,"Vera",9.45)
for x,y in [(166,116),(195,77)]:
    pdf.setStrokeColor(HexColor(ink))
    pdf.line(x,y-12,x,y-25)
    pdf.line(x,y-25,x-3,y-21)
    pdf.line(x,y-25,x+3,y-21)
for xx,sh,tx in [(64,"minus","Separating omission"),(219,"plus","Facet omission"),(342,"free","Neither")]:
    pdf.saveState()
    pdf.translate(xx,9)
    pdf.scale(.52,.52)
    cell(0,0,"",sh)
    pdf.restoreState()
    label(xx+11,6,tx,"Vera",9)
pdf.showPage()
pdf.save()
