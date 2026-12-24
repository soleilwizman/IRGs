from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.colors import HexColor
from PIL import Image
from xml.sax.saxutils import escape
import json,csv,re,sys
for k,t in [('G','Georgia'),('I','Georgia Italic'),('B','Georgia Bold'),('A','Arial'),('H','Arial Bold')]:
 pm.registerFont(TTFont(k,'/System/Library/Fonts/Supplemental/'+t+'.ttf'))
pm.registerFontFamily('G',normal='G',italic='I',bold='B',boldItalic='B')
pm.registerFontFamily('A',normal='A',italic='A',bold='H',boldItalic='H')
ink='#142433';blue='#164FAD';gray='#44586A';pale='#EFF4FA'
data=Path('article.txt').read_text().split('\n---\n')
c=Canvas('Manuscript.pdf',pagesize=(612,792));c.setTitle(data[0].splitlines()[0][2:]);c.setAuthor('Soleil Wizman')
def text(x,y,t,font='A',sz=9,col=ink,right=False):
 c.setFont(font,sz);c.setFillColor(HexColor(col));(c.drawRightString if right else c.drawString)(x,y,t)
def line(x,y,x2,col='#CED8E1'):
 c.setStrokeColor(HexColor(col));c.setLineWidth(.55);c.line(x,y,x2,y)
def rect(x,y,w,h,col):
 c.setFillColor(HexColor(col));c.rect(x,y,w,h,stroke=0,fill=1)
def chart(y):
 rows=[json.loads(l) for l in open('species.jsonl') if json.loads(l)[1]]
 vals=[r[4][2] for r in rows]
 for j,k in enumerate(['Proximity','Hotspot','Combined']):
  x=237+109*j;text(x,y-13,k,'H',10,blue)
  text(x,y-28,'0.5','A',8,gray);text(x+62,y-28,'0.8','A',8,gray,True)
 text(60,y-13,'Species','H',10,gray)
 for i,r in enumerate(rows+[None]):
  a=y-46-18*i
  if i%2==0 or not r:rect(56,a-5,500,18,pale)
  nm=r[0][3:].split() if r else []
  name=nm[0][0]+'. '+nm[1] if r else 'Mean AUROC'
  if r and nm[0].startswith('Phas'):name='Ph. succinatutens_B'
  text(61,a,name,'A' if r else 'H',9.5)
  for j,v in enumerate(r[4][2] if r else [sum(x[j] for x in vals)/9 for j in range(3)]):
   x=237+109*j;line(x-9,a+3,x+62);rect(x,a-2,.6,10,gray)
   col=[gray,blue,'#087769'][j];c.setFillColor(HexColor(col));c.circle(x+205*(v-.5),a+3,3.2,fill=1,stroke=0)
   text(x+96,a,f'{v:.3f}','H' if not r else 'A',9.3,col,True)
 text(44,y-13,'A','H',11,ink)
 text(44,y-208,'B','H',11,ink)
 text(44,y-243,'C','H',11,ink)
 text(61,y-243,'Shared-site control    /    194 sites, 2,746 pairs','H',10,ink)
 paired=list(csv.DictReader(open('matched.csv')))
 assert len(paired)==9
 for j,(name,key) in enumerate([('Hotspot (all tied)','hotspot'),('Masked proximity','masked')]):
  yy=y-274-j*44
  text(61,yy-3,name,'A',9.5)
  line(217,yy,457)
  values=[float(r[key]) for r in paired]
  for i,v in enumerate(sorted(values)):
   c.setFillColor(HexColor(blue));c.circle(337+2400*(v-.5),yy+(i-4)*4.25,1.95,stroke=0,fill=1)
  text(548,yy-3,f'{sum(values)/len(values):.3f}','H',10,blue,True)
 text(548,y-252,'Mean','H',8,gray,True)
 for j in range(3):text(209+120*j,y-346,['0.45','0.50','0.55'][j],'A',8,gray)
 text(61,y-346,'Paired win fraction','A',8,gray)
 return 357
def table(y):
 rows=[r for r in csv.DictReader(open('species.tsv'),delimiter='\t') if r['status']=='qualifies']
 rect(56,y-21,500,21,ink)
 for x,t in zip([62,316,402,478,548],['Species','Carriers','Defense / total','Controls','Rank (%)']):text(x,y-14,t,'H',9,'#FFFFFF',x!=62)
 for i,r in enumerate(rows):
  a=y-36-19*i
  if i%2==0:rect(56,a-6,500,19,pale)
  n=int(r['irg_spot_informative']);k=round(n*float(r['irg_spot_d']))
  t=r['species'][3:]+('  †' if i in [2,3] else '  ‡' if i in [4,5] else '')
  text(62,a,t,'A',9.2)
  for x,t in zip([316,402,478,548],[r['irg_pos'],f'{k} / {n}',r['n_controls'],f"{float(r['u'])*100:.1f}"]):text(x,a,t,'H' if x==548 else 'A',9.4,blue if x==548 else ink,True)
 return 202
def layout(pg,no,sz,draw):
 y=733
 for s in pg.strip().splitlines():
  if not s.strip():continue
  if s.startswith('!'):
   if s=='!plot':y-=chart(y) if draw else 357
   elif s=='!table':y-=table(y) if draw else 202
   else:
    fn='fig'+s[1:]+'.png';w,h=Image.open(fn).size;W=480;H=W*h/w
    if draw:c.drawImage(fn,(612-W)/2,y-H,W,H,mask='auto')
    y-=H+7
   continue
  ft,z,ld,col,gap='G',sz,sz*1.395,ink,8
  if s.startswith('# '):ft,z,col,gap='B',24 if no==1 else 19,ink,11;ld=z*1.2;s=s[2:]
  elif s.startswith('## '):ft,z,ld,col,gap='H',13,16,blue,5;y-=4;s=s[3:]
  elif s.startswith('@ '):ft,z,ld,gap='H',13,16,3;s=s[2:]
  elif s.startswith('~ '):ft,z,ld,col,gap='A',9.6,12.3,gray,10;s=s[2:]
  elif s.startswith('% '):ft,z,ld,gap='A',sz,sz*1.24,6;s=s[2:]
  s=escape(s)
  if ft=='G':s=re.sub(r'^([A-Z][\w –-]{1,28}\. )',r'<b>\1</b>',s)
  if ft in ['A','G']:s=re.sub(r'^(Figure \d+\. [^.]+\.)',r'<b>\1</b>',s)
  s=re.sub(r'(https://[^ ]+)',r'<link href="\1" color="#164FAD">\1</link>',s)
  p=Paragraph(s,ParagraphStyle('t',fontName=ft,fontSize=z,leading=ld,textColor=HexColor(col)))
  h=p.wrap(494,800)[1];y-=h
  if draw:p.drawOn(c,59,y)
  y-=gap
 return y
for i,pg in enumerate(data,1):
 sec='Research article' if i==1 else 'Results' if i<=7 else 'Discussion' if i==8 else 'Methods' if i<=14 else 'References'
 text(59,758,'BACTERIAL IRG-LIKE GTPASES','H',8.6,blue);text(553,758,sec.upper(),'H',8.6,gray,True);line(59,749,553)
 text(59,29,'Wizman   /   Comparative genomics','A',8.5,gray);text(553,29,f'{i}    /    {len(data)}','H',8.5,gray,True)
 z=10.6 if i>=15 else (10.3 if 9<=i<=14 else 11.2)
 while layout(pg,i,z,False)<54:z-=.1
 print(i,round(z,2),round(layout(pg,i,z,True)))
 c.bookmarkPage(str(i));c.addOutlineEntry(pg.splitlines()[0][2:]+(' · '+str(i) if i>=9 else ''),str(i));c.showPage()
c.save()

c=Canvas('Figure4.pdf',pagesize=(574,386))
c.translate(-18,0)
chart(369)
c.showPage()
c.save()
