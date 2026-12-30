"""Optional vector charts. Usage: python figures.py [output_directory].
Requires ReportLab and the DejaVu Sans fonts supplied with Matplotlib.
"""
from pathlib import Path
from statistics import mean
import csv,sys
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor,white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import os
if 'DEJAVU_DIR' in os.environ:
    F=Path(os.environ['DEJAVU_DIR'])
else:
    import matplotlib
    F=Path(matplotlib.get_data_path())/'fonts'/'ttf'
for k,fn in [('R','DejaVuSans.ttf'),('B','DejaVuSans-Bold.ttf')]:
    pdfmetrics.registerFont(TTFont(k,str(F/fn)))
dest=Path(sys.argv[1]) if len(sys.argv)>1 else Path('figures')
dest.mkdir(parents=True,exist_ok=True)
def read(stem):
    with (Path(__file__).parent/'data'/f'{stem}.csv').open(encoding='utf-8') as f:
        return list(csv.DictReader(f))
def begin(name,h,title):
    global c
    c=Canvas(str(dest/(name+'.pdf')),pagesize=(452,h),invariant=True,initialFontName='R')
    c.setAuthor('Wenjie Liu')
    c.setTitle(title)
ink,blue,grey,light='#141E28','#12537B','#495766','#DBE0E4'
def line(x,y,u,v,col=light,w=.5):
    c.setLineWidth(w);c.setStrokeColor(HexColor(col));c.line(x,y,u,v)
def label(x,y,s,size=8.7,b=False,align='l',col=ink):
    c.setFont('B' if b else 'R',size)
    c.setFillColor(HexColor(col))
    {'l':c.drawString,'c':c.drawCentredString,'r':c.drawRightString}[align](x,y,s)
def symbol(x,y,k='dot',col=blue,r=2.4):
    c.setStrokeColor(HexColor(col));c.setLineWidth(.95)
    c.setFillColor(white if k=='open' else HexColor(col))
    if k=='diamond':
        p=c.beginPath();p.moveTo(x,y+r);p.lineTo(x+r,y);p.lineTo(x,y-r);p.lineTo(x-r,y);p.close()
        c.drawPath(p,fill=1,stroke=1)
    elif k=='square':c.rect(x-r,y-r,2*r,2*r,fill=1,stroke=0)
    else:c.circle(x,y,r,fill=1,stroke=1)
def signed(v,n=2):
    return f'{v:+.{n}f}'.replace('-','−')
def axis(x0,y1,x1,y2,lo,hi,ticks):
    pos=lambda u:x0+(x1-x0)*(u-lo)/(hi-lo)
    for t in ticks:
        line(pos(t),y1,pos(t),y2,grey if t==0 else light,.75 if t==0 else .55)
        label(pos(t),y1-11,str(t).replace('-','−'),8.2,align='c',col=grey)
    return pos
def parents():
    rows=read('selection')
    begin('starts',137,'Development score effect by starting program')
    for j,domain in enumerate(['EWT','GUM']):
        o=13+228*j
        label(o+8,127,domain+('   In domain' if j==0 else '   Transfer'),9.3,True)
        label(o+204,127,'Mean',8.4,True,'r')
        pos=axis(o+9,26,o+172,119,-3,5,range(-3,6))
        for i in range(4):
            y=108-i*23.5
            parent='S'+str(i+1)
            if not j:label(.2,y-3,parent,8.6,True)
            data={(int(r['replicate']),r['arm']):float(r['deployed']) for r in rows if r['corpus']==domain and r['parent']==parent and r['point']=='12'}
            ds=[data[a,'V']-data[a,'H'] for a in range(1,7)]
            for z,d in enumerate(ds):
                symbol(pos(d),y+(z-2.5)*3.0,'dot',blue,1.01)
            label(o+204,y-3,signed(mean(ds),2),8.5,True,'r',blue)
    label(226,1.8,'Difference in boundary F1 points  (scores visible − history only)',8.7,align='c')
    c.save()
def rigs():
    rows=read('bearing_pairs')
    begin('rigs',152,'Opening development summaries by test rig')
    label(0,142,'Draft',8.7,True)
    label(315,142,'Paderborn',8.5,True,'r')
    label(379,142,'Ottawa',8.5,True,'r')
    label(449,142,'Mean',8.5,True,'r')
    pos=axis(32,27,252,133,-20,70,range(-20,71,10))
    symbol(49,145,'open',ink);label(56,142,'Paderborn',8.6)
    symbol(120,145,'dot',blue);label(127,142,'Ottawa',8.6)
    for i in range(1,9):
        ds={r['split']:float(r['F'])-float(r['N']) for r in rows if int(r['group'])==i}
        y=127-(i-1)*13.5
        label(12,y-3,str(i),8.6,False,'c')
        line(pos(ds['P']),y,pos(ds['O']),y,'#8998A2',1)
        symbol(pos(ds['P']),y,'open',ink,2.5)
        symbol(pos(ds['O']),y,'dot',blue,2.2)
        for x,v in zip([315,379,449],[ds['P'],ds['O'],mean(ds.values())]):
            label(x,y-3,signed(v,2),8.5,x==449,'r')
    label(143,1.7,'Macro-F1 difference  (visible − masked)',8.6,align='c')
    c.save()
def motion():
    rows=read('cmu')
    names=['Basketball','Basketball signal','Directing traffic','Jumping','Running','Soccer','Walking','Washing windows']
    actions=[r['action'] for r in rows if r['candidate']=='Hold']
    begin('motion',164,'Motion error by action and forecast horizon')
    label(0,153,'Action',8.8,True)
    label(110,153,'Windows',8.6,True,'r')
    label(203,153,'Frame 10',8.9,True,'c');label(371,153,'Frame 25',8.9,True,'c')
    for h,x0 in [(10,127),(25,295)]:
        pos=axis(x0,32,x0+149,144,0,220,[0,50,100,150,200])
        for i,a in enumerate(actions):
            y=137.5-14.2*i
            group=[r for r in rows if r['action']==a]
            d={r['candidate']:float(r[f'E{h}_mm']) for r in group}
            if h==10:
                label(0,y-3,names[i],8.35)
                label(110,y-3,f"{int(group[0]['windows']):,}",8.35,align='r')
            xx=[pos(d[k]) for k in ['Hold','MSRGCN','PairLater']]
            line(min(xx),y,max(xx),y,'#ADB6BC',.9)
            symbol(xx[0],y+2.35,'open',grey,2.05);symbol(xx[1],y-2.35,'square',ink,2.2);symbol(xx[2],y,'diamond',blue,2.25)
    for x,k,t,cl in [(3,'open','Hold',grey),(47,'diamond','PairLater',blue),(109,'square','MSR-GCN',ink)]:
        symbol(x,6,k,cl,2.1);label(x+7,3,t,8.5)
    label(284,3,'Mean per-joint position error (mm)',8.6,align='c')
    c.save()
parents();rigs();motion()
