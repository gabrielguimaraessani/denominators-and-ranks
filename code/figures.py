"""Regenerate the four English figures directly from the checked tables."""
from pathlib import Path
from csv import DictReader
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
project=Path(__file__).resolve().parents[1]
root=project/'manuscript'
with (project/'data/results.csv').open() as f:
    rows=list(DictReader(f))
N=len(rows)
navy,teal,orange,muted,ice='#132F49','#006F64','#BB531C','#536F83','#E5EDF2'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.6,'text.color':navy,'pdf.fonttype':42})
png=project/'figures'
png.mkdir(exist_ok=True)
def export(fig,name):
    fig.savefig(root/(name+'.pdf'),metadata={'CreationDate':None})
    fig.savefig(png/(name+'.png'),dpi=172)
    plt.close(fig)
def box(a,x,y,w,h,col):
    a.add_patch(FancyBboxPatch((x,y),w,h,fc=col,ec='none',boxstyle='round,pad=.004,rounding_size=.08'))
def txt(a,x,y,s,ha='center',col=navy,size=11,bold=False):
    a.text(x,y,s,ha=ha,va='center',color=col,size=size,weight='bold' if bold else 'normal')
fig=plt.figure(figsize=(10.3,4.24))
ax=fig.add_axes([.01,.0,.98,1]);ax.axis('off');ax.set(xlim=(0,15.5),ylim=(-.22,6.15))
txt(ax,.13,5.74,'How many curves have exact results?',ha='left',size=15.6,bold=True)
txt(ax,.13,5.2,'Both calculations use the same 164 curves with prime c and 1 ≤ t ≤ 500.',ha='left',size=11.4,col=muted)
for k,(label,base,total) in enumerate([
    ('Rank',sum(r['r0_min']==r['r0_max'] for r in rows),sum(int(r['rank_exact']) for r in rows)),
    ('Exponents of 2',sum(bool(r['e_previous']) for r in rows),sum(int(r['spectrum_exact']) for r in rows))]):
    y=4.44-2.12*k
    txt(ax,.13,y,label,ha='left',size=13,bold=True)
    txt(ax,15.22,y,f'+{total-base} additional curves',ha='right',col=teal,bold=True)
    for l,(n,col) in enumerate([(base,'#496B86'),(total,teal)]):
        yy=y-.73-.59*l
        txt(ax,.13,yy+.22,('Before','After')[l],ha='left',size=10.5,col=muted)
        box(ax,1.4,yy,13.80,.45,ice);box(ax,1.4,yy,13.80*n/N,.45,col)
        txt(ax,1.4+13.8*n/N-.15,yy+.225,n,ha='right',size=11,col='white',bold=True)
        txt(ax,15.01,yy+.225,str(N-n),ha='right',size=11,col=navy,bold=True)
txt(ax,.13,.10,'Gray indicates cases in which the bounds still differ.',ha='left',size=10.2,col=muted)
export(fig,'progress')
fig=plt.figure(figsize=(10.3,3.79))
a=fig.add_axes([.005,0,.99,1]);a.set(xlim=(-4.43,11.98),ylim=(-.4,5.93));a.axis('off')
txt(a,-4.23,5.45,'Which exponents of 2 occur in the denominator?',ha='left',size=15.2,bold=True)
txt(a,-4.23,4.76,'Green marks an exponent that occurs. A cross marks one proved impossible.',ha='left',size=11.3,col=muted)
for j in range(1,13):txt(a,j-.56,4.02,str(j),size=10.5,col=muted)
for x,l in [(-4.23,'t'),(-2.55,'Rank'),(-1.14,'2nd exp.')]:
    txt(a,x,4.02,l,ha='left' if l=='t' else 'center',size=10.3,col=muted)
for i,t in enumerate([256,384,325,486]):
    if t!=486:
        row=next(r for r in rows if int(r['t'])==t)
        assert row['e_min']==row['e_max'] and row['r_min']==row['r_max']
        e,rank=int(row['e_min']),row['r_min']
    else:e,rank=2,'≥ 2'
    y=3.31-i*.82
    txt(a,-4.23,y,t,ha='left',bold=True)
    txt(a,-2.55,y,rank)
    txt(a,-1.14,y,e,bold=True)
    for j in range(1,13):
        ok=j>=e or j==1
        box(a,j-1,y-.32,.88,.64,teal if ok else ice)
        if not ok:txt(a,j-.56,y,'×',col=muted,size=14)
txt(a,-4.23,.02,'All four sequences continue without gaps beyond 12. For t = 486, c is composite.',ha='left',col=muted,size=10.5)
export(fig,'exponents')


# Each cell shows an index giving the corresponding residue of t.
from pell import ROWS
fig=plt.figure(figsize=(10.3,2.38))
a=fig.add_axes([.005,0,.99,1]);a.set(xlim=(-1.55,16.4),ylim=(-.7,3.68));a.axis('off')
for n in range(16):
    txt(a,n+.43,3.17,n,size=11,col=muted)
txt(a,-1.42,3.17,'t mod 16',ha='left',size=9.5,col=muted)
seen=set()
for i,row in enumerate(ROWS):
    name,D,A,B,z,t,*_=row
    y=2.34-i*.9
    txt(a,-1.14,y,name,ha='left',bold=True)
    for n in range(16):box(a,n,y-.35,.86,.70,ice)
    for j in range(16 if i==0 else 4):
        n=t%16
        if i or j%2:
            if n in seen:raise ValueError('collision')
            seen.add(n)
            box(a,n,y-.35,.86,.70,[teal,navy,'#A84918'][i])
            txt(a,n+.43,y,j,col='white',bold=True)
        z,t=(A*z+D*B*t)%16,(B*z+A*t)%16
if seen!=set(range(16)):raise ValueError('coverage')
txt(a,-1.32,-.32,'Each colored cell gives an index j for which the sequence attains the residue above it.',ha='left',size=11.5,col=muted)
export(fig,'residues')

# Doubling sequence for the introductory example.
import csv
import numpy as np

ROOT=project/"stages"/"initial"
FIG=root
FIG.mkdir(exist_ok=True)
def rows(name):
    with (ROOT/"data"/name).open() as f:
        return list(csv.DictReader(f))
navy="#142f48"
mint="#007f76"
red="#b44930"
gold="#a96511"
gray="#506679"
rule="#dbe5ea"
blue="#396ba4"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"text.color":navy,
    "axes.labelcolor":gray,"axes.labelsize":10,"axes.spines.top":False,
    "axes.spines.right":False,"axes.spines.left":False,"axes.edgecolor":rule,
    "xtick.color":gray,"ytick.color":gray,"xtick.labelsize":9.5,"ytick.labelsize":9.5,
    "xtick.major.size":0,"ytick.major.size":0,"mathtext.fontset":"dejavusans",
    "pdf.fonttype":42,"pdf.compression":8,"axes.axisbelow":True})
def save(f,name):
    f.savefig(FIG/(name+".pdf"),bbox_inches="tight",pad_inches=.12,metadata={"CreationDate":None})
    f.savefig(png/(name+".png"),dpi=190,bbox_inches="tight",pad_inches=.12)
    plt.close(f)
def title(ax,s):
    ax.set_title(s,loc="left",fontsize=12.4,color=navy,fontweight="bold",pad=13)
def annotate(ax,x,y,s,color,off,align="left"):
    ax.annotate(s,(x,y),xytext=off,textcoords="offset points",
                ha=align,va="center",color=color,weight="bold",fontsize=9.6,
                arrowprops=dict(arrowstyle="-",color=color,shrinkB=5,lw=.9))
def growth():
    data=[a for a in rows("doublings.csv") if a["t"]=="1"]
    fig,(left,right)=plt.subplots(1,2,figsize=(9.6,3.44),gridspec_kw={"wspace":.29})
    title(left,"A   Solutions for c = 19")
    title(right,"B   Digits in the denominator")
    xx=np.linspace(np.sqrt(19)+.00000001,11.54,900)
    zz=np.sqrt((xx**2-19)*((xx+1)**2-19))
    left.plot(xx,zz,color=blue,lw=1.8)
    left.set(xlim=(4,11.8),ylim=(-5,132),xticks=[5,6,7,8,9,10,11],yticks=[0,30,60,90,120])
    left.grid(axis="y",color=rule,lw=.8)
    left.set_xlabel("Value of x",labelpad=6)
    left.set_ylabel(r"Value of $|z|$",labelpad=5)
    ns=np.arange(len(data))
    x=np.array([float(a["x_approx"]) for a in data])
    z=np.sqrt((x*x-19)*((x+1)**2-19))
    digits=[int(a["digits"]) for a in data]
    right.set_yscale("log")
    right.set_ylim(.57,3900)
    right.minorticks_off()
    right.set_yticks([1,10,100,1000],["1","10","100","1,000"])
    right.grid(axis="y",color=rule,lw=.8)
    right.set_xticks(ns,["P","2P","4P","8P","16P","32P","64P"])
    right.set_xlabel("Successive doublings",labelpad=6)
    right.plot(ns,digits,lw=1.6,c=mint)
    for n in ns:
        col=red if n==6 else mint
        left.scatter([x[n]],[z[n]],c=col,s=42,edgecolor="white",lw=.8,zorder=3)
        right.scatter([n],[digits[n]],c=col,s=51,edgecolor="white",lw=.9,zorder=3)
        right.annotate(str(digits[n]) if n<6 else "1,541",(n,digits[n]),
                        xytext=(0,8),textcoords="offset points",ha="center",fontsize=9.5,color=col,weight="bold")
    for n,s,off,align in [(0,"P",(0,32),"center"),(1,"2P",(22,-2),"left"),
                         (5,"32P",(-12,14),"right"),(6,"64P",(3,34),"center")]:
        annotate(left,x[n],z[n],s,red if n==6 else mint,off,align)
    save(fig,"doublings")

growth()
