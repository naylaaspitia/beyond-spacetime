"""Vector figures for the review manuscript."""
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np
from geometry import out
from transition import leading,root
from pathlib import Path
import csv
base=Path(__file__).resolve().parent.parent
teal='#007568'
navy='#132f45'
gold='#b84f24'
gray='#536a79'
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.top':False,
 'axes.spines.right':False,'text.color':navy,'axes.labelcolor':navy,'axes.edgecolor':'#9aaab4',
 'xtick.color':gray,'ytick.color':gray,'axes.titleweight':'bold','pdf.fonttype':42})
def transition_plot():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.65))
    fig.subplots_adjust(left=.083,right=.983,top=.84,bottom=.23,wspace=.40)
    r=np.geomspace(.025,.25,200)
    e,o=leading(r)
    a.set_title('A    Two symmetry classes',loc='left',fontsize=9.3)
    a.plot(r,1e3*e,color=gold,label='Even',lw=1.65)
    a.plot(r,1e3*o,color=teal,label='Odd',lw=1.65)
    vals=list(csv.DictReader(open(out/'transition_plot.csv')))
    w=vals[::4]
    a.plot([float(c['r']) for c in w],[1e3*float(c['unconstrained_parity_min']) for c in w],marker='o',
           markerfacecolor='white',markeredgecolor=navy,ms=3,ls='none',label='Minimum, t = 0.01')
    a.axvline(root,ls='--',lw=.8,c=gray)
    a.set(xlim=(.025,.223),ylim=(0,3),xlabel='Scaled height  $r=h/t$',ylabel='Scaled power  $10^3 P/t^6$')
    a.text(root+.004,.13,'0.1048',fontsize=7,color=gray)
    a.legend(loc='upper left',frameon=False,fontsize=7.5,handlelength=1.5)
    b.set_title('B    Changing the noise metric',loc='left',fontsize=9.3)
    for hh,col,ls,label in [(1.,navy,'-','Unit'),(.25,teal,'--','Even cost 0.25'),(2.,gold,':','Even cost 2')]:
        b.plot(r,1e3*np.minimum(e/hh,o),ls=ls,c=col,lw=1.8,label=label)
    b.set(xlim=(.025,.223),ylim=(0,3),xlabel='Scaled height  $r=h/t$',ylabel='Scaled minimum  $10^3 P/t^6$')
    b.legend(loc='upper left',frameon=False,fontsize=7.5,handlelength=1.5)
    for ax in [a,b]:
        ax.set_xticks([.05,.1,.15,.20])
        ax.grid(axis='y',c='#dce7e8',lw=.55)
        ax.set_axisbelow(True)
    fig.savefig(base/'branches.pdf')
    plt.close(fig)

def geometry_plot():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.26))
    fig.subplots_adjust(left=.04,right=.975,top=.83,bottom=.23,wspace=.37)
    a.set_title('A    Fixed geometry',loc='left',fontsize=9.3)
    a.set_axis_off()
    a.set(xlim=(-1.28,1.28),ylim=(-.33,.85))
    q=np.array([[-1,0],[0,.62],[1,0]])
    for j in range(3):
        v=q[j];u=q[(j+1)%3]
        a.plot(*np.stack([v,u]).T,color=navy,linewidth=1.7)
        a.annotate('',xy=.58*u+.42*v,xytext=.44*u+.56*v,arrowprops=dict(arrowstyle='-|>',lw=1.25,color=navy))
    a.plot(q[:,0],q[:,1],'o',color=teal,ms=6)
    for v,t,dx,dy in zip(q,['A','B','C'],[-.16,-.035,.075],[-.04,.085,-.04]):
        a.text(v[0]+dx,v[1]+dy,t,weight='bold')
    a.text(-.74,.44,'$L_1$');a.text(.62,.44,'$L_2$');a.text(-.045,-.18,'$L_3$')
    a.text(0,-.41,'Each side carries two one-way links',ha='center',fontsize=7.6,color=gray)
    b.set_title('B    Near a line',loc='left',fontsize=9.3)
    b.set_axis_off()
    b.set(xlim=(-1.28,1.28),ylim=(-.33,.85))
    b.plot([-1,0,1,-1],[0,.265,0,0],c=navy,lw=1.7)
    b.plot([0,0],[0,.265],c=gold,ls='--')
    b.plot([-1,0,1],[0,.265,0],'o',color=teal,ms=6)
    b.text(.025,.08,'$a h$',color=gold,fontsize=8)
    b.text(-1.16,-.04,'A',weight='bold');b.text(-.035,.35,'B',weight='bold');b.text(1.07,-.04,'C',weight='bold')
    b.annotate('',xy=(1,-.18),xytext=(-1,-.18),arrowprops=dict(arrowstyle='<->',lw=.8,color=gray))
    b.text(0,-.19,' $2a$ ',ha='center',va='center',bbox=dict(facecolor='white',edgecolor='none',pad=.5))
    b.text(0,-.41,'$t=ka$    and    $h=rt$',ha='center',fontsize=8.4,color=gray)
    b.text(0,.64,'Reflection exchanges A and C',ha='center',fontsize=7.6,color=gray)
    fig.savefig(base/'geometry.pdf')
    plt.close(fig)
def scalar_plot():
    from scalars import alpha0
    fig,(left,right)=plt.subplots(1,2,figsize=(7.1,2.9))
    fig.subplots_adjust(left=.095,right=.975,top=.85,bottom=.22,wspace=.40)
    left.set_title('A    Scalar pattern overlap',loc='left',fontsize=9.3)
    alpha=np.linspace(35,145,301)
    Q=(1-2*np.cos(np.radians(alpha)))**2
    rho=(-1+5*Q/9)/np.sqrt((1+13*Q/27)*(1+Q))
    left.axhline(0,c=gray,lw=.8)
    left.plot(alpha,rho,color=teal,lw=1.75)
    left.axvline(alpha0,ls='--',c=gold,lw=.8)
    left.plot(alpha0,0,marker='o',c=gold,ms=4.5)
    left.text(alpha0+3,-.29,'99.84°',fontsize=8.5,color=gold)
    left.plot(60,-1,marker='o',c=navy,ms=4.5)
    left.text(43,-.66,'Equal arms',fontsize=7.3,color=navy)
    left.set(xlim=(35,145),ylim=(-1.10,.66),xlabel='Apex angle (degrees)',ylabel='Limiting overlap  $\\rho$')
    left.set_xticks([40,60,80,100,120,140])
    right.set_title('B    Angle at zero overlap',loc='left',fontsize=9.3)
    with open(out/'scalar_angles.csv') as f: vals=list(csv.DictReader(f))
    xx=[float(r['x']) for r in vals]
    for name,col,mark,ls,legend in [('apex_m18',teal,'o','-','Uniform sky'),('anisotropic_deg',gold,'s','--','Weighted sky')]:
        right.plot(xx,[float(r[name]) for r in vals],c=col,ls=ls,lw=1.25,ms=3.5,marker=mark,label=legend)
    right.set(xlabel='Frequency parameter  $x$',ylabel='Apex angle (degrees)',xlim=(-.03,1.03),ylim=(91.8,100.55))
    right.legend(loc='lower left',frameon=False,fontsize=7.5,handlelength=1.5)
    for a in [left,right]:
        a.grid(axis='y',c='#dce7e8',lw=.55)
        a.set_axisbelow(True)
    fig.savefig(base/'scalars.pdf')
    plt.close(fig)

def run():
    geometry_plot()
    transition_plot()
    scalar_plot()
if __name__=='__main__':run()
