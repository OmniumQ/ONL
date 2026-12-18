from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch
plt.rcParams['svg.fonttype']='none'
P=Path(__file__).resolve().parents[1]/'figures'
P.mkdir(exist_ok=True)
blue='#2C6390'; red='#A8464B'; graphite='#213146'; teal='#127D80'; faint='#B2C1CD'
for lang in ['TR','EN']:
    fig,ax=plt.subplots(figsize=(15,10),dpi=200)
    fig.patch.set_facecolor('white');ax.set_aspect('equal');ax.set_xlim(-4.05,8.15);ax.set_ylim(-.9,8.2);ax.axis('off')
    tr=lang=='TR'
    ax.text(-3.83,7.96,'Sayı Doğrusu ve ONL Ailesi' if tr else 'Number Line and the ONL Family',fontsize=23,fontweight='bold',color=graphite,va='top')
    ax.text(-3.83,7.48,'Tek ortak kaynak merkezi Ω₀ • yönler ve kaynak durumları' if tr else 'One common source center Ω₀ • directions and source states',fontsize=12,color='#52657A')
    rows=[(6.65,'Klasik' if tr else 'Classical'),(5.18,'ONL'),(3.71,'OMNL'),(2.24,'OONL'),(.65,'ONNL+')]
    xs=[-1.1,.7,2.5,4.3,6.1]
    for i,(y,name) in enumerate(rows):
        ax.text(-3.83,y,name,fontsize=15,fontweight='bold',va='center',color=graphite)
        for a,b in [(xs[0]-.8,xs[-1]+.8),(xs[-1]+.8,xs[0]-.8)]:
            ax.add_patch(FancyArrowPatch((a,y),(b,y),arrowstyle='-|>',lw=1.25,mutation_scale=11,color=graphite,zorder=1))
        if i<4:ax.plot([-3.83,7.3],[y-.685,y-.685],color='#E3E9EE',lw=.8)
        for j,x in enumerate(xs):
            label=['−2','−1','0' if i==0 else 'Ω₀','1','2'][j]
            if i==0:
                ax.plot([x,x],[y-.09,y+.09],color=graphite,lw=1.3);ax.text(x,y-.23,label,ha='center',va='top',fontsize=13,color=graphite)
            else:
                ax.plot(x,y,'o',color=teal if j==2 else graphite,ms=4,zorder=5)
                ax.text(x,y-.47 if i>=3 else y-.28,label,ha='center',va='top',fontsize=12,color=teal if j==2 else graphite,fontweight='bold' if j==2 else 'normal')
                if i==1:
                    for d,col,sg in [(-1,red,'−'),(1,blue,'+')]:
                        ax.add_patch(FancyArrowPatch((x+d*.12,y+.05),(x+d*.38,y+.05),arrowstyle='-|>',mutation_scale=10,lw=1.1,color=col))
                        ax.text(x+d*.28,y+.15,sg,ha='center',fontsize=11,color=col)
                    if j==2:
                        ax.text(x-.33,y-.15,'−0',ha='center',fontsize=9,color=red)
                        ax.text(x+.33,y-.15,'+0',ha='center',fontsize=9,color=blue)
                elif i==2:
                    for level in range(1,4):
                        yy=y+.16*level;w=.15+.11*level
                        ax.plot([x-w,x,x+w],[yy-.05,yy+.02,yy-.05],color=teal,lw=1.2,alpha=.9)
                        ax.text(x-w-.07,yy-.035,'−',ha='right',va='center',fontsize=9,color=red)
                        ax.text(x+w+.07,yy-.035,'+',ha='left',va='center',fontsize=9,color=blue)
                    ax.add_patch(FancyArrowPatch((x,y+.04),(x,y+.64),arrowstyle='-|>',mutation_scale=10,lw=1,color=graphite))
                else:
                    r=.35
                    ax.add_patch(Circle((x,y),r,edgecolor=teal,facecolor='#F4F9F9',lw=1.4,zorder=2))
                    ax.add_patch(Ellipse((x,y),r*2,r*.78,edgecolor=teal,facecolor='none',lw=.7,zorder=3))
                    ax.add_patch(Ellipse((x,y),r*.84,r*2,edgecolor=teal,facecolor='none',lw=.7,zorder=3))
                    for k,a in enumerate(np.linspace(0,2*np.pi,8,endpoint=False)):
                        color=blue if k%2==0 else red
                        ax.text(x+.255*np.cos(a),y+.255*np.sin(a),'+' if k%2==0 else '−',color=color,ha='center',va='center',fontsize=9,fontweight='bold',zorder=4)
                    ax.plot(x,y,'o',color=teal if j==2 else graphite,ms=3,zorder=6)
                    if i==4:
                        for k,a in enumerate([.38,1.12,2.18,2.8,3.72,5.4]):
                            p0=(x+.38*np.cos(a),y+.38*np.sin(a));p1=(x+.60*np.cos(a),y+.60*np.sin(a))
                            ax.add_patch(FancyArrowPatch(p0,p1,arrowstyle='-|>',mutation_scale=9,lw=.9,color=blue if k%2==0 else red))
    ax.text(-3.83,-.70,'Kavramsal yön gösterimi; ek boyut ve yönler örneklenmiştir.' if tr else 'Conceptual directional representation; additional dimensions and directions are illustrative.',fontsize=10,color='#52657A')
    for ext in ['svg','png']:
        fig.savefig(P/f'onl_family_number_lines_{lang}.{ext}',bbox_inches='tight',pad_inches=.2,dpi=220)
    plt.close(fig)
