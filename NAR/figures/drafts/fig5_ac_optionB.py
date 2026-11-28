import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, sys
from matplotlib.patches import Polygon, Rectangle, Patch
plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.linewidth':0.6,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False})
CL=['COLO829','H1437','H2009','HCC1395','HCC1937','HCC1954','HG008']
G=['TP53','BRCA1','CDKN2A','PTEN','RB1','B2M','LRP1B','NF1']
# per cell line: (ONT runs, PacBio runs)
NRUN={'COLO829':(2,1),'H1437':(1,1),'H2009':(1,1),'HCC1395':(2,1),'HCC1937':(1,1),'HCC1954':(1,1),'HG008':(1,0)}
# (gene,cell): (class, label, ont_hits, pb_hits)
E={('TP53','H1437'):('hit','R267P',1,1),('TP53','H2009'):('hit','R273L',1,1),('TP53','HCC1395'):('hit','R175H',2,1),
('TP53','HCC1937'):('hit','R306*',1,1),('TP53','HCC1954'):('hit','Y163C',1,1),('TP53','HG008'):('hit','K132T',1,0),
('BRCA1','HCC1395'):('hit','R1751*',2,0),('BRCA1','HCC1937'):('hit','5382insC',1,1),
('CDKN2A','COLO829'):('hit','A68fs',2,1),('CDKN2A','H1437'):('del','',1,1),('CDKN2A','HCC1395'):('del','',2,1),('CDKN2A','HG008'):('hit','splice',1,0),
('PTEN','COLO829'):('hit','splice',0,1),('PTEN','HCC1395'):('del','',1,1),('PTEN','HCC1937'):('del','',1,1),
('RB1','H2009'):('del','',1,1),('RB1','HCC1937'):('hit','splice',1,1),
('B2M','H2009'):('cis','',1,1),('LRP1B','HCC1937'):('cis','',1,1),('NF1','HG008'):('hit','K296T',1,0)}
C={'hit':'#3B4992','del':'#EE0000','cis':'#E08A2E'}
fig=plt.figure(figsize=(7.1,2.9)); gs=fig.add_gridspec(1,2,width_ratios=[1.25,1],wspace=0.35)
ax=fig.add_subplot(gs[0])
for r,g in enumerate(G):
  for c,cl in enumerate(CL):
    x0,y0,w,h=c-0.45,r-0.42,0.9,0.84
    ax.add_patch(Rectangle((x0,y0),w,h,fc='#F2F1ED',ec='white',lw=0.8))
    e=E.get((g,cl))
    if not e: continue
    no,npb=NRUN[cl]; col=C[e[0]]
    # upper-left triangle = nanopore, lower-right = PacBio HiFi; light tint if missed on that platform
    fo=col if e[2]==no else col+'55'; fp=fo if npb==0 else (col if e[3]==npb else col+'55')
    ul=Rectangle((x0,y0),w/2,h,fc=fo,ec='white',lw=0.6)
    lr=Rectangle((x0+w/2,y0),w/2,h,fc=fp,ec='white',lw=0.6)
    ax.add_patch(ul); ax.add_patch(lr)
    if e[1]: ax.text(c,r,e[1],ha='center',va='center',fontsize=5,color='white',fontweight='bold')
ax.set_xlim(-0.55,len(CL)-0.45); ax.set_ylim(len(G)-0.5,-0.5)
ax.set_xticks(range(len(CL))); ax.set_xticklabels(CL,rotation=35,ha='right',fontsize=6.3)
ax.set_yticks(range(len(G))); ax.set_yticklabels(G,fontstyle='italic',fontsize=6.5)
for s in ['left','bottom']: ax.spines[s].set_visible(False)
ax.tick_params(length=0)
ax.legend(handles=[Patch(fc=C['hit'],label='Hit + LOH'),Patch(fc=C['del'],label='Homozygous deletion'),Patch(fc=C['cis'],label='Two hits in cis + LOH')],
  ncol=3,fontsize=5.8,loc='lower left',bbox_to_anchor=(-0.02,1.0),handlelength=1,columnspacing=0.8)
ax.text(len(CL)-0.4,len(G)+0.9,'left half: nanopore | right half: PacBio HiFi | pale: not called in every run',fontsize=5.5,ha='right',color='#555')
ax.text(-0.17,1.12,'a',transform=ax.transAxes,fontweight='bold',fontsize=9)
# (c) dot plot % early per cell line, platform markers
T={'COLO829':[(6057,411,'o'),(5962,317,'o'),(6226,347,'s')],'H1437':[(7653,2467,'o'),(7584,2474,'s')],
'H2009':[(14644,7824,'o'),(11831,5444,'s')],'HCC1395':[(3372,4034,'o'),(4668,5104,'o'),(4387,5316,'s')],
'HCC1937':[(1363,2525,'o'),(1396,2311,'s')],'HCC1954':[(118,837,'o'),(114,787,'s')]}
ax=fig.add_subplot(gs[1]); names=list(T)
for i,cl in enumerate(names):
  ps=[100*e/(e+l) for e,l,_ in T[cl]]
  ax.plot([min(ps),max(ps)],[i,i],color='#cccccc',lw=3,solid_capstyle='round',zorder=1)
  for (e,l,m),p in zip(T[cl],ps):
    ax.scatter(p,i,marker=m,s=22,fc='#3B4992' if m=='o' else 'white',ec='#3B4992',lw=0.9,zorder=3)
  ax.text(103,i,f'n={sum(e+l for e,l,_ in T[cl]):,}',va='center',fontsize=5.5,color='#555')
ax.axvline(50,color='#bbbbbb',lw=0.6,ls='--')
ax.set_yticks(range(len(names))); ax.set_yticklabels(names,fontsize=6.5); ax.set_ylim(len(names)-0.5,-0.5)
ax.set_xlim(0,100); ax.set_xlabel('Early SNVs among timed SNVs in gained LOH (%)')
ax.scatter([],[],marker='o',fc='#3B4992',ec='#3B4992',label='nanopore'); ax.scatter([],[],marker='s',fc='white',ec='#3B4992',label='PacBio HiFi')
ax.legend(fontsize=6,loc='lower left',bbox_to_anchor=(0,1.0),ncol=2,handletextpad=0.2)
ax.text(-0.25,1.12,'c',transform=ax.transAxes,fontweight='bold',fontsize=9)
fig.savefig(sys.argv[1],dpi=250,bbox_inches='tight',facecolor='white')
