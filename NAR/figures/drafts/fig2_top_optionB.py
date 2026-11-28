import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, sys
out=sys.argv[1]
plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.linewidth':0.6,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False})
TOOLS=['HapCUT2','WhatsHap','LongPhase','LongPhase-TO']
F=[0.2,0.4,0.6,0.8,1.0]
ser={'HapCUT2':[.340,.262,.249,.273,.477],'WhatsHap':[.301,.235,.212,.216,.360],'LongPhase':[.068,.056,.049,.053,.103],'LongPhase-TO':[.083,.067,.058,.060,.096]}
pc={'HapCUT2':[.96,1.30,1.38,1.29,.67],'WhatsHap':[.92,1.29,1.46,1.38,.68],'LongPhase':[1.89,2.27,2.68,2.51,1.11],'LongPhase-TO':[2.25,2.73,3.32,3.14,2.56]}
ds=['COLO829 ONT','COLO829 NYGC','H1437 UCSC','H2009 UCSC','HCC1395 HKU','HCC1395 NYGC','HCC1937 UCSC','HCC1954 UCSC']
n50={'HapCUT2':[4645832,584415,7048644,5825292,1678506,275106,1447908,5927639],
'WhatsHap':[4635320,575997,7048644,5723430,1667777,270769,1420186,5908073],
'LongPhase':[4887010,570504,7729758,7217802,1754642,279702,1513047,5912510],
'LongPhase-TO':[9852371,1403687,19323318,23169348,16768123,13441849,25207324,6477286]}
# gray-before / color-after, matching Fig 3
ST={'HapCUT2':dict(c='#9a9a9a',m='^',ls='--',mfc='white'),'WhatsHap':dict(c='#9a9a9a',m='s',ls=':',mfc='white'),
    'LongPhase':dict(c='#555555',m='D',ls='-',mfc='white'),'LongPhase-TO':dict(c='#EE0000',m='o',ls='-',mfc='#EE0000')}
fig=plt.figure(figsize=(7.1,2.35))
gs=fig.add_gridspec(1,3,width_ratios=[1,1,1.55],wspace=0.55)
for k,(vals,yl,tt) in enumerate([(ser,'Switch error rate (%)','HG008 (nanopore)'),(pc,'Phase-correct N50 (Mb)','HG008 (nanopore)')]):
    ax=fig.add_subplot(gs[k])
    for t in TOOLS:
        s=ST[t]; ax.plot(F,vals[t],color=s['c'],marker=s['m'],ls=s['ls'],mfc=s['mfc'],mec=s['c'],ms=3.6,lw=1.4 if t=='LongPhase-TO' else 0.9,label=t,zorder=4 if t=='LongPhase-TO' else 2)
    ax.set_xticks(F); ax.set_xlabel('Tumor DNA fraction'); ax.set_ylabel(yl); ax.set_ylim(0,None)
    ax.set_title(tt,fontsize=7); ax.text(-0.3,1.08,'ab'[k],transform=ax.transAxes,fontweight='bold',fontsize=9)
    if k==0: ax.legend(fontsize=6,loc='upper left',handlelength=2.2)
ax=fig.add_subplot(gs[2]); y=np.arange(len(ds))[::-1]
for i in range(len(ds)):
    base=[n50[t][i]/1e6 for t in TOOLS[:3]]
    ax.plot([min(base),n50['LongPhase-TO'][i]/1e6],[y[i]]*2,color='#dddddd',lw=2.2,zorder=1,solid_capstyle='round')
    ax.text(32,y[i],f"{n50['LongPhase-TO'][i]/1e6/max(base):.1f}×",va='center',fontsize=6,color='#EE0000')
for t in TOOLS:
    s=ST[t]; ax.scatter([v/1e6 for v in n50[t]],y,marker=s['m'],s=16 if t=='LongPhase-TO' else 13,facecolor=s['mfc'],edgecolor=s['c'],lw=0.8,zorder=3)
ax.set_xscale('log'); ax.set_xlim(0.2,60); ax.set_xticks([0.3,1,3,10,30]); ax.set_xticklabels(['0.3','1','3','10','30'])
ax.set_yticks(y); ax.set_yticklabels(ds,fontsize=6.3); ax.set_xlabel('Block N50 (Mb, log scale)')
ax.set_title('Pure cell lines (nanopore)',fontsize=7); ax.text(32,y[0]+0.9,'fold',fontsize=5.5,color='#EE0000',ha='left')
ax.text(-0.32,1.08,'c',transform=ax.transAxes,fontweight='bold',fontsize=9)
fig.savefig(out,dpi=250,bbox_inches='tight',facecolor='white')
