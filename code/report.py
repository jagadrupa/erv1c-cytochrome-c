"""Write the manuscript plots and tables, then typeset the full report with XeLaTeX."""
import os
import math
import subprocess
from collections import Counter
from pathlib import Path
from statistics import median
import tempfile
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from analyse import ROOT, read

out = ROOT / 'figures'
docs = ROOT / 'docs'
font_manager.findfont('Times New Roman', fallback_to_default=False)
plt.rcParams.update({'font.family':'Times New Roman','font.size':10.5,'pdf.fonttype':42,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,
                     'axes.labelsize':11,'xtick.major.size':3,'ytick.major.size':0,
                     'axes.edgecolor':'#555555','text.color':'#181818'})
ink,blue,rust,grey = '#1f2629','#235877','#974428','#d7dde0'
def save(fig, name):
    fig.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.05,
                metadata={'CreationDate':None,'ModDate':None,'Creator':'RP2'})
    plt.close(fig)

def col(file):
    return read('data/results/'+file+'.csv')

def axes(ax):
    ax.spines['left'].set_visible(False)
    ax.grid(axis='x',color=grey,lw=.5)
    ax.set_axisbelow(True)

pairs=col('pairs')
poses=col('orientations')
scans=col('numbered_angles')
raw=read('data/final_round.csv')
sel=col('selections')
# Common origin and scale isolate the inclination from the viewing direction.
fig,axs=plt.subplots(1,len(poses),figsize=(6.55,1.31))
for ax,r in zip(axs,poses):
    theta=math.radians(float(r['angle_deg']))
    u,v=math.cos(theta),math.sin(theta)
    ax.plot([-.91,.91],[0,0],lw=1.5,color='#996813')
    ax.plot([-u,u],[-v,v],lw=2,color='#952453')
    ax.text(0,1.6,r['group'],ha='center',fontsize=10,weight='bold')
    ax.text(0,1.12,'WT' if r['form']=='WT' else 'Var.',ha='center',fontsize=9)
    ax.text(0,-1.7,f"{float(r['angle_deg']):.1f}°",ha='center',fontsize=10)
    ax.set(xlim=(-1.1,1.1),ylim=(-1.8,2))
    ax.set_aspect('equal')
    ax.axis('off')
save(fig,'ring_profiles')

fig,axs=plt.subplots(1,2,figsize=(6.2,2.85),gridspec_kw={'wspace':.17})
for ax,key,limits,label in zip(axs,('delta_haddock','delta_distance_A'),((-11.5,.8),(-3.3,6.1)),('Change in docking score','Change in gap (Å)')):
    axes(ax)
    ax.axvline(0,color=ink,lw=.85)
    for i,r in enumerate(pairs):
        v=float(r[key])
        color=blue if v<0 else rust
        ax.plot([0,v],[i,i],color=color,lw=1)
        ax.scatter(v,i,s=35,facecolors=color if r['selected']=='1' else 'white',edgecolors=color,zorder=3)
    ax.set(xlim=limits,ylim=(6.6,-.6),xlabel=label)
    ax.set_yticks(range(7),[r['group']+'   C'+r['variant'] if ax==axs[0] else '' for r in pairs])
    for y in (1.5,4.5):ax.axhline(y,color=grey,lw=.5)
save(fig,'pair_changes')
fig,ax=plt.subplots(figsize=(6,1.55))
counts=Counter(int(s['shorter_gaps']) for s in sel)
for k in range(4):
    ax.barh(k,counts[k],height=.48,color=blue if k==2 else '#63717a')
    ax.text(counts[k]+.12,k,str(counts[k]),va='center')
ax.set_yticks(range(4),['%s shorter'%k for k in range(4)])
ax.set(ylim=(3.5,-.5),xlim=(0,6.5),xlabel='Number of selections')
axes(ax)
save(fig,'choice_counts')
fig,ax=plt.subplots(figsize=(6,3.3))
axes(ax)
for i,r in enumerate(poses):
    a=float(r['angle_deg'])
    ax.plot([0,a],[i,i],color=blue,lw=1.5)
    ax.scatter(a,i,color=blue,edgecolor=blue,zorder=2,s=38)
    ax.text(93,i,f'{a:.1f}°',va='center')
ax.set(xlim=(0,90),ylim=(8.6,-.6),xlabel='Acute angle between ring planes (degrees)',xticks=range(0,91,15))
ax.set_yticks(range(9),[r['group']+'   '+r['form'] for r in poses])
save(fig,'angle_plot')
fig,ax=plt.subplots(figsize=(6,2.2))
axes(ax)
for i,(folder,name) in enumerate([('HD3','Wild type'),('MD3','Variant')]):
    vals=sorted(float(r['angle_deg']) for r in scans if r['export'].startswith(folder))
    for j,v in enumerate(vals):
        ax.scatter(v,i+((j%3)-1)*.12,color=blue if not i else rust,s=32)
    ax.vlines(median(vals),i-.29,i+.29,color=ink,lw=1.4)
ax.set(xlim=(0,90),ylim=(1.5,-.5),xticks=range(0,91,15),xlabel='Ring-plane angle (degrees)')
ax.set_yticks([0,1],['HD3','MD3'])
save(fig,'all_angles')
fig,ax=plt.subplots(figsize=(6.15,3.4))
matrix=col('contact_checks')
keys=list(matrix[0])[2:]
order=[p['export'] for p in poses]+[k for k in keys if k not in {p['export'] for p in poses}]
for i,r in enumerate(matrix):
    for j,key in enumerate(order):
        n=int(r[key])
        full=n==int(r['observations'])
        ax.add_patch(plt.Rectangle((j-.5,i-.5),1,1,fc=blue if full else '#cedee6' if n else '#f0f2f3',ec='white',lw=1))
        if n: ax.text(j,i,str(n),ha='center',va='center',fontsize=8,color='white' if full else ink)
ax.set_ylim(8.5,-.5)
ax.set_xlim(-.5,len(order)-.5)
ax.set_yticks(range(9),[p['contact_report'] for p in poses],fontsize=9)
ax.set_xticks(range(len(order)),[k.replace('.pdb','') for k in order],rotation=65,ha='right',fontsize=8)
for s in ax.spines.values():s.set_visible(False)
ax.tick_params(length=0)
save(fig,'contact_matrix')
fig,ax=plt.subplots(figsize=(6,1.75))
axes(ax)
for j,(form,n) in enumerate([('WT',9),('variant',7)]):
    checks=[r for r in col('coordinate_checks') if r['form']==form]
    for i,r in enumerate(checks):
        ok=r['compatible_files']
        ax.add_patch(plt.Rectangle((i+.04,j-.26),.93,.52,fc=blue if ok else '#e7eaec'))
        ax.text(i+.5,j,r['group']+'.'+r['cluster'],ha='center',va='center',color='white' if ok else ink,fontsize=9.5)
ax.set_xlim(0,9)
ax.set_ylim(1.38,-.38)
ax.set_yticks([0,1],['WT','Variant'])
ax.set_xticks([])
ax.spines['bottom'].set_visible(False)
save(fig,'gap_coverage')

def tab(name,rows):
    (docs/(name+'.tex')).write_text(''.join(' & '.join(row).replace('_',r'\_').replace('-','−')+r' \\'+'\n' for row in rows))

tab('clusters',[[r['group'],r['form'],r['cluster']+('*' if r['selected']=='1' else ''),
    r['haddock']+' ± '+r['reported_spread'],r['distance_A'],r['atoms'].replace('_',' / '),r['predicted_dG_kcal_mol']] for r in raw])
tab('comparisons',[[r['group'],r['wt'],r['variant']+('*' if r['selected']=='1' else ''),r['delta_haddock'],r['delta_distance_A'],r['delta_predicted_dG_kcal_mol']] for r in pairs])
tab('ringfits',[[r['group'],r['form'],r['export'].replace('.pdb',''),r['matches'],r['angle_deg'],r['porphyrin_deg'],r['terminal_ring_deg']] for r in poses])
tab('matched',[[r['group'],r['form'],r['cluster'],r['haddock'],r['distance_A'],r['atoms'].replace('_',' / '),r['predicted_dG_kcal_mol']] for r in sorted(raw,key=lambda row:(row['group'],row['form'])) if r['selected']=='1' and r['group'] in {pair['group'] for pair in pairs}])
earlier=read('data/earlier_rounds.csv')
for form in ['WT','variant']:
    for cycle in ('1','2'):
        tab(form+cycle,[[r['group'],r['cluster'],r['score']+' ± '+r['spread'],
                         r['printed_gap_A'] if float(r['printed_gap_A'])>0 else 'n.a.*',
                         r['atoms'].replace('_',' / '),r['dG']]+([r['adjusted_dG']] if cycle=='2' else [])
                        for r in earlier if r['round']==cycle and r['form']==form])

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        for i in range(3):
            subprocess.run(['xelatex','-halt-on-error','-interaction=nonstopmode','-output-directory='+work,'research_project_2.tex'],
                           check=True,cwd=docs,env={**os.environ,'SOURCE_DATE_EPOCH':'1704067200'})
        (docs/'research_project_2.pdf').write_bytes((Path(work)/'research_project_2.pdf').read_bytes())
