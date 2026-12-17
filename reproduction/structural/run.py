from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import qe_structure_analysis as q
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
names=['ZnO','AZO_6.25','AZO_12.50A','AZO_12.50B','AZO_18.75','AZO_25.00']
structures,summary,tetra=q.analyze_project(ROOT/'pdos_cond',names)
summary.to_csv(HERE/'structure_summary.csv',index=False)
tetra.to_csv(HERE/'tetrahedral_descriptors.csv',index=False)
lines=(HERE/'all_relaxed_noAl.xyz').read_text().splitlines(); frames=[]; symbols=[]
while lines:
 n=int(lines[0]); atoms=[l.split() for l in lines[2:2+n]]; symbols.append([a[0] for a in atoms]); frames.append(np.array([a[1:4] for a in atoms],float)); lines=lines[n+2:]
assert len(frames)==len(names) and all(s==symbols[0] for s in symbols)
rows=[]
for name,p in zip(names,frames):
 st=structures[name]; assert [s.replace('Al','Zn') for s in st.symbols]==symbols[0]
 d=(p-st.positions)@np.linalg.inv(st.cell); residual=(d-np.round(d))@st.cell
 print(name,'XYZ/XML max residual A',np.max(np.linalg.norm(residual,axis=1)))
 rows.append(dict(system=name,**q.kabsch_rmsd_components(frames[0],p)))
pd.DataFrame(rows).to_csv(HERE/'rmsd_summary.csv',index=False)
print(pd.DataFrame(rows)[['system','RMSD_xy_A','RMSD_z_A']].to_string(index=False))
out=HERE/'figures';out.mkdir(exist_ok=True)
fig,axs=plt.subplots(1,2,figsize=(10,4.5))
for j,(ax,key,label) in enumerate(zip(axs,['AlO_std_A','OO_Al_angle_rms_from_tetra_deg'],['Std. dev. of Al–O distances (Å)','RMS deviation of O–Al–O angles (deg)'])):
 for i,name in enumerate(names[1:]):
  y=tetra.loc[tetra.system==name,key].to_numpy();ax.scatter(i+np.linspace(-.04,.04,len(y)),y,color='tab:blue',label='Individual Al sites' if i==0 else None);ax.plot([i-.13,i+.13],[y.mean()]*2,color='tab:orange',lw=2,label='Configuration mean' if i==0 else None)
 ax.set_xticks(range(5),[n[4:] for n in names[1:]],rotation=35);ax.set_ylabel(label);ax.set_xlabel('Al concentration / configuration (at%)');ax.grid(alpha=.2);ax.text(.03,.95,f'({chr(97+j)})',transform=ax.transAxes,va='top')
axs[1].legend();fig.tight_layout();fig.savefig(out/'Figure_3.png',dpi=300);plt.close(fig)
