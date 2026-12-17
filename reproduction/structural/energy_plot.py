from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
H=Path(__file__).resolve().parent
r=pd.read_csv(H.parent.parent/'pwscf/energy_analysis.csv');r=r[r.N_Al==2];a=r[r.system.isin([1923,2529])];b=r[~r.system.isin([1923,2529])];delta=b.DeltaE_eV.min()-a.DeltaE_eV.min();fig,ax=plt.subplots(figsize=(7,4));
for y,label in [(0,'A: 1923 / 2529'),(delta,'B: 1925 / 1929 / 2325 / 2329')]:
 ax.hlines(y,.1,.85,color='tab:blue',lw=2);ax.text(.12,y+.012,label)
ax.annotate('',xy=(.8,delta),xytext=(.8,0),arrowprops=dict(arrowstyle='<->'));ax.text(.82,delta/2,f'{delta:.3f} eV');ax.set(xlim=(0,1.15),ylim=(-.04,.32),ylabel='Relative energy (eV)',xticks=[]);fig.tight_layout();(H/'figures').mkdir(exist_ok=True);fig.savefig(H/'figures/Figure_4_numeric.png',dpi=300)
