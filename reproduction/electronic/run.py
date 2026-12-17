from pathlib import Path
import re,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent.parent
names=['ZnO','AZO_6.25','AZO_12.50A','AZO_12.50B','AZO_18.75','AZO_25.00']; efbands=[8.3767,9.5706,9.8816,9.8810]
out=HERE/'figures';out.mkdir(exist_ok=True)
def save(fig,n):
 fig.tight_layout();fig.savefig(out/(n+'.png'),dpi=300);plt.close(fig)
def bands(p):
 lines=p.read_text().splitlines(); nb,nk=map(int,re.search(r'nbnd=\s*(\d+),\s*nks=\s*(\d+)',lines[0]).groups()); a=[]; i=1
 for k in range(nk):
  i+=1; v=[]
  while len(v)<nb: v.extend(map(float,lines[i].split()));i+=1
  assert len(v)==nb;a.append(v)
 return np.array(a)
def bandplot(ax,name,ef):
 e=bands(ROOT/'pdos_cond'/name/(name+'_bands.dat')); eps=.001; k=np.arange(len(e)); handles={}
 for b in e.T:
  label,color=('Valence bands','blue') if np.all(b<ef-eps) else ('Conduction bands','green') if np.all(b>ef+eps) else ('Tracked conduction band','black')
  handles[label]=ax.plot(k,b,color=color,lw=.75 if color=='black' else .5,alpha=1 if color=='black' else .55)[0]
 handles['Fermi level']=ax.axhline(ef,color='red',ls='--',lw=.75); lo=np.where(e<ef-eps,e,-np.inf);hi=np.where(e>ef+eps,e,np.inf); iv=np.unravel_index(lo.argmax(),e.shape);ic=np.unravel_index(hi.argmin(),e.shape);v=e[iv];c=e[ic];gap=c-v;x=(iv[0]+ic[0])//2
 ax.annotate('',xy=(x,c),xytext=(x,v),arrowprops=dict(arrowstyle='<->',lw=.8));ax.text(x+2,(v+c)/2,f'$E_g$={gap:.2f} eV',fontsize=9);ax.plot(iv[0],v,'ro',ms=4);ax.plot(ic[0],c,'go',ms=5);ax.set_xticks([0,20,40,60,80,100,120,139],['Γ','M','K','Γ','A','L','H','A']);ax.set_ylim(ef-8,ef+8);ax.set_xlabel('k-path');ax.set_ylabel('Energy (eV)');ax.grid(alpha=.25);ax.legend(handles.values(),handles.keys(),fontsize=7);return dict(system=name,EF_eV=ef,legacy_gap_eV=gap,valence_k=iv[0],conduction_k=ic[0],crossing_bands=sum(not(np.all(b<ef-eps) or np.all(b>ef+eps)) for b in e.T))
fig,ax=plt.subplots(figsize=(7,5.5));print(bandplot(ax,names[0],efbands[0]));save(fig,'Figure_5');fig,axs=plt.subplots(2,2,figsize=(11,9));br=[]
for i,(ax,n,ef) in enumerate(zip(axs.flat,names,efbands)):
 br.append(bandplot(ax,n,ef));ax.set_title(f'({chr(97+i)}) {n}')
save(fig,'Figure_6')
def write(name,rows):
 with (HERE/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
write('band_summary.csv',br);print(br)
def integral(a,ef,w,col=1):
 e=a[:,0];lo=ef-w;hi=ef+w;assert e[0]<=lo<hi<=e[-1];x=np.r_[lo,e[(e>lo)&(e<hi)],hi];return (np.trapezoid if hasattr(np,"trapezoid") else np.trapz)(np.interp(x,e,a[:,col]),x)
rows=[]
for n in names:
 p=ROOT/'pdos_cond'/n;d=p/(n+'_dos.dat');ef=float(re.search(r'EFermi\s*=\s*([-+.\d]+)',d.open().readline())[1]);dos=np.loadtxt(d);spd=np.loadtxt(p/(n+'_pdos_spd.dat'))
 for w in [.05,.1,.25]:
  W=integral(dos,ef,w);r=dict(system=n,EF_eV=ef,window_meV=round(w*1000),DOS_avg=W/(2*w));
  for el in ['Al','O','Zn']:
   f=p/('pdos_element_'+el+'.dat');r['F_'+el]=integral(np.loadtxt(f),ef,w)/W if f.exists() else 0.
  for i,o in enumerate('spd',1):r['F_'+o]=integral(spd,ef,w,i)/W
  rows.append(r)
write('electronic_summary.csv',rows);fig,ax=plt.subplots(figsize=(7,5));
for w,m in zip([50,100,250],['o','s','^']):
 y=[100*r['F_Al'] for r in rows if r['window_meV']==w and r['system']!='ZnO'];ax.plot(range(5),y,marker=m,label=f'$E_F$ ± {w} meV');print(w,y,100*(y[2]/y[1]-1))
ax.set_xticks(range(5),[n[4:] for n in names[1:]]);ax.set_xlabel('Al concentration / configuration (at%)');ax.set_ylabel('Al-resolved spectral fraction (%)');ax.legend();ax.grid(alpha=.2);save(fig,'Figure_7')
p=ROOT/'pdos_cond/ZnO';dos=np.loadtxt(p/'ZnO_dos.dat');spd=np.loadtxt(p/'ZnO_pdos_spd.dat');fig,ax=plt.subplots(figsize=(6,5));ax.plot(dos[:,0],dos[:,1],label='Total DOS');
for i,o in enumerate('spd',1):ax.plot(spd[:,0],spd[:,i],label=o)
ax.axvline(8.377,ls='--',color='black');ax.set_xlabel('Energy (eV)');ax.set_ylabel('States/eV per supercell');ax.legend();save(fig,'ZnO_DOS_PDOS')
