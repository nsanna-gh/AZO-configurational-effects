import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
out=Path(__file__).parent
plt.rcParams.update({'font.size':12,'axes.labelsize':13,'legend.fontsize':10,'figure.dpi':150})
x=np.array([0,6.25,12.5,18.75,25])
import csv, argparse
ap=argparse.ArgumentParser(); ap.add_argument('--input',type=Path,default=Path(__file__).resolve().with_name('transport_300K.csv')); ap.add_argument('--output',type=Path,default=Path(__file__).resolve().parent / 'figures'); args=ap.parse_args()
out=args.output; out.mkdir(parents=True,exist_ok=True)
with args.input.open() as stream: rows={r['system']:r for r in csv.DictReader(stream)}
order=['ZnO','AZO_6.25','AZO_12.50A','AZO_12.50B','AZO_18.75','AZO_25.00']
raw=np.array([[float(rows[k]['native_'+c])/1e20 for c in ('xx','yy','zz')] for k in order])
s=np.array([[float(rows[k]['sigma_'+c]) for c in ('xx','yy','zz')] for k in order])
wu=np.loadtxt(Path(__file__).with_name('wu2017.csv'),delimiter=',',skiprows=1)
f=wu[1,1]/s[1].mean(); s*=f
A=s[[0,1,2,4,5]]; B=s[[0,1,3,4,5]]
unit=r'$\sigma$ ($10^3\ \Omega^{-1}\,\mathrm{cm}^{-1}$)'
def save(fig,n):
 fig.tight_layout(); fig.savefig(out/f'Figure_{n}.png',dpi=600,bbox_inches='tight'); fig.savefig(out/f'Figure_{n}.pdf',bbox_inches='tight'); plt.close(fig)
def axis(ax):
 ax.set_xlabel('Al concentration (at%)'); ax.set_xticks(x); ax.grid(alpha=.22); ax.set_axisbelow(True); ax.set_ylim(bottom=0)
fig,ax=plt.subplots(figsize=(8,4.8)); a=np.r_[raw[2],raw[2].mean()]; b=np.r_[raw[3],raw[3].mean()]; q=np.arange(4); w=.34
for v,off,c in [(a,-w/2,'#287bb5'),(b,w/2,'#c83c40')]:
 bars=ax.bar(q+off,v,w,color=c,edgecolor=c); ax.bar_label(bars,fmt='%.3f',padding=3,fontsize=10)
for i,(u,v) in enumerate(zip(a,b)):
 h=max(u,v)+.13; ax.plot([i-w/2,i-w/2,i+w/2,i+w/2],[h-.035,h,h,h-.035],color='black',lw=1); ax.text(i,h+.025,f'{100*(v/u-1):+.1f}%',ha='center',fontsize=11,fontweight='bold')
ax.set_xticks(q,[r'$\sigma_{xx}/\tau$',r'$\sigma_{yy}/\tau$',r'$\sigma_{zz}/\tau$',r'$\sigma_{\rm avg}/\tau$']); ax.set_ylabel(r'$\sigma/\tau$ ($10^{20}\ \Omega^{-1}\,\mathrm{m}^{-1}\,\mathrm{s}^{-1}$)'); ax.set_ylim(0,2.2); save(fig,8)
fig,ax=plt.subplots(figsize=(8,5)); ax.plot(x,A.mean(1),'o-',lw=2,label='This work (rescaled)'); ax.plot(wu[:,0],wu[:,1],'s-',lw=2,label='Wu et al. (2017)'); axis(ax); ax.set_ylabel(unit.replace('\\sigma','\\sigma_{\\rm avg}',1)); ax.legend(); save(fig,9)
fig,axs=plt.subplots(1,2,figsize=(11,4.6),sharey=True)
for i,(ax,v) in enumerate(zip(axs,[A,B])):
 for y,label in zip([v.mean(1),*v.T],[r'$\sigma_{\rm avg}$',r'$\sigma_{xx}$',r'$\sigma_{yy}$',r'$\sigma_{zz}$']): ax.plot(x,y,'o-',lw=2,label=label)
 axis(ax); ax.text(.03,.95,f'({chr(97+i)})',transform=ax.transAxes,va='top',fontweight='bold'); ax.set_title('12.50'+ 'AB'[i]); ax.set_ylim(0,5.2)
axs[0].set_ylabel(unit); axs[1].legend(loc='lower right'); save(fig,10)
fig,axs=plt.subplots(1,2,figsize=(11,4.8),sharey=True); xx=np.linspace(0,25,400); dilute=np.array([1.54,3.08]); print('factor',f)
for i,(ax,y) in enumerate(zip(axs,[A[:,2],B[:,0]])):
 m=np.dot(x[:3],y[:3])/np.dot(x[:3],x[:3]); c=np.linalg.lstsq(np.column_stack([x,x*x]),y,rcond=None)[0]; print(i,m,c,m*dilute,c[0]*dilute+c[1]*dilute**2)
 ax.axvspan(0,6.25,color='#dbe8f2',alpha=.6); ax.plot(x,y,'o',color='#287bb5',label='Calculated data'); ax.plot(xx,m*xx,'--',color='#287bb5',label='Linear low-doping trend (0–12.50 at%)'); ax.plot(xx,c[0]*xx+c[1]*xx**2,color='#e68a32',label='Quadratic full-range trend (0–25.00 at%)'); ax.plot(dilute,m*dilute,'s',mfc='none',mec='#287bb5'); ax.plot(dilute,c[0]*dilute+c[1]*dilute**2,'o',mfc='none',mec='#e68a32'); axis(ax); ax.set_title([r'$\sigma_{zz}$ — 12.50A series',r'$\sigma_{xx}$ — 12.50B series'][i]); ax.text(.03,.95,f'({chr(97+i)})',transform=ax.transAxes,va='top',fontweight='bold')
axs[0].set_ylabel(unit); axs[1].legend(loc='lower right',fontsize=8); save(fig,11)
print(A,B)
