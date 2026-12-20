import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from PIL import Image
from pathlib import Path
from radial_fem import solve
from scipy.special import gamma

out=Path(__file__).resolve().parent / "results"
out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'savefig.facecolor':'white','axes.spines.top':False,'axes.spines.right':False})
orders=[.2,.4,.6,.8,1.]
times=np.arange(2001)*.0025
indices=np.unique(np.r_[np.arange(0,81,4),np.arange(88,201,8),np.arange(220,401,20),np.arange(450,801,50),1000,1200,1600,2000])
sol={s:solve(64,s,times) for s in orders}
with open(out/'validation.txt','w') as f:
    f.write('s | u(0.05,0) | u(0.2,0) | u(0.5,0) | u(1,0) | u(5,0) | steady relative mass-norm error\n')
    for s in orders:
        r,U,steady,exact,rel=sol[s]
        assert np.all(np.isfinite(U)) and np.min(U)>-1e-8 and np.max(np.abs(U[0]))<1e-12 and np.all(np.diff(U[:,0])>=-1e-10)
        f.write(f'{s:g} | '+ ' | '.join(f'{U[j,0]:.8f}' for j in [20,80,200,400,2000])+f' | {rel:.8g}\n')
        print(s,U[20,0],U[80,0],U[200,0],U[-1,0],rel,flush=True)
rv=np.r_[np.linspace(0,.92,25),1-(1-np.linspace(0,1,18))**2*.08][:-1]
rv=np.r_[rv,1.]
rv=np.unique(rv)
th=np.linspace(0,2*np.pi,49); R,T=np.meshgrid(rv,th); X=R*np.cos(T); Y=R*np.sin(T)
x=np.linspace(-1,1,801)
colors=plt.cm.viridis(np.linspace(.05,.87,5))

def frame(fig):
    fig.canvas.draw()
    return Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3].copy()).quantize(colors=256,method=Image.Quantize.FASTOCTREE)

def savegif(imgs,name):
    imgs[0].save(out/name,save_all=True,append_images=imgs[1:],duration=[650]+[160]*(len(imgs)-2)+[1400],loop=0,disposal=2,optimize=False)

for normalized in [False,True]:
    name='forced_diffusion_3d_normalized.gif' if normalized else 'forced_diffusion_3d.gif'
    if '--skip-existing' in sys.argv and (out/name).is_file(): continue
    fig=plt.figure(figsize=(16,3.8),dpi=105)
    axs=[fig.add_subplot(1,5,j+1,projection='3d') for j in range(5)]
    fig.subplots_adjust(left=.01,right=.94,top=.81,bottom=.07,wspace=.02)
    vmax=1 if normalized else .92
    sm=plt.cm.ScalarMappable(norm=Normalize(0,vmax),cmap='viridis')
    cb=fig.colorbar(sm,cax=fig.add_axes([.957,.25,.009,.45])); cb.ax.set_title('$u/u_\\infty(0)$' if normalized else '$u$',fontsize=10,pad=10)
    title=fig.suptitle('',y=.96,fontsize=15)
    surfaces=[None]*5; imgs=[]
    for k,j in enumerate(indices):
        title.set_text(f'$t={times[j]:.3f}$')
        for i,(ax,s) in enumerate(zip(axs,orders)):
            r,U,steady,exact,rel=sol[s]
            scale=exact[0] if normalized else 1
            Z=np.tile(np.interp(rv,r,U[j])/scale,(len(th),1))
            if surfaces[i] is not None: surfaces[i].remove()
            surfaces[i]=ax.plot_surface(X,Y,Z,cmap='viridis',vmin=0,vmax=vmax,rstride=2,cstride=2,linewidth=0,antialiased=False,shade=False)
            if k==0:
                ax.set(xlim=(-1,1),ylim=(-1,1),zlim=(0,vmax),xticks=[-1,0,1],yticks=[-1,0,1],zticks=[0,.5,1] if normalized else [0,.4,.8],title=f'$s={s:g}$',xlabel='$x$',ylabel='$y$')
                ax.set_box_aspect((1,1,.85)); ax.view_init(27,-55); ax.tick_params(labelsize=8,pad=0)
                for axis in (ax.xaxis,ax.yaxis,ax.zaxis): axis.pane.set_facecolor((1,1,1,1)); axis.pane.set_edgecolor((.88,.88,.88,1))
        imgs.append(frame(fig))
        if j in [200,2000]: fig.savefig(out/f'surfaces_{"normalized_" if normalized else ""}t{times[j]:g}.png',dpi=180)
    savegif(imgs,'forced_diffusion_3d_normalized.gif' if normalized else 'forced_diffusion_3d.gif'); plt.close(fig)
    print('3D',normalized,flush=True)

fig,ax=plt.subplots(figsize=(7.1,4.5),dpi=140); fig.subplots_adjust(left=.12,right=.97,bottom=.14,top=.77)
lines=[ax.plot(x,np.zeros_like(x),color=c,lw=2.3,label=f'$s={s:g}$')[0] for s,c in zip(orders,colors)]
ax.set(xlim=(-1,1),ylim=(0,.95),xlabel='$x$',ylabel='$u(t,x,0)$'); ax.legend(loc='lower center',bbox_to_anchor=(.5,1.015),frameon=False,ncol=5,fontsize=10); ax.grid(alpha=.14)
title=fig.suptitle('',y=.96); imgs=[]
for j in indices:
    for line,s in zip(lines,orders):
        r,U,*_=sol[s]; line.set_ydata(np.interp(abs(x),r,U[j]))
    title.set_text(f'$t={times[j]:.3f}$'); imgs.append(frame(fig))
    if j in [200,2000]: fig.savefig(out/f'profiles_t{times[j]:g}.png',dpi=180)
savegif(imgs,'forced_diffusion_profiles.gif'); plt.close(fig)
print('profiles done',flush=True)
