"""Validate the archive against its moments, write bias tables and draw the DT figures."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.ticker import ScalarFormatter, NullLocator

root=Path(__file__).resolve().parents[1]
data=root/"data"/"p0"
figdir=root/"fig"/"p0"
figdir.mkdir(exist_ok=True,parents=True)
read=lambda name:pd.read_csv(data/(name+".csv"))
scan=read("scan")
gains=read("gains")
cohorts=read("cohorts")
archive=np.load(data/"spectra.npz")
xa,ratios,models=[archive[k] for k in ("xa","R","models")]
dp,dw,dt=[archive[k] for k in ("dP","dW","dMt_s")]
shape=dp.shape[:-1]
def grid(key):
    return scan[key].to_numpy().reshape(shape)
def matrix(key,model=0):
    return grid(key)[:,:,model]

def audit():
    assert len(scan)==len(xa)*len(ratios)*len(models)
    assert (grid('model')==models).all() and (grid("R")==ratios[None,:,None]).all()
    assert (grid("xa")==xa[:,None,None]).all()
    assert dp[..., [0,1,3],:].min()>=-1.e-12
    for x in [dp,dw,dt]:
        assert np.all(np.isfinite(x))
    for binned,key in [(dp.sum(-1),"P"),(dw.sum(-1),"W"),(dt.sum(-1)/grid("P"),"mean_time_s")]:
        assert abs(binned-grid(key)).max()<2e-12
    for key in ['P_all','W_all','terminal_kinetic']:
        assert all((np.diff(matrix(key),axis=k)<0).all() for k in [0,1])
    assert (np.diff(matrix("drag"),axis=1)>0).all()
    assert abs(scan.drag+scan.terminal_kinetic+scan.xa**2-1).max()<5e-14
    assert abs(gains.drag_increase-gains.terminal_kinetic_decrease).max()<5e-14
    assert abs(gains.W_all_decrease-gains.residual_increase-gains.drag_increase).max()<5e-14
    assert (scan[scan.model=="DE_raw"].negative_mass>0).all()
    assert abs(matrix('negative_mass',2)-(matrix('P',3)-matrix('P',2))).max()<1e-12
    for key in ['P','W']:
        assert (matrix(key,1)>matrix(key)).all() and (matrix(key,3)>matrix(key)).all()
    print('Validated',dp.shape,'sum of spectra, ordering, balances, monotonicities')

def write_bias():
    out=[]
    for k in [1,2,3]:
        part=scan[scan.model==models[k]][['xa','R','Phi_keV','model']].copy()
        for key in ('P','W','P_all','W_all','mean_E_keV','mean_time_s','drag',
                    'drag_ions','drag_electrons','terminal_kinetic'):
            diff=matrix(key,k)-matrix(key)
            part[key+'_minus_sphere']=diff.flatten()
            part[key+'_relative_error']=(diff/matrix(key)).flatten()
        delta=dp[:,:,k]-dp[:,:,0]
        part["max_abs_F"]=abs(delta.cumsum(-1)).max(-1).flatten()
        part["sum_abs_bin"]=abs(delta).sum(-1).flatten()
        if k!=2:
            law=dp/grid("P")[...,None]
            part["conditional_TV"]=(.5*abs(law[:,:,k]-law[:,:,0]).sum(-1)).flatten()
        else:
            part["conditional_TV"]=np.nan
        out.append(part)
    pd.concat(out).sort_values(["xa","R","model"]).to_csv(data/"model_errors.csv",index=False)
    cols=['xa','R_from','R_to']
    compare=gains[gains.model!='sphere'].merge(gains[gains.model=='sphere'],on=cols,
                        suffixes=('','_sphere'),validate='many_to_one')
    bias=compare[cols+['model']].copy()
    for key in ['P_decrease','W_decrease','P_all_decrease','W_all_decrease','drag_increase',
                'drag_ions_increase','drag_electrons_increase']:
        bias[key+'_minus_sphere']=compare[key]-compare[key+'_sphere']
    bias.to_csv(data/"gain_errors.csv",index=False)
    print(pd.concat(out).query("xa==0.1 and R in (5,50)")[['R','model','conditional_TV','max_abs_F']])

ink='#133149'
gray='#526c7a'
teal='#00756e'
rust='#c64f1e'
blue='#4d53aa'
colors=[teal,rust,"#aa376f",blue]
styles=['-',(0,(6,3)),':',(0,(2,1.8))]
names=['球面方程','平直角度','式 (36) 原式','式 (36) 截平']
plt.rcParams.update({"font.family":["Microsoft YaHei","DejaVu Sans"],"font.size":11,
    "text.color":ink,"axes.labelcolor":ink,"xtick.color":ink,"ytick.color":ink,
    "axes.edgecolor":"#aec6ca","axes.spines.top":False,"axes.spines.right":False,
    "axes.axisbelow":True, "axes.unicode_minus":False,"grid.color":"#dce6e4"})
sea=LinearSegmentedColormap.from_list("sea",["#f2f7eb","#bbded5","#68bbae","#128683","#09586a","#192f4e"])
heat=LinearSegmentedColormap.from_list("heat",["#fff7df","#fbd799","#f99a59","#ce5733","#8e223b","#401534"])
div=LinearSegmentedColormap.from_list("div",["#11466b","#158f9c","#b3e1dd","#fcfaf1","#ffcf98","#d76833","#852139"])

def layout(title,subtitle,rows=2,space=.51):
    f,axs=plt.subplots(rows,2,figsize=(11.5,3.35*rows+1.15),squeeze=False)
    f.subplots_adjust(left=.079,right=.974,top=1-.161*2/rows,bottom=.088*2/rows,
                      hspace=space,wspace=.28)
    f.text(.04,1-.061*2/rows,title,fontsize=18,weight='bold')
    f.text(.04,1-.107*2/rows,subtitle,fontsize=10.8,color=gray)
    return f,axs

def savefig(f,name):
    f.savefig(figdir/(name+".png"),dpi=190,facecolor="white")
    plt.close(f)

def plot_maps(title,subtitle,filename,panels,r=ratios,share_rows=False):
    f,axs=layout(title,subtitle,space=.51)
    for i,(ax,(key,values,palette)) in enumerate(zip(axs.flat,panels)):
        assert values.shape==(len(xa),len(r))
        X=np.log(r)
        ex=np.exp(np.r_[X[0],(X[1:]+X[:-1])/2,X[-1]])
        ey=np.r_[xa[0],(xa[1:]+xa[:-1])/2,xa[-1]]
        norm=TwoSlopeNorm(0.) if palette is div else None
        upper=max(values.max(),panels[i^1][1].max()) if share_rows else None
        mesh=ax.pcolormesh(ex,ey,values,cmap=palette,shading='flat',norm=norm,
                           vmin=None if norm else 0.,vmax=upper)
        if norm:
            ax.contour(r,xa,values,levels=[0.],colors=ink,linewidths=1.1)
        ax.set_xscale("log")
        ticks=[2,5,10,20,50]+([100] if r[-1]>50 else [])
        ax.set_xticks(ticks,labels=ticks)
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_yticks([.1,.3,.5,.7,.9])
        ax.set_ylabel(r'$x_a$')
        ax.set_xlabel("起始镜比 R" if r[-1]==50 else "镜比 R",labelpad=1.2)
        ax.set_title(key,loc="left",fontsize=12.2,pad=8,weight='bold')
        bar=f.colorbar(mesh,ax=ax,pad=.027,aspect=18)
        if norm:
            ticks=np.r_[np.linspace(values.min(),0.,4),np.linspace(0.,values.max(),4)[1:]]
            bar.set_ticks(ticks,labels=[f"{v:.2f}" for v in ticks])
        bar.outline.set_visible(False)
        bar.ax.tick_params(labelsize=9)
    savefig(f,filename)

def maps():
    plot_maps("球面方程给出的损失与慢化转移","氘氚 α 粒子   /   每一列固定镜比，纵轴增大表示势垒升高   /   分母均含初生即损失者",
      "sphere",[
        ("途中损失粒子 P  (%)",100*matrix("P"),sea),
        ("途中损失中面动能 W  (%)",100*matrix("W"),heat),
        ("含初生即损失的总损失粒子  (%)",100*matrix("P_all"),sea),
        ("截至逃逸或闭锥的慢化转移 D  (%)",100*matrix("drag"),heat)])
    diff=lambda key,k:100*(matrix(key,k)-matrix(key))
    rel=lambda key,k:100*(matrix(key,k)/matrix(key)-1)
    plot_maps("两种近似的偏差集中在哪里？","近似值减球面值   /   上排为绝对差，下排为相对差   /   两种近似在这些网格点均高估途中损失",
      "bias",[
        ("平直角度   ·   P 多算的百分点",diff('P',1),sea),
        ("截平解析式   ·   P 多算的百分点",diff('P',3),sea),
        ("平直角度   ·   W 相对误差  (%)",rel('W',1),heat),
        ("截平解析式   ·   W 相对误差  (%)",rel('W',3),heat)],share_rows=True)
    fixed=read("fixed").pivot(index='xa',columns='R',values='err')
    law=dp/grid("P")[...,None]
    tv=.5*abs(law[:,:,3]-law[:,:,0]).sum(-1)
    plot_maps("能谱形状、回升段与固定锥误差","左上比较归一化后的 128 个能段   /   右上是负损失量的绝对值之和   /   左下深色线标出零偏差",
      "shape",[
        ("截平解析式   ·   条件谱总变差  (%)",100*tv,sea),
        ("未截平   ·   存活率回升量（百分点）",100*matrix("negative_mass",2),heat),
        ("未截平   ·   P 的偏差（百分点）",diff('P',2),div),
        ("固定锥   ·   最小的最坏相对误差  (%)",100*fixed.to_numpy(),heat)])
    g=gains[gains.R_to==2*gains.R_from]
    def gain(key,m='sphere'):
        return 100*g[g.model==m].pivot(index='xa',columns='R_from',values=key).to_numpy()
    bias=lambda key:gain(key,'DE_monotone')-gain(key)
    plot_maps("把镜比翻倍，能多留下多少？","每个格点直接比较 R 与 2R，单位均为百分点   /   下排是截平解析式的预测减去球面结果，蓝绿色表示低估",
      "doubling",[
        ("闭锥留存比例的增量",gain("P_all_decrease"),sea),
        ("慢化转移 D 的增量",gain("drag_increase"),heat),
        ("留存增量的预测偏差",bias("P_all_decrease"),div),
        ("慢化转移增量的预测偏差",bias("drag_increase"),div)],ratios[ratios<=50])

def spectra():
    f,axs=layout("途中逃逸者的能量与时间分布","初生 3.5 MeV   /   势垒 35 keV   /   每条谱单独归一到 1，纵轴对数刻度   /   截平后零密度的区段留空")
    for i,r in enumerate([5,50]):
        j=np.flatnonzero(ratios==r)[0]
        for q,(edge,label,title) in enumerate([
            (archive["E_edges_keV"][0]/1000,'中面动能 (MeV)','条件能谱  (1/MeV)'),
            (archive["t_edges_s"][0],'逃逸时间 (s)','条件时间谱  (1/s)')]):
            ax=axs[i,q]
            ax.set_yscale('log')
            if q==0:
                ax.set_xscale('log')
                ax.set_xticks([.035,.1,.3,1,2,3.5],labels=['0.035','0.1','0.3','1','2','3.5'])
            else:
                ax.set_xticks([0,.1,.2,.3,.4,.5])
            for k in [0,1,3]:
                y=dp[0,j,k]/dp[0,j,k].sum()/abs(np.diff(edge))
                ax.stairs(np.where(y>0,y,np.nan),edge,baseline=None,color=colors[k],
                          lw=2.1 if k==0 else 1.65,ls=styles[k],label=names[k])
            ax.set_xlim(edge.min(),edge.max())
            ax.set_title(f'R = {r}    /    '+title,loc='left',weight='bold',fontsize=12)
            ax.grid()
            ax.set_xlabel(label)
            if i==0 and q==0:
                ax.legend(frameon=False,fontsize=9.8,loc='lower left',bbox_to_anchor=(.11,.02))
    savefig(f,"spectra")

def mechanism():
    f,axs=layout("提高镜比的收益取决于你关心的量","势垒 35 keV   /   上排含初生即损失   /   下排按初生方向追踪两组粒子，镜比每次翻倍")
    for j,(key,title) in enumerate([('P_all','总损失粒子  (%)'),('terminal_kinetic','理想到端动能  (%)')]):
        ax=axs[0,j]
        ax.set_xscale('log')
        ax.set_xlim(2,100)
        ax.set_xticks([2,5,10,20,50,100],labels=[2,5,10,20,50,100])
        for k in (0,1,3):
            ax.plot(ratios,100*matrix(key,k)[0],lw=2.2,ls=styles[k],color=colors[k],label=names[k])
        ax.set_xlabel("镜比 R")
        ax.set_title(title,loc='left',weight='bold',fontsize=12.5)
        ax.grid()
        if j==0:
            ax.legend(frameon=False,fontsize=9.6)
        else:
            ax.axhline(5,color=gray,ls=':',lw=1.25)
            ax.plot([39.53351],[5],'o',color=teal)
            ax.annotate('5%  对应 R ≈ 39.5',(39.53351,5),xytext=(10,17),color=teal,
                        arrowprops=dict(arrowstyle='->',color=teal))
    subset=cohorts[(cohorts.xa==.1)&(cohorts.R_to==2*cohorts.R_from)&
                   cohorts.R_from.isin([2,5,10,20,25,50])]
    for j,(key,title) in enumerate([('retained','多留到闭锥的粒子'),('drag','多转移的能量')]):
        ax=axs[1,j]
        idx=np.arange(len(subset))
        old=subset[key+'_old_gain'].to_numpy()*100
        new=subset[key+'_new'].to_numpy()*100
        ax.bar(idx,old,color=teal,width=.66,label='原本就能初生俘获')
        ax.bar(idx,new,bottom=old,color='#e6a351',width=.66,label='提高镜比后才初生俘获')
        ax.set_xticks(idx,labels=[f'{x:g}→{2*x:g}' for x in subset.R_from],fontsize=10)
        for x,y in enumerate(old+new):
            ax.text(x,y+.35,f'{y:.2f}',ha='center',fontsize=9.3)
        ax.set_xlabel('镜比变化')
        ax.set_title(title+'（百分点）',loc='left',weight='bold',fontsize=12.5)
        ax.set_ylim(0,25)
        ax.grid(axis='y')
        if j==0:
            ax.legend(frameon=False,fontsize=9.6)
    savefig(f,"budget")

if __name__=="__main__":
    audit()
    write_bias()
    maps()
    spectra()
    mechanism()
