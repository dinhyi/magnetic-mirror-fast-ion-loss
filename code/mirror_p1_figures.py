"""Draw the inverse curves, coupled path comparisons, and timing/accuracy panels."""
import argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import NullLocator

root=Path(__file__).resolve().parents[1]
data=root/'data'/'p1'
figdir=root/'fig'/'p1'
figdir.mkdir(parents=True,exist_ok=True)
teal,rust,blue,ink,gray='#007169','#b84f20','#5054a4','#143446','#526b7b'
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':11,
    'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
    'axes.edgecolor':'#b4c6c6','axes.spines.top':False,'axes.spines.right':False,
    'axes.axisbelow':True,'axes.unicode_minus':False,'grid.color':'#dfe7e7'})
def read(name):
    return pd.read_csv(data/(name+'.csv'))

def layout(title,caption):
    f,axes=plt.subplots(1,2,figsize=(11.45,5.08))
    f.subplots_adjust(left=.085,right=.973,bottom=.14,top=.747,wspace=.277)
    f.text(.043,.916,title,fontsize=17.5,weight='bold')
    f.text(.043,.836,caption,fontsize=10.7,color=gray)
    return f,axes

def save(f,name):
    f.savefig(figdir/(name+'.png'),dpi=190)
    plt.close(f)

def curve_data():
    from checks.mirror_p1_inverse import end
    ratios=np.unique(np.r_[np.geomspace(20,200,69),np.geomspace(200,4e5,112),
                              40.,50.,100.,126.1802451])
    def row(r):
        return dict(R=r,sphere=end(.1,r,2048,'sphere') if r<=200. else np.nan,
                    DE_monotone=end(.1,r,4096,'DE_monotone'))
    row(50.)
    with ThreadPoolExecutor(5) as pool:
        pd.DataFrame(pool.map(row,ratios)).to_csv(data/'inverse_curves.csv',index=False)

def inverse():
    f,(ax,bx)=layout("到端动能降至 3%，需要多大的镜比？",
           "氘氚 α 粒子   /   初生 3.5 MeV   /   势垒 35 keV   /   含初生即损失，动能已扣除势垒")
    curve=read('inverse_curves')
    roots=read('inverse_roots').query('n==4096')
    floor=100*read('inverse_coefficients').query('xa==0.1 and order==384').K_limit.iloc[0]
    for a in (ax,bx):
        a.grid(axis='y',lw=.8)
    ax.set_title('给定镜比，比较到端动能',loc='left',fontsize=12.3,weight='bold',pad=8)
    bx.set_title('给定动能上限，反求临界镜比',loc='left',fontsize=12.3,weight='bold',pad=8)
    ax.set_xscale('log')
    ax.set_xlim(20,200)
    ax.set_ylim(2,9.6)
    ax.set_xticks([20,30,50,80,126.18,200],labels=['20','30','50','80','126.18','200'])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel('镜比 R')
    ax.set_ylabel('到端动能占初生总动能 (%)')
    ax.axhline(3.,color=gray,ls=':',lw=1.6)
    ax.scatter([126.1802451],[3.],s=53,zorder=4,color=teal,edgecolor='white')
    bx.set_xlim(3.,5.04)
    bx.set_xticks([3.,3.2,3.5,4.,4.5,5.])
    bx.set_yscale('log')
    bx.set_ylim(25,4e5)
    bx.set_xlabel('到端动能目标 (%)')
    bx.set_ylabel('临界镜比 R')
    bx.axvspan(3.,floor,color='#fcece1',lw=0)
    bx.axvline(floor,ls=':',color=rust,lw=1.3)
    bx.text(floor+.15,1.63e5,'解析式下限 3.1517%',color=rust,fontsize=10.4)
    for model,name,color,line in [('DE_monotone','式 (36) 截平',rust,'--'),('sphere','球面方程',teal,'-')]:
        ax.plot(curve.R,100*curve[model],lw=2.4,c=color,ls=line,label=name)
        bx.plot(100*curve[model],curve.R,lw=2.4,c=color,ls=line)
        subset=roots[roots.model==model]
        bx.scatter(100*subset.target,subset.R,s=32,edgecolor='white',color=color,zorder=5,clip_on=False)
    ax.legend(frameon=False,loc='upper right',fontsize=10.5)
    ax.annotate('球面解达到 3%',xy=(126.18,3.),xytext=(62,2.25),fontsize=10,color=teal,
                arrowprops={'arrowstyle':'->','color':teal})
    bx.text(3.86,1180,'解析式',color=rust)
    bx.text(3.62,112,'球面方程',color=teal)
    save(f,'inverse')

def particles():
    f,(ax,bx)=layout('同一批粒子，两次观测之间还会逃掉多少？',
        '势垒 35 keV，镜比 50   /   误差线为一个统计标准误   /   8192 步来自另一批独立随机路径')
    main=read('mc_summary').query('case==2').set_index('method')
    check=read('mc_refine_summary').query('case==2').set_index('method')
    ax.set_title('途中损失占初生粒子数的比例 (%)',loc='left',fontsize=12,pad=10,weight='bold')
    ax.grid(axis='y')
    ax.axhline(main.P_ref.iloc[0]*100,color=blue,lw=1.5,ls='--')
    for method,label,color in [('node','只查步末',rust),('bridge','判断步间越界',teal)]:
        y=main.loc[[method+'_'+s for s in ('coarse','mid','fine')]]
        ax.errorbar(np.arange(3),100*y.P,yerr=100*y.P_se,c=color,lw=2,marker='o',capsize=4,label=label)
        extra=check.loc[method+'_fine']
        ax.errorbar(3,100*extra.P,yerr=100*extra.P_se,c=color,marker='D',capsize=4)
    ax.set_xticks(range(4),labels=['1024','2048','4096','8192'])
    ax.set_xlim(-.22,3.22)
    ax.set_ylim(17.8,20.68)
    ax.set_xlabel('模拟步数')
    ax.text(.04,19.95,'球面参照 20.145%',color=blue,fontsize=10.)
    ax.text(.98,20.45,'判断步间越界',color=teal,fontsize=10.5)
    ax.text(1.7,18.57,'只查步末',color=rust,fontsize=10.5)
    bx.set_title('分段损失减去球面参照（百分点）',loc='left',fontsize=12,pad=10,weight='bold')
    bx.grid(axis='x')
    bx.axvline(0,color=gray,ls='--',lw=1.1)
    q=read('mc_refine_bins').query('case==2 and method=="bridge_fine"')
    for name,marker,label,off,color in [('mc_bins','o','4096 步',.14,teal),('mc_refine_bins','D','8192 步',-.14,rust)]:
        m=read(name).query('case==2 and method=="bridge_fine"')
        bx.errorbar(100*(m.dP-m.dP_ref),np.arange(8)+off,xerr=100*m.dP_se,lw=1.4,color=color,
                    capsize=3,marker=marker,markersize=4,ls='none',label=label)
    bx.set_ylim(7.65,-1.56)
    bx.set_yticks(range(8),labels=[f'{lo:.0f}–{hi:.0f}' for lo,hi in zip(q.E_low_keV,q.E_high_keV)],fontsize=9.3)
    bx.set_xlabel('按中面动能分组，左侧标签为 keV')
    bx.legend(loc='upper center',ncol=2,frameon=False,fontsize=9.4)
    save(f,'particle_comparison')

def speed():
    f,(ax,bx)=layout("Volterra 求解器的速度与精度","4096 个时间节点   /   计时取预热后五次中位数   /   误差与独立角度网格比较")
    timing=read('fast_timing').query('n==4096 and count==1').copy()
    timing['R']=pd.to_numeric(timing['R'])
    m=timing.pivot(index=['xa','R'],columns='method',values='median_ms')
    q=np.arange(len(m))
    for offset,method,color,label in [(-.18,'original','#71889a','原程序'),(.18,'full',teal,'加速后')]:
        ax.barh(q+offset,m[method],height=.32,color=color,label=label)
        for y,x in zip(q+offset,m[method]):
            ax.text(x*1.08,y,f'{x:.1f}',va='center',fontsize=9.7,color=color)
    ax.set_yticks(q,labels=[f'{xa:g}，{r:g}' for xa,r in m.index])
    ax.set_ylim(len(m)-.45,-.95)
    ax.set_xscale('log')
    ax.set_xlim(5,2000)
    ax.set_xticks([10,30,100,300,1000],labels=['10','30','100','300','1000'])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_title('单点求解耗时，含建网',loc='left',fontsize=12,pad=10,weight='bold')
    ax.set_xlabel('毫秒（对数轴）')
    ax.set_ylabel(r'参数  $(x_a, R)$')
    ax.legend(loc='upper center',ncol=2,frameon=False,fontsize=9.5)
    tab=read('fast_scan').query('n==4096')
    assert len(tab)==2337 and (tab.status=='ok').all()
    bx.set_title('2337 个参数点的绝对差',loc='left',fontsize=12,pad=10,weight='bold')
    bx.axvline(.001,lw=1.5,ls=':',color=gray)
    for key,color,label in [('abs_P',teal,'途中粒子 P'),('abs_W',rust,'途中动能 W')]:
        bx.plot(np.sort(tab[key]*100),100*np.arange(1,len(tab)+1)/len(tab),lw=2.3,c=color,label=label)
    bx.set_xscale('log')
    bx.set_xlim(1.e-9,2.e-3)
    bx.set_ylim(0,104)
    bx.grid(axis='y')
    bx.set_xlabel('绝对差（百分点，对数轴）')
    bx.set_ylabel('不超过该差值的参数点 (%)')
    bx.legend(loc='upper left',frameon=False,fontsize=10)
    save(f,'fast_comparison')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--redraw',action='store_true')
    if not p.parse_args().redraw:
        curve_data()
    inverse()
    particles()
    speed()
