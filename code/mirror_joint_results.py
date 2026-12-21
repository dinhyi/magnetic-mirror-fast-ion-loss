"""Reproduce the joint contrasts, threshold interpolation and figures 12 and 13."""
import numpy as np
import pandas as pd
from mirror_manuscript_results import panels, save, BLUE, RED, TEAL, GRAY, DATA

BASE=DATA/'flight'


def contrast():
    d0=pd.read_csv(BASE/'joint_zero.csv').iloc[:5].set_index('R')
    d1=pd.read_csv(BASE/'joint_one.csv').iloc[:5].set_index('R')
    rows=[]
    for r in sorted(d0.index):
        a,b=d0.loc[r],d1.loc[r]
        assert a.level==b.level==8 and a.length_m==b.length_m==10
        for k in ['K','P']:
            u=a[k+'_instant']
            v=b[k+'_instant']
            x,y=a[k],b[k]
            rows.append(dict(R=r,metric=k,instant_off=u,flight_off=x,
                        instant_on=v,flight_on=y,flight_off_se=a[k+'_se'],flight_on_se=b[k+'_se'],
                        speed_at_10m=y-x,transit_off=x-u,transit_on=y-v,interaction=(y-v)-(x-u),
                        interaction_se=np.hypot(a[k+'_se'],b[k+'_se'])))
    diff=pd.DataFrame(rows)
    diff.to_csv(BASE/'joint_contrast.csv',index=False)
    print(diff[['R','metric','transit_off','transit_on','interaction','interaction_se']].round(8).to_string(index=False))
    target=pd.read_csv(BASE/'joint_target.csv').set_index('R')
    result=[]
    for d,k,lo,hi in [(0,'K_instant',39.8,39.9),(0,'K',39.5,39.7),
                       (1,'K_instant',40.35,40.45),(1,'K',40.1,40.2)]:
        y0,y1=target.loc[lo,k],target.loc[hi,k]
        assert y0>.05>y1
        t=(y0-.05)/(y0-y1)
        result.append(dict(diffusion=d,length_m=0 if k=='K_instant' else 10,
                        R_lo=lo,R_hi=hi,K_lo=y0,K_hi=y1,R_linear=lo+t*(hi-lo)))
    pd.DataFrame(result).to_csv(BASE/'joint_roots.csv',index=False)
    print(pd.DataFrame(result).round(8))
    return diff,target


def joint_plot(diff,target):
    fig,a,b=panels()
    fig.subplots_adjust(wspace=.37,left=.09,bottom=.19)
    a.set_title('(a)  速率扩散如何移动 5% 交点',loc='left',fontsize=13,pad=11,weight='bold')
    b.set_title('(b)  10 米飞行减少的出射粒子',loc='left',fontsize=13,pad=11,weight='bold')
    a.axhline(5.,ls='--',lw=1.2,color=GRAY)
    for d,name,color in [(0,'关',BLUE),(1,'开',TEAL)]:
        base=pd.read_csv(BASE/('joint_one.csv' if d else 'joint_zero.csv')).iloc[:5]
        refine=target[(target.diffusion==d)&(target.index!=40)].reset_index()
        t=pd.concat([base,refine]).query("39<=R<=41").sort_values('R')
        for k,sty,lab in [('K_instant','--','即时'),('K','-','10 米')]:
            a.plot(t.R,100*t[k],sty,marker='o' if k=='K' else None,color=color,
                   ms=3.7,lw=1.9,label=lab+'，扩散'+name)
        u=diff[diff.metric=='P']
        loc=np.arange(len(u))+(d-.5)*.35
        key='on' if d else 'off'
        b.bar(loc,-100*u['transit_'+key],width=.33,color=color,label='速率扩散'+name)
        b.errorbar(loc,-100*u['transit_'+key],yerr=200*u['flight_'+key+'_se'],
                   capsize=2.7,ecolor='#162f46',fmt='none',lw=1.2)
    a.set_xlim(39,41)
    a.set_ylim(4.90,5.10)
    a.set_xticks([39,39.5,40,40.5,41])
    a.set_ylabel('到端动能 / 初生总动能  (%)')
    a.legend(loc='lower left',fontsize=9,handlelength=1.8,ncol=1,labelspacing=.27)
    a.set_xlabel('镜比 R')
    b.set_xticks(range(len(u)),labels=[str(int(i)) for i in u.R])
    b.set_ylim(0,.5)
    b.set_xlabel('镜比 R')
    b.set_ylabel('首次入锥比例与出射比例之差（百分点）')
    b.legend(ncol=2,loc='upper center',fontsize=9.8)
    save(fig,'joint')


def transition_plot():
    pred=pd.read_csv(BASE/'transition_predictions.csv')
    part=pred[(pred.weight=='K')&(pred.transition.between(.25,4))].copy()
    part=part.sort_values('transition')
    fig,a,b=panels()
    fig.subplots_adjust(wspace=.34,left=.09,bottom=.19)
    a.set_title('(a)  过渡区内的动能误差',loc='left',fontsize=13,pad=11,weight='bold')
    b.set_title('(b)  单独检验实际飞行修正',loc='left',fontsize=13,pad=11,weight='bold')
    for key,lab,c,m in [('leading','定理 4 首项',GRAY,'x'),('pade','两系数分式',RED,'^'),
                        ('matched','规则检查加修正',TEAL,'o')]:
        a.scatter(part.transition,100*abs(part[key]/part.mc-1),color=c,s=20,marker=m,label=lab)
    a.set_xscale('log',base=2)
    a.set_yscale('log')
    a.set_xticks([.25,.5,1,2,4],labels=['0.25','0.5','1','2','4'])
    a.set_xlim(.235,4.25)
    a.set_ylim(.0001,120)
    a.set_ylabel('相对模拟的绝对偏差  (%)')
    a.set_xlabel(r'$4Rl/\ln R$')
    a.legend(loc='lower left',fontsize=9.5)
    hold=pd.read_csv(BASE/'transition_long.csv')
    hold=hold[hold.length==.1].sort_values('R')
    for key,lab,c,offset in [('regular','规则检查',BLUE,-.06),('matched','加定理 6 修正',TEAL,.06)]:
        b.errorbar(np.arange(len(hold))+offset,100*(hold[key]/hold.mc-1),
                   yerr=200*hold[key]*hold.se/hold.mc**2,capsize=3,color=c,fmt='o-',ms=5,lw=1.6,label=lab)
    b.axhline(0.,ls='--',lw=1,color=GRAY)
    b.set_xticks(range(len(hold)),labels=[str(int(r)) for r in hold.R])
    b.set_xlabel('镜比 R')
    b.set_ylabel('相对模拟的有符号偏差  (%)')
    b.legend(loc='lower right',fontsize=10)
    save(fig,'transition')


if __name__=="__main__":
    difference,grid=contrast()
    joint_plot(difference,grid)
    transition_plot()
