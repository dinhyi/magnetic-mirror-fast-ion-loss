"""Draw manuscript Figure 11 from the two independent checks."""
import pandas as pd
from mirror_manuscript_results import DATA, panels, save, BLUE, TEAL, RED, GRAY

data = DATA/"flight"
pairs = pd.read_csv(data/"clock_pairs.csv")
bridge = pd.read_csv(data/"clock_bridges.csv")
fig,a,b = panels()
for axis,title,xlabel in [
    (a,"(a)  全部截面的二阶系数差","端面间距  l"),
    (b,"(b)  独立布朗桥模拟","局部轴向位移  x")]:
    axis.set_title(title,loc="left",weight="bold",pad=11,fontsize=13)
    axis.set_xlabel(xlabel)
    axis.set_xticks([0,.0025,.005,.0075,.01],labels=["0","0.0025","0.005","0.0075","0.01"])
    axis.set_xlim(-.00018,.0104)
    axis.axhline(1,color=GRAY,ls="--",lw=1.4)
for key,color,label,mark in [("energy",BLUE,"到端动能","o"),("number",TEAL,"粒子数","s"),
                             ("variable_energy",RED,"变速动能","^")]:
    sub = pairs[(pairs.legendre==pairs.legendre.max()) &
                (pairs.length<=.01) & (pairs.weight==key)]
    if len(sub):
        a.plot(sub.length,sub.scaled,marker=mark,color=color,lw=1.6,
               markersize=5,label=label)
    sub = bridge[(bridge.steps==bridge.steps.max()) & (bridge.weight==key)]
    b.errorbar(sub.x,sub.scaled,yerr=2*sub.se,fmt=mark+"-",color=color,
               capsize=3,lw=1.5,markersize=4.5,label=label)
a.set_ylim(.9885,1.003)
b.set_ylim(.932,1.01)
a.set_ylabel("二阶系数差 / 理论首项")
b.set_ylabel("短程密度差 / 理论极限")
a.legend(loc="lower left")
b.legend(loc="lower left")
save(fig,"clock")
