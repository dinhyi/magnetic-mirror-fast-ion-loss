"""Pack a self-contained offline viewer. All 128-bin masses stay in float64."""
import base64
import json
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parents[1]
data=root/'data'/'p0'
tab=pd.read_csv(data/'scan.csv',float_precision="round_trip")
arc=np.load(data/'spectra.npz')
shape=arc['dP'].shape
assert np.all(tab.model.to_numpy().reshape(shape[:-1])==arc["models"])
assert np.all(tab.xa.to_numpy().reshape(shape[:-1])==arc["xa"][:,None,None])
assert np.all(tab.R.to_numpy().reshape(shape[:-1])==arc["R"][None,:,None])
fields='prompt P W mean_E_keV mean_time_s S_end drag drag_ions drag_electrons residual barrier terminal_kinetic negative_mass mean_trapped_to_exit_or_closure_s'.split()
config={k:arc[k].tolist() for k in ['xa','R','models','E_edges_keV','t_edges_s']}
config["fields"]=fields
def pack(x):
    return base64.b64encode(np.asarray(x,dtype='<f8').tobytes(order='C')).decode("ascii")
template=Path(__file__).with_suffix('.html.in').read_text(encoding='utf8')
out=template.replace('__CONFIG__',json.dumps(config)).replace('__MOMENTS__',pack(tab[fields].to_numpy()))
out=out.replace('__MASSES__',pack(arc['dP']))
file=root/'report'/'氘氚磁镜参数浏览器.html'
file.write_text(out,encoding='utf8')
print(file.name,file.stat().st_size)
