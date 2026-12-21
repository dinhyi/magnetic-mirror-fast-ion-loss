'use strict';
const get = id=>document.getElementById(id);
const all = query=>[...document.querySelectorAll(query)];
const text = (id, value)=>{get(id).textContent=value};
const pct=(value,digits=2)=> (100*value).toFixed(digits)+'%';
const f = (v,d=2)=>Number(v).toFixed(d);
const scan = records.filter(r=>r.xa===0.1);
const teal='#006e67', rust='#ac4a1d', purple='#6f5798';
function pick(id,value){
  get(id).querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.val===String(value))));
}
function buttons(id, change){
  get(id).addEventListener('click',ev=>{
    const b=ev.target.closest('button');
    if(!b)return;
    pick(id,b.dataset.val);
    change(b.dataset.val);
  });
}
function cone(){
  const theta=+get('angle').value, k=+get('energy').value;
  const E=35*Math.pow(10,k/100), R=+get('ratio').value;
  const rad=Math.PI/180, h=Math.asin(Math.sqrt(Math.max(0,(1-35/E)/R)));
  const b=Math.cos(h), one=(1-b)/2, threshold=h/rad;
  const excess=E-35-R*E*Math.sin(theta*rad)**2;
  const left=174-118*b, right=174+118*b, dh=118*Math.sin(h);
  get('caps').innerHTML='<rect x="52" y="29" width="'+(left-52)+'" height="240" fill="#f0a366"/>'+
    '<rect x="'+right+'" y="29" width="123" height="240" fill="#f0a366"/>';
  get('rays').innerHTML=h>1e-8?[left,right].map(x=>'<path d="M'+x+' '+(149-dh)+' L174 149 '+x+' '+(149+dh)+'Z"/>').join(''):'';
  get('velocity').setAttribute('transform','rotate('+(-theta)+' 174 149)');
  get('pitchArc').setAttribute('d','M213 149 A39 39 0 0 0 '+(174+39*Math.cos(theta*rad))+' '+(149-39*Math.sin(theta*rad)));
  text('ang',theta+'°');text('eng',f(E,E>999?0:1)+' keV');text('rat',f(R,1));
  const eq=Math.abs(excess)<1e-8;
  const status=k===0?'损失锥已经闭合':eq?'恰好落在边界上':excess>0?'可以从'+(theta<90?'右端':'左端')+'逃逸':'途中折返';
  get('verdict').classList.toggle('bad',excess>1e-8);
  const reason=k===0?'即使沿着磁场飞，动能也只够抵消势垒。':
    '半角 '+f(threshold,2)+'°。'+(eq?'平行动能恰好用尽。':excess>0?'穿过镜喉后还剩 '+f(excess,1)+' keV 平行动能。':'要穿过镜喉，还差 '+f(-excess,1)+' keV。');
  get('verdict').innerHTML='<b>'+status+'</b>'+reason;
  get('ruler').firstElementChild.style.width=pct(b,6);
  get('boundL').style.left=pct(one,6);get('boundR').style.left=pct(1-one,6);
  text('leftPart',pct(one));text('rightPart',pct(one));text('midPart',pct(b));
  text('bothCaps','上图条件下，若方向各向同性，两端合计 '+pct(2*one)+'。各项单独四舍五入。');
  pick('energies',k);
}
['angle','energy','ratio'].forEach(id=>get(id).addEventListener('input',cone));
buttons('energies',v=>{get('energy').value=v;cone()});
get('coneReset').onclick=()=>{get('angle').value=20;get('energy').value=200;get('ratio').value=5;cone()};
cone();

function label(x,y,content,anchor='middle',color='#516770',size=13){
  return '<text x="'+x+'" y="'+y+'" font-size="'+size+'" text-anchor="'+anchor+'" fill="'+color+'">'+content+'</text>';
}
function line(x,y,x2,y2,color='#dce5e2',style=''){
  return '<line x1="'+x+'" y1="'+y+'" x2="'+x2+'" y2="'+y2+'" stroke="'+color+'" '+style+'/>';
}
function poly(values, color, dash='',stroke=2.55){
  return '<polyline points="'+values.map(p=>p.join(',')).join(' ')+'" fill="none" stroke="'+color+'" stroke-width="'+stroke+'" stroke-dasharray="'+dash+'" stroke-linecap="round" stroke-linejoin="round"/>';
}
function dot(x,y,key,c,r){
  if(key==='DE')return '<rect x="'+(x-r)+'" y="'+(y-r)+'" width="'+(2*r)+'" height="'+(2*r)+'" fill="'+c+'" stroke="white" stroke-width="1.2"/>';
  if(key==='flat')return '<path d="M'+x+' '+(y-r-1)+'l'+(r+1)+' '+(r+1)+' '+(-r-1)+' '+(r+1)+' '+(-r-1)+' '+(-r-1)+'Z" fill="'+c+'" stroke="white" stroke-width=".8"/>';
  return '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="white" stroke-width="1.3"/>';
}
let metric='P', selected=5, tipRatio=5;
['scanR','tipR'].forEach(id=>{
  get(id).innerHTML=scan.map(d=>'<button data-val="'+d.R+'">'+d.R+'</button>').join('');
  pick(id,5);
});
function chart(){
  const el=get('lineChart'), w=Math.max(220,el.clientWidth), H=w<470?249:298;
  const low=metric==='P'?0.15:0, high=metric==='P'?.50:.15, flat=get('flat').checked;
  const dx=40, end=w-18, yBottom=H-39, Y=v=>yBottom-(yBottom-24)*(v-low)/(high-low);
  const X=n=>dx+(end-dx)*Math.log(n/2)/Math.log(25);
  el.setAttribute('viewBox','0 0 '+w+' '+H);
  let svg='<title>途中损失占初生'+(metric==='P'?'粒子总数':'总动能')+'的比例</title>';
  for(let t=Math.round(low*100);t<=high*100+.01;t+=metric==='P'?5:3){
    const y=Y(t/100);
    svg+=line(dx,y,end,y)+label(dx-7,y+4,t+'%','end','#516770',12);
  }
  svg+=line(X(selected),23,X(selected),yBottom,'#6f8888','stroke-dasharray="4 4"');
  for (const d of scan) svg+=label(X(d.R),yBottom+23,d.R,'middle',selected===d.R?teal:'#53616c',selected===d.R?16:13);
  const keys=[['sphere',teal,''],['DE',rust,'7 5']];
  if(flat)keys.push(['flat',purple,'1.5 5']);
  keys.forEach(([key,c,dash])=>{
    const points=scan.map(d=>[X(d.R),Y(d[metric+'_'+key])]);
    svg+=poly(points,c,dash);
    points.forEach(([x,y],i)=>{svg+=dot(x,y,key,c,scan[i].R===selected?6:4.2)});
  });
  scan.forEach((d,i)=>{
    const x=X(d.R), left=i?(x+X(scan[i-1].R))/2:0, right=i<4?(x+X(scan[i+1].R))/2:w;
    const hint=keys.map(([key])=>(key==='sphere'?'球面方程':key==='DE'?'论文近似':'角度更新')+' '+pct(d[metric+'_'+key])).join('，');
    svg+='<rect x="'+left+'" y="14" width="'+(right-left)+'" height="'+(H-14)+'" fill="transparent" style="cursor:pointer" data-r="'+d.R+'"><title>镜比 '+d.R+'，'+hint+'</title></rect>';
  });
  el.innerHTML=svg;
  const d=scan.find(d=>d.R===selected), p=d[metric+'_sphere'], q=d[metric+'_DE'];
  get('readout').innerHTML='镜比 '+d.R+' 时，球面方程 <b>'+pct(p)+'</b>，论文近似 <b class="de">'+pct(q)+'</b>'+(flat?'，角度更新 <b class="flat">'+pct(d[metric+'_flat'])+'</b>':'')+'。<br>论文近似比球面方程高 <strong>'+f((q-p)*100)+' 个百分点</strong>，相对于球面结果高 '+pct(q/p-1,1)+'。';
  pick('scanR',selected);
}
get('lineChart').addEventListener('click',e=>{
  const target=e.target.closest('[data-r]'); if(target){selected=+target.dataset.r;chart()}
});
buttons('scanR',v=>{selected=+v;chart()});
buttons('metric',v=>{metric=v;chart()});
get('flat').onchange=chart;

const proofRow=scan.find(r=>r.R===50);
const b0=1-proofRow.prompt, H0=-Math.log1p(-b0*b0), budget=2*b0*proofRow.T;
function M(y){return 2*y+(1-y)*Math.log1p(-y)-(1+y)*Math.log1p(y)}
function bound(){
  const p=+get('trial').value/100, D=Math.max(0,H0*p-M(b0)+M(b0-p)), bad=D>budget;
  text('trialP',pct(p));text('need',f(D,5));text('allow',f(budget,5));
  get('minBar').style.width=pct(D/1.12);get('maxBar').style.width=pct(budget/1.12);
  for(const id of ['minBar','boundVerdict'])get(id).classList.toggle('bad',bad);
  text('boundVerdict',bad?'排除这个数。即使做最有利的分配，仍然差 '+f(D-budget,5)+'。':'没有超过上界。还需要求解球面方程才能确定实际比例。');
  pick('trialCases',+get('trial').value);
}
buttons('trialCases',v=>{get('trial').value=v;bound()});
get('trial').oninput=bound;bound();
function shape(){
  const d=scan.find(r=>r.R===tipRatio), g=d.gamma;
  const el=get('shape'), w=Math.max(200,el.clientWidth), h=222;
  el.setAttribute('viewBox','0 0 '+w+' '+h);
  const X=x=>32+(w-46)*x,Y=y=>h-43-(h-77)*y;
  let svg=label(4,15,'相对谱高','start')+label(w-2,h-1,'相对能差','end');
  [0,.5,1].forEach(x=>{
    svg+=line(32,Y(x),w-14,Y(x))+label(25,Y(x)+4,x,'end','#526c72',12);
    svg+=label(X(x),h-24,x,'middle','#526c72',12);
  });
  svg+=line(32,Y(1),32,Y(0));
  svg+=poly([[X(0),Y(0)],[X(1),Y(1)]],'#839099','5 5',1.7);
  const curve=Array.from({length:150},(_,i)=>{const x=(i/149)**4;return [X(x),Y(x**g)]});
  svg+=poly(curve,teal);
  el.innerHTML=svg;
  text('gamma',f(g,5));
  text('slopeText','数值斜率 '+f(d.slope_1e_5_to_1e_6,5)+'。'+(g>1?'靠近零点时，切线逐渐变平。':'靠近零点时，曲线越来越陡，谱高仍然趋于零。'));
  text('half','若幂律成立，紧靠端点的能窗宽度减半，窗口里的粒子数将约为原来的 '+pct(Math.pow(.5,1+g),1)+'。');
  pick('tipR',tipRatio);
}
buttons('tipR',v=>{tipRatio=+v;shape()});
get('other').querySelector('tbody').innerHTML=records.filter(d=>d.xa!==.1).map(d=>'<tr><td>'+ +(3500*d.xa*d.xa).toFixed(1)+'</td><td>'+d.R+'</td>'+['P_DE','P_sphere','W_DE','W_sphere'].map(k=>'<td>'+f(d[k]*100)+'</td>').join('')+'</tr>').join('');
function fitMath(){
  document.querySelectorAll('.equation').forEach(box=>{
    if (!box.clientWidth) return;
    const formula=box.querySelector('math');
    formula.style.fontSize='';
    const width=formula.getBoundingClientRect().width;
    if (width > box.clientWidth) {
      const size=parseFloat(getComputedStyle(formula).fontSize);
      formula.style.fontSize=Math.max(13,size*(box.clientWidth-6)/width)+'px';
    }
  });
}
chart();shape();fitMath();
if('ResizeObserver' in window){
  let old=0;
  new ResizeObserver(entries=>{const w=entries[0].contentRect.width;if(w!==old){old=w;chart();shape();fitMath()}}).observe(document.querySelector('main'));
}else window.addEventListener('resize',()=>{chart();shape()});

const sections=all('main section'), links=all('#nav a'), proofs=all('details');
function track(){
  const h=document.documentElement.scrollHeight-innerHeight;
  get('progress').style.width=pct(Math.max(0,Math.min(1,scrollY/Math.max(1,h))),2);
  let active=sections.filter(s=>s.getBoundingClientRect().top<=150).length-1;
  if(scrollY>=h-5)active=sections.length-1;
  links.forEach((a,i)=>{if(i===active)a.setAttribute('aria-current','location');else a.removeAttribute('aria-current')});
}
function proofButtons(){
  const isOpen=proofs.every(d=>d.open);
  get('allProofs').setAttribute('aria-expanded',String(isOpen));
  text('allProofs',isOpen?'收起全部推导':'展开全部推导');
  track();
}
proofs.forEach(d=>d.ontoggle=()=>{proofButtons();if(d.open)requestAnimationFrame(fitMath)});
get('allProofs').onclick=()=>{
  const open=proofs.some(d=>!d.open);
  const section=sections.filter(s=>s.getBoundingClientRect().top<=120).pop();
  const y=section?.getBoundingClientRect().top;
  proofs.forEach(d=>d.open=open);
  if(section)scrollBy(0,section.getBoundingClientRect().top-y);
  proofButtons();
};
window.addEventListener('scroll',track,{passive:true});track();
get('print').onclick=()=>window.print();
window.addEventListener('beforeprint',()=>{chart();shape()});
window.addEventListener('afterprint',()=>{chart();shape()});
get('export').onclick=()=>{
  const head=['势垒_keV','镜比','初生即损失占全部初生粒子','途中粒子比例_球面式10','途中粒子比例_角度式14','途中粒子比例_近似式36','途中动能占初生总动能_球面式10','途中动能占初生总动能_角度式14','途中动能占初生总动能_近似式36','候选指数','球面方程端点数值斜率','相对能差1e-7至0.1内损失占全部初生粒子'];
  const values=records.map(d=>[+(3500*d.xa*d.xa).toFixed(1),d.R,d.prompt,d.P_sphere,d.P_flat,d.P_DE,d.W_sphere,d.W_flat,d.W_DE,d.gamma,d.slope_1e_5_to_1e_6,d.P_gap_1e_1]);
  const csv=[head,...values].map(row=>row.join(',')).join('\r\n');
  const url=URL.createObjectURL(new Blob(['\uFEFF',csv],{type:'text/csv;charset=utf-8'}));
  const a=document.createElement('a');a.href=url;a.download='磁镜九组复算数据.csv';a.click();setTimeout(()=>URL.revokeObjectURL(url),2500);
};
