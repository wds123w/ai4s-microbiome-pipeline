/* ===== AI4S Microbiome Report — Interactive charts ===== */
const COLORS = {'gut':'#2c7bb6','left palm':'#f5912b','right palm':'#4caf50','tongue':'#e0524a'};
const BASE = 'assets/figures/';

/* Flow diagram */
(function buildFlow(){
  const steps = [
    ['S0','数据准备','QIIME2→TSV'],['S1','校验对齐','方向/深度'],
    ['S2','质控过滤','min_count=2'],['S3','Alpha/Beta','PCoA+置换'],
    ['S4','差异丰度','KW+BH-FDR'],['S5','出版级图','300 dpi'],['S6','报告/网页','JSON+HTML']
  ];
  document.getElementById('flow').innerHTML = steps.map(([n,t,d])=>
    `<div class="flow-step"><div class="n">${n}</div><div class="t">${t}</div><div class="d">${d}</div></div>`
  ).join('');
})();

const PLOT_LAYOUT = {
  paper_bgcolor:'#fff', plot_bgcolor:'#fff',
  font:{family:'Segoe UI, Microsoft YaHei, sans-serif', size:12, color:'#43536a'},
  margin:{l:55,r:20,t:20,b:55}, hoverlabel:{bgcolor:'#12202e',font:{color:'#fff'}},
  showlegend:true, legend:{orientation:'h', y:-0.18, x:0, font:{size:11}}
};
const CONFIG = {responsive:true, displayModeBar:true, modeBarButtonsToRemove:['lasso2d','select2d']};
const merge = (a,b)=>Object.assign({},a,b);

function renderStats(d){
  const per = d.beta_tests?.PERMANOVA||{}, ano = d.beta_tests?.ANOSIM||{};
  const items = [
    {v:(per.pseudo_F||0).toFixed(2), k:'PERMANOVA pseudo-F', sub:`R²=${(per.R2||0).toFixed(3)} · p<10⁻⁴`},
    {v:(ano.R||0).toFixed(3), k:'ANOSIM R', sub:'组间差异强 · p<10⁻⁴'},
    {v:(d.summary?.n_samples||34)+'', k:'样本数 / 分组数', sub:'4 个身体部位'},
    {v:(d.alpha_tests?.Shannon?.p||0).toExponential(2), k:'Shannon Kruskal p', sub:`ε²=${(d.alpha_tests?.Shannon?.effect||0).toFixed(3)}`}
  ];
  document.getElementById('stat-grid').innerHTML = items.map(i=>
    `<div class="stat"><div class="v">${i.v}</div><div class="k">${i.k}</div><div class="sub">${i.sub}</div></div>`
  ).join('');
}

function renderEnv(d){
  const m = d.manifest||{}, v = m.versions||{};
  const rows = [['Python',m.python||'3.13'],['NumPy',v.numpy||'—'],['pandas',v.pandas||'—'],
    ['SciPy',v.scipy||'—'],['matplotlib',v.matplotlib||'—'],['生成时间',(m.generated_at||'').replace('T',' ')]];
  document.getElementById('env-table').innerHTML =
    '<table>'+rows.map(([k,val])=>`<tr><th>${k}</th><td>${val}</td></tr>`).join('')+'</table>';
}

function renderPcoa(d){
  const p = d.pcoa; if(!p) return;
  const traces = [...new Set(p.groups)].map(g=>{
    const idx = p.groups.map((x,i)=>x===g?i:-1).filter(i=>i>=0);
    return {x:idx.map(i=>p.coords[i][0]), y:idx.map(i=>p.coords[i][1]),
      text:idx.map(i=>p.samples[i]), mode:'markers', type:'scatter', name:g,
      marker:{size:9,color:COLORS[g]||'#888',opacity:.85,line:{width:1,color:'#fff'}}};
  });
  const [v1,v2] = p.variance;
  Plotly.newPlot('plot-pcoa', traces, merge(PLOT_LAYOUT,{
    xaxis:{title:`PCoA1 (${v1}%)`, zeroline:true, zerolinecolor:'#e4eaf1',gridcolor:'#f0f3f7'},
    yaxis:{title:`PCoA2 (${v2}%)`, zeroline:true, zerolinecolor:'#e4eaf1',gridcolor:'#f0f3f7'},
    hovermode:'closest', legend:{orientation:'h',y:-0.16,x:0,font:{size:11}}
  }), CONFIG);
}

function renderAlpha(d){
  const a = d.alpha; if(!a) return;
  const groups = [...new Set(a.groups)].sort();
  const vals = a.metrics.Shannon||[];
  const traces = groups.map(g=>({
    y:a.groups.map((x,i)=>x===g?vals[i]:null).filter(v=>v!==null),
    type:'box', name:g, boxpoints:'all', jitter:.4, pointpos:0,
    marker:{color:COLORS[g]||'#888',size:5},
    line:{color:COLORS[g]||'#888'}, fillcolor:'rgba(0,0,0,0)'
  }));
  Plotly.newPlot('plot-alpha', traces, merge(PLOT_LAYOUT,{
    yaxis:{title:'Shannon 指数',gridcolor:'#f0f3f7'}, showlegend:false,
    margin:{l:50,r:15,t:15,b:45}
  }), CONFIG);
}

function renderComposition(d){
  const c = d.stacked_phylum; if(!c) return;
  const groups = [...new Set(c.groups)];
  // 按组求平均
  const taxaIdx = c.taxa.map((_,j)=>j);
  const grouped = groups.map(g=>{
    const rows = c.groups.map((x,i)=>x===g?i:-1).filter(i=>i>=0);
    return {g, mean:taxaIdx.map(j=>rows.reduce((s,i)=>s+c.values[i][j],0)/rows.length)};
  });
  const traces = c.taxa.map((t,j)=>({
    x:grouped.map(o=>o.g), y:grouped.map(o=>(o.mean[j]*100).toFixed(1)),
    type:'bar', name:t, hovertemplate:`%{x}<br>${t}: %{y}%<extra></extra>`
  }));
  Plotly.newPlot('plot-composition', traces, merge(PLOT_LAYOUT,{
    barmode:'stack', yaxis:{title:'相对丰度 (%)',gridcolor:'#f0f3f7'},
    xaxis:{title:'身体部位'}, margin:{l:52,r:15,t:15,b:50}
  }), CONFIG);
}

function renderHeatmap(d){
  const g = d.genus_by_group; if(!g) return;
  // 取对数以突出差异
  const z = g.values.map(row=>row.map(v=>Math.log10(v*100+0.01)));
  Plotly.newPlot('plot-heatmap', [{
    z, x:g.taxa, y:g.groups, type:'heatmap',
    colorscale:[[0,'#f7fbff'],[0.4,'#9ecae1'],[0.7,'#3182bd'],[1,'#08519c']],
    colorbar:{title:'log₁₀(%)',thickness:12,len:.8},
    hovertemplate:'%{y} · %{x}<br>log₁₀丰度:%{z:.2f}<extra></extra>'
  }], merge(PLOT_LAYOUT,{
    margin:{l:95,r:15,t:15,b:95}, xaxis:{tickangle:-55,tickfont:{size:10}},
    yaxis:{tickfont:{size:11}}
  }), CONFIG);
}

function renderRarefaction(d){
  const r = d.rarefaction; if(!r) return;
  const groups = Object.keys(r[0]).filter(k=>k!=='depth');
  const palette = {'gut':'#2c7bb6','left palm':'#f5912b','right palm':'#4caf50','tongue':'#e0524a'};
  const traces = groups.map(g=>({
    x:r.map(o=>o.depth), y:r.map(o=>o[g]), type:'scatter', mode:'lines+markers',
    name:g, line:{color:palette[g]||'#888',width:2}, marker:{size:4}
  }));
  Plotly.newPlot('plot-rarefaction', traces, merge(PLOT_LAYOUT,{
    xaxis:{title:'测序深度 (reads)',gridcolor:'#f0f3f7'},
    yaxis:{title:'期望观测 ASV 数',gridcolor:'#f0f3f7'},
    legend:{orientation:'h',y:-0.16,x:0,font:{size:10}}
  }), CONFIG);
}

function renderVolcano(data){
  const top = data.top||[];
  const traces = [
    {x:top.map(o=>o.log2FC), y:top.map(o=>-Math.log10(o.qvalue||1e-9)),
     mode:'markers', type:'scatter', name:'差异 ASV',
     text:top.map(o=>`${o.genus} · log₂FC=${Number(o.log2FC).toFixed(1)}<br>q=${Number(o.qvalue).toExponential(2)}`),
     hovertemplate:'%{text}<extra></extra>',
     marker:{size:9,color:top.map(o=>o.log2FC>0?'#e0524a':'#2c7bb6'),opacity:.8,line:{width:.5,color:'#fff'}}}
  ];
  Plotly.newPlot('plot-volcano', traces, merge(PLOT_LAYOUT,{
    xaxis:{title:'log₂ fold change (gut / tongue)',gridcolor:'#f0f3f7',zeroline:true,zerolinecolor:'#ccc'},
    yaxis:{title:'−log₁₀(q)',gridcolor:'#f0f3f7'},
    showlegend:false, margin:{l:52,r:15,t:15,b:50}
  }), CONFIG);
}

(async function init(){
  try{
    const [d, diff] = await Promise.all([
      fetch('data/analysis.json').then(r=>r.json()),
      fetch('data/differential.json').then(r=>r.json())
    ]);
    renderStats(d); renderEnv(d);
    renderPcoa(d); renderAlpha(d); renderComposition(d);
    renderHeatmap(d); renderRarefaction(d); renderVolcano(diff);
  }catch(e){
    console.error('加载分析数据失败:', e);
    document.querySelectorAll('.plot').forEach(el=>{
      el.innerHTML = '<p style="color:#7c8ba0;font-size:13px;padding:40px;text-align:center">图表加载中，请通过本地服务器或 GitHub Pages 访问以载入数据。</p>';
    });
  }
})();
