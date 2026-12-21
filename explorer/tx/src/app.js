"use strict";
/* Browser controller. Every view is derived from the same ranked records. */
(()=>{
  const $=id=>document.getElementById(id);
  const {icon,esc,num,pct,pill}=Views;
  const modal=$("modal"),body=$("modalBody"),chart=$("chart"),tooltip=$("tooltip");
  const s={set:"strict",query:"",filters:{},sort:"rank",direction:1,tab:"profile",
    kind:"usage",selected:"ENST00000340766.9",page:0};
  const pageSize=20;
  let cfg=Tx.preset("study"),data,template,pool=[],ranked=[],rows=[],current,busy=false,timer;
  const cohortName=()=>Tx.sets.find(x=>x[0]===s.set)[1];
  const original=Tx.defaults();
  const weights=()=>Tx.weights(cfg);
  const weightHelp=WeightHelp.install({read:()=>{
    const parts=current?.parts;
    return {mode:"isoforms",weights:weights(),location:cfg.location,record:current?.r,
      controls:Tx.controls,transcriptKeys:[...Tx.txKeys,"fixed"],
      points:parts?{...parts.transcript,...parts.evidence,mult:parts.part}:{}};
  }});
  const mode=()=>["study","off","transcript","gene"].find(key=>{
    const option=Tx.preset(key);
    return cfg.location===option.location&&Tx.controls.every(([k])=>cfg.values[k]===option.values[k]);
  })||"custom";
  const columns=[
    ["rank","Rank"],["symbol","Gene",1],["tx","Transcript",1],["score","Score"],["gain","Rank gain"],
    ["tpm","Testis TPM"],["use","Usage"],["support","Sperm evidence",1],["type","CDS comparison",1],
    ["peptides","Matches"],["unique","Distinguishing"]
  ];
  const fields=[
    ["tpm","Minimum testis TPM",0],["use","Minimum usage (%)",0,100],
    ["contrast","Minimum usage ratio (fold)",1],["detect","Minimum samples ≥1 TPM (%)",0,100],
    ["sperm","Sperm evidence",{any:"RNA or protein",detected:"Protein detected",both:"Both RNA and protein",onlyProtein:"Protein only",onlyRna:"RNA only",none:"Neither"}],
    ["assay","Sperm RNA threshold",{"0.1":"> 0.1 TPM","0.5":"> 0.5 TPM","1":"> 1 TPM","5":"> 5 TPM"}],
    ["structure","Coding sequence",{different:"Different CDS",same:"Same CDS, different exons",self:"No distinct comparator",missing:"Unassessed",fig5:"Original CDS top 20"}],
    ["peptide","Peptide evidence",{any:"Any match",within:"Distinguishing within gene",shared:"Shared matches only",zero:"Assessed, no match",missing:"Unassessed"}],
    ["tm","Transmembrane feature",{yes:"Annotated",no:"No flag",unassessed:"Unassessed"}],
    ["target","Gene annotation",{any:"Any Open Targets modality",small:"Small molecule",antibody:"Antibody",degradation:"Targeted degradation",fertility:"Reproductive evidence"}],
    ["chr","Chromosome",Object.fromEntries([...Array.from({length:22},(_,i)=>i+1),"X","Y"].map(k=>["chr"+k,String(k)]))]
  ];
  function active(){
    return fields.filter(([k])=>s.filters[k]).map(([k,label,opts])=>[label,typeof opts==="object"?opts[s.filters[k]]:s.filters[k],k]);
  }
  function toast(message){
    clearTimeout(timer);
    $("toast").textContent=message;
    $("toast").hidden=false;
    timer=setTimeout(()=>$("toast").hidden=true,3600);
  }
  function show(title,html,kind=""){
    tooltip.hidden=true;
    modal.className=kind;
    $("modalTitle").textContent=title;
    body.innerHTML=html;
    if(!modal.open)modal.showModal();
    body.scrollTop=0;
    $("close").focus({preventScroll:true});
  }
  function plot(exported=false){
    const info=Plot.specs[s.kind];
    const svg=Plot.scatter({items:rows,kind:s.kind,chosen:s.selected,max:pool.length,
      width:exported?990:chart.clientWidth,height:exported?635:chart.clientHeight,exported,title:cohortName()});
    if(exported)return svg;
    $("plotHeading").textContent=info.title;
    $("plotNote").textContent=info.guide;
    $("plotHelp").dataset.help=info.help;
    $("plotMode").value=s.kind;
    chart.innerHTML=svg;
  }
  window.studySelection=()=>current?.r.id;
  function detail(keep=false){
    const offset=keep?$("detail").scrollTop:0;
    $("tabs").hidden=!current;
    if(!current){
      $("identity").innerHTML="<h2>No matches</h2>";
      $("detail").innerHTML='<p>Try a broader search or choose a different candidate set.</p><br><button class="border" data-action="clear">Clear filters and search</button>';
      return;
    }
    const r=current.r;
    $("identity").innerHTML=Views.title(current,pool.length);
    if(parent!==window){
      for(const [to,label] of [["genome","Genome"],["iso","Isoforms"]]){
        const item=document.createElement("button");item.className="mapbtn";item.textContent=label;
        item.onclick=()=>parent.switchTab(to,r.id);$("identity").append(item);
      }
      const link=document.createElement("button");link.className="text";
      link.textContent="Compare evidence ↗";
      link.onclick=()=>parent.compareGene(r.id);$("identity").append(link);
    }
    document.querySelectorAll("#tabs button").forEach(b=>b.setAttribute("aria-pressed",b.dataset.tab===s.tab));
    const view={
      profile:()=>Views.expression(r),structure:()=>Views.structure(r,data.models[r.symbol]),
      peptides:()=>Views.peptides(r),evidence:()=>Views.evidence(r),points:()=>Views.breakdown(current,weights())
    };
    $("detail").innerHTML=view[s.tab]();
    $("detail").scrollTop=offset;
  }
  const retained=()=>ranked.filter(a=>a.old<=20&&a.rank<=20).length;
  function openPair({leader,selected}) {
    const w=weights();
    Ranking.open({rows,leader,selected,name:"transcript",show:(title,html)=>show(title,html,"wide"),
      tieRule:"Ties use the weighted transcript subtotal and then the stable identifiers.",
      notes:`Both candidates receive ${Tx.round(65*w.mult,5)} fixed points (65 × ${w.mult}), included in the totals and omitted from the bars. Transcript bars include the multiplier. The score rounds the transcript subtotal before multiplication. Features scoring zero for both are hidden.`,
      save:({text,filename})=>save(filename,text,"text/tab-separated-values;charset=utf-8"),
      detail:({r,parts})=>({
        profile:`Testis share ${pct(r.use)} · Highest other share ${pct(r.otherUse)} · Testis ${num(r.tpm)} TPM`,
        fixed:Tx.round(65*w.mult,5),
        points:Object.fromEntries([
          ...Tx.txKeys.map(k=>[Tx.labels[k],Tx.round(parts.transcript[k]*w.mult,6)]),
          ...Tx.geneKeys.map(k=>[Tx.labels[k],parts.evidence[k]])
        ])
      })});
  }
  function table(){
    Ranking.render({rows,sort:s.sort,direction:s.direction,selected:current,size:pool.length,
      label:columns.find(c=>c[0]===s.sort)[1],compare:openPair,go:leader=>{
        Object.assign(s,{sort:"rank",direction:1,selected:leader.r.tx,tab:"profile"});
        refresh();$("identity").scrollIntoView({block:"nearest"});
      }});
    const first=s.page*pageSize,last=Math.min(first+pageSize,rows.length);
    const headers=columns.map(([k,label,left])=>{
      const chosen=s.sort===k,order=chosen?(s.direction===1?"ascending":"descending"):"none";
      return `<th class="${left?"left":""}" aria-sort="${order}"><button data-sort="${k}">${label} ${chosen?(s.direction===1?"↑":"↓"):icon("sort",12)}</button></th>`;
    }).join("");
    const html=rows.slice(first,last).map(a=>{
      const r=a.r,selected=r.tx===s.selected;
      const flag=s.set==="cds"&&r.fig5?`<span title="CDS top 20, rank ${r.fig5}" aria-label="CDS top 20, rank ${r.fig5}"> ★</span>`:"";
      return `<tr data-id="${esc(r.tx)}" class="${selected?"chosen":""}" tabindex="0" aria-current="${selected}">
        <td>${a.rank}</td><td class="left symbol">${Plot.dot(Plot.group(r))}&nbsp; ${esc(r.symbol)}${flag}</td>
        <td class="left">${esc(r.tx)}</td><td title="${a.score}"><b>${a.score.toFixed(2)}</b></td>
        <td class="${a.gain>0?"up":a.gain<0?"down":""}">${a.gain>0?"+":""}${a.gain}</td>
        <td>${num(r.tpm)}</td><td>${pct(r.use)}</td><td class="left">${Views.support(r)}</td>
        <td class="left faint">${Tx.type(r)}</td><td>${r.peptides?.length??"—"}</td>
        <td>${r.unique?pill(r.unique,"alt"):r.unique??"—"}</td></tr>`;
    }).join("");
    $("ranking").tHead.innerHTML=`<tr>${headers}</tr>`;
    $("ranking").tBodies[0].innerHTML=html||`<tr><td class="empty" colspan="${columns.length}">No candidates match these filters.</td></tr>`;
    $("pager").innerHTML=`<span>${rows.length?`${first+1}–${last} of ${rows.length}`:"0 candidates"}</span>
      <span class="flex"><button class="square" aria-label="Previous page" data-page="-1" ${first?"":"disabled"}>${icon("left")}</button>
      Page ${s.page+1} of ${Math.max(1,Math.ceil(rows.length/pageSize))}
      <button class="square" aria-label="Next page" data-page="1" ${last<rows.length?"":"disabled"}>${icon("right")}</button></span>`;
  }
  function refresh({score=false,newPage=true}={}){
    if(score)ranked=Tx.rank(pool,weights());
    rows=Tx.visible(ranked,s);
    if(newPage){s.page=0;$("ranking").parentElement.scrollTop=0;}
    current=rows.find(a=>a.r.tx===s.selected)||rows[0];
    if(current)s.selected=current.r.tx;
    const filters=active(),custom=mode()!=="study";
    $("modified").hidden=!custom;
    $("clear").hidden=!filters.length&&!s.query;
    $("filters").classList.toggle("active",!!filters.length);
    $("filterLabel").textContent=filters.length?"Filters ("+filters.length+")":"Filters";
    $("activeChips").innerHTML=filters.map(([key,v,k])=>`<button class="chip" data-remove="${k}">${esc(key+" · "+v)} ${icon("close",12)}</button>`).join("");
    $("total").textContent=rows.length===pool.length?pool.length:rows.length+" of "+pool.length;
    $("findName").textContent=current?"Find "+current.r.symbol:"Find selected";
    ["find","tsv","savePlot"].forEach(id=>$(id).disabled=!rows.length);
    $("export").disabled=busy||!rows.length;
    $("rankInfo").textContent=(custom?"Custom weights":"Study weights")+" · "+(s.set==="cds"?
      `★ CDS top 20 · ${retained()} still in the top 20 of 159`:
      `Ranks within ${cohortName()} before filtering · A dash means unassessed`);
    table();detail(score);plot();
  }
  function choose(id,{selected=s.selected,tab,kind=s.kind}={}){
    Object.assign(s,{set:id,selected,query:"",filters:{},direction:1,sort:"rank",kind,
      tab:tab||(id==="cds"?"structure":["matched","distinct"].includes(id)?"peptides":"profile")});
    $("query").value="";
    pool=Tx.cohort(data.items,id);
    document.querySelectorAll("[data-set]").forEach(b=>b.setAttribute("aria-pressed",id===b.dataset.set));
    $("setHint").textContent=Tx.sets.find(t=>t[0]===id)[3];
    refresh({score:true});$("detail").scrollTop=0;
  }
  function select(tx,find=false){
    const idx=rows.findIndex(a=>a.r.tx===tx);
    if(idx<0)return;
    s.selected=tx;current=rows[idx];s.page=Math.floor(idx/pageSize);
    $("findName").textContent="Find "+current.r.symbol;
    table();detail();plot();
    if(find)$("ranking").querySelector(".chosen")?.focus({preventScroll:false});
  }
  function clearFilters(){
    $("query").value="";s.query="";s.filters={};refresh();
  }
  function filters(){
    const inputs=fields.map(([k,label,options,max])=>{
      const v=s.filters[k]||"";
      const box=typeof options==="object"?
        `<select name="${k}"><option value="">Any</option>${Object.entries(options).map(([x,label])=>`<option value="${x}" ${x===v?"selected":""}>${esc(label)}</option>`).join("")}</select>`:
        `<input type="number" name="${k}" placeholder="Any" min="${options}" max="${max??1000000000}" step="any" value="${esc(v)}">`;
      return `<label>${esc(label)}${box}</label>`;
    }).join("");
    show("Filter "+cohortName(),`<p>These filters narrow the list and downloads. Ranks stay relative to all ${pool.length} candidates in this set.</p>
      <form id="filterForm"><div class="fields">${inputs}</div><div class="dialogFooter">
      <button type="button" class="text" data-help="filters">Filter guide</button>
      <div class="flex"><button type="button" class="secondary" id="removeFilters">Clear</button>
      <button type="submit" class="primary">Apply filters</button></div></div></form>`);
    $("removeFilters").onclick=()=>body.querySelectorAll("input,select").forEach(el=>el.value="");
    $("filterForm").onsubmit=e=>{
      e.preventDefault();s.filters=Object.fromEntries([...new FormData(e.target)].filter(([,v])=>v!==""));
      modal.close();refresh();
    };
  }

  function scoring(){
    const controls=Tx.groups.map(g=>`<details ${["loc","transcript"].includes(g.id)?"open":""}>
      <summary>${g.title}</summary><p>${g.help}</p>${g.controls.map(([key,label,,max,step=.5])=>{
        const limits=`min="0" max="${max}" step="${step}" data-weight="${key}"`;
        return `<div class="slider" id="slider-${key}"><div class="row">
          <div class="wh-label"><label for="num-${key}">${label}</label>${WeightHelp.button(key,label)}</div>
          <input id="num-${key}" type="number" ${limits}></div>
          <input aria-label="${label}" id="w-${key}" type="range" ${limits}></div>`;
      }).join("")}</details>`).join("");
    show("Score weights",`<div class="presetHeader"><p class="weightNote">Change the weights to reorder this set. The study criteria stay fixed.</p>
      <div class="row" style="margin-bottom:14px"><select id="preset" aria-label="Scoring preset">
      <option value="study">Study weights</option><option value="off">No localisation points</option>
      <option value="transcript">Transcript only</option><option value="gene">Gene evidence only</option>
      <option value="custom" disabled>Custom weights</option></select>
      <button class="text" id="reset">${icon("undo")} Reset</button></div>
      <div class="wh-switch"><label for="useLocation">Use localisation</label>${WeightHelp.button("location","Use localisation")}
        <label class="switch"><input type="checkbox" id="useLocation" aria-label="Use localisation"></label></div>
      <div id="effect" aria-live="polite"></div>
      <div class="row" style="margin-top:11px"><button class="text" data-help="score">How scoring works</button><button class="text" id="movement">View rank changes →</button></div>
      </div>${controls}<div class="weightFoot"><span class="footnote">Changes apply immediately.</span><button data-close class="primary">Done</button></div>`,"drawer");
    const sync=()=>{
      $("preset").value=mode();$("useLocation").checked=cfg.location;
      const w=weights();
      for(const [key] of Tx.controls){
        for(const prefix of ["w-","num-"]){
          const field=$(prefix+key);
          field.value=w[key];field.disabled=(Tx.locKeys.includes(key)&&!cfg.location) ||
            (Tx.txKeys.includes(key) && w.mult===0);
        }
        $("slider-"+key).classList.toggle("dirty",w[key]!==original[key]);
      }
      const top=Math.min(pool.length,20);
      $("effect").innerHTML=`<div class="row"><b>${cohortName()} · ${pool.length}</b>
        <span>${ranked.filter(a=>a.gain).length} ranks changed</span></div>
        <div class="row"><span>${retained()} of top ${top} retained</span>
        <b>${current?esc(current.r.symbol)+" &nbsp; "+current.old+" → "+current.rank:""}</b></div>
        ${w.mult===0?"<div>Transcript score is off. Raise the multiplier to use transcript weights.</div>":""}
        ${!cfg.location&&s.set==="review"?'<div>Review membership stays fixed. Use Sperm evidence for all 207 supported genes.</div>':""}`;
    };
    const update=()=>{refresh({score:true});sync();weightHelp.refresh();};
    const change=field=>{
      const n=field.valueAsNumber,key=field.dataset.weight;
      if(Number.isFinite(n)){
        const bounded=Math.max(0,Math.min(+field.max,n));
        cfg.values[key]=Tx.round(Math.round(bounded/+field.step)*+field.step,1);
      }
      update();
    };
    for(const [key] of Tx.controls){
      $("w-"+key).oninput=e=>change(e.target);
      $("num-"+key).onchange=e=>change(e.target);
    }
    $("preset").onchange=e=>{cfg=Tx.preset(e.target.value);update();};
    $("reset").onclick=()=>{cfg=Tx.preset("study");s.sort="rank";s.direction=1;update();};
    $("useLocation").onchange=e=>{cfg.location=e.target.checked;update();};
    $("movement").onclick=()=>{s.kind="ranks";$("plotMode").value=s.kind;plot();modal.close();};
    sync();
  }
  function save(name,content,type){
    const blob=content instanceof Blob?content:new Blob([content],{type});
    const link=document.createElement("a");
    link.href=URL.createObjectURL(blob);link.download=name;document.body.append(link);
    link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(link.href),30000);
  }
  const report=(items=rows)=>Report.sheets({name:cohortName(),size:pool.length,items,w:weights(),
    location:cfg.location,query:s.query,filters:active(),order:columns.find(c=>c[0]===s.sort)[1]+(s.direction===1?" ascending":" descending")});
  const filename=()=>`Transcripts_${s.set}_${mode()}`;
  async function excel(){
    if(busy||!rows.length)return;
    busy=true;$("export").disabled=true;$("exportText").textContent="Preparing…";
    const name=filename();
    try{
      const sheets=report();
      const result=await Exporter.make(sheets,template);
      save(name+".xlsx",result);
      toast("Excel workbook prepared for "+sheets[0].rows.length+" candidates.");
    }catch(e){
      console.error("Workbook export failed",e);
      toast("Excel export failed. Try the TSV button or reopen in a current browser.");
    }finally{
      busy=false;$("export").disabled=!rows.length;$("exportText").textContent="Export Excel";
    }
  }
  function matches(){
    const r=current.r,sheet=report([current])[5];
    show(r.symbol+" · Peptide matches",`<div class="stack">
      <p>${esc(r.tx)} · PXD037531. A distinguishing sequence matches one translation of this gene in GENCODE v47. Evidence rows are records in the source data.</p>
      <div class="row"><input type="search" id="pepQuery" aria-label="Filter peptide sequence" placeholder="Filter sequence">
      <button class="border" id="pepSave">${icon("download")} TSV</button></div>
      <div class="row"><label class="check"><input type="checkbox" id="within"> Distinguishing only</label><span id="pepCount"></span></div>
      <div class="pepTable"><table><thead><tr><th>Peptide sequence</th><th>Translations</th><th>Evidence rows</th><th>Same-gene transcript IDs</th></tr></thead><tbody id="pepRows"></tbody></table></div>
      <button data-help="peptides" class="text">How specific are these matches?</button></div>`,"wide");
    const draw=()=>{
      const token=$("pepQuery").value.toUpperCase().trim();
      const visible=sheet.rows.filter(row=>row[3].includes(token)&&(!$("within").checked||row[4]===1));
      $("pepCount").textContent=visible.length+" of "+sheet.rows.length;
      $("pepSave").disabled=!visible.length;
      $("pepRows").innerHTML=visible.map(row=>`<tr><td><code>${esc(row[3])}</code></td>
        <td>${row[4]===1?pill(1,"alt"):row[4]}</td><td>${row[5]}</td><td>${esc(row[7])}</td></tr>`).join("");
      $("pepSave").onclick=()=>save(r.symbol+"_peptides.tsv",Report.tsv({...sheet,rows:visible}),"text/tab-separated-values");
    };
    $("pepQuery").oninput=draw;$("within").onchange=draw;draw();
  }
  function diagram(){
    const r=current.r,svg=Plot.tracks(data.models[r.symbol],true);
    show(r.symbol+" · Gene model",`<div class="stack"><p>The top track combines exons across the gene. Below it, the candidate is teal, the comparator purple and other transcripts grey. Thick boxes show coding regions. Positions increase from left to right on ${esc(r.chr)} (strand ${esc(r.strand)}).</p>
      ${svg}<div class="row"><button class="text" data-help="structure">About these models</button>
      <button class="border" id="modelSave">${icon("download")} Save SVG</button></div></div>`,"wide");
    $("modelSave").onclick=()=>save(r.symbol+"_model.svg",svg,"image/svg+xml");
  }
  function bind(){
    const actions={weights:scoring,matches,diagram,clear:clearFilters,
      tissues:()=>show(current.r.symbol+" · Tissue comparison",Views.tissues(current.r),"wide"),
      intervals:()=>show(current.r.symbol+" · Interval lengths",Views.intervals(current.r))};
    $("close").onclick=()=>modal.close();
    $("query").oninput=e=>{s.query=e.target.value;refresh();};
    $("filters").onclick=filters;$("clear").onclick=clearFilters;
    $("weights").onclick=scoring;
    $("fig5").onclick=()=>choose("cds",{kind:"ranks",tab:"structure"});
    $("find").onclick=()=>select(s.selected,true);
    $("plotMode").onchange=e=>{s.kind=e.target.value;plot();};
    $("export").onclick=excel;
    $("tsv").onclick=()=>save(filename()+".tsv",Report.tsv(report()[0]),"text/tab-separated-values");
    $("savePlot").onclick=()=>save(filename()+"_"+s.kind+".svg",plot(true),"image/svg+xml");
    $("ranking").onkeydown=e=>{
      const row=e.target.closest("tr[data-id]");
      if(row&&["Enter"," "].includes(e.key)){e.preventDefault();select(row.dataset.id,true);}
    };
    document.addEventListener("click",e=>{
      const target=e.target.closest("button,[data-id]");
      if(!target)return;
      const d=target.dataset;
      if(d.help)return show("Explorer guide",Guide.render(d.help),"wide");
      if("close" in d)return modal.close();
      if(d.example){
        modal.close();
        choose("strict",{selected:data.items.find(r=>r.symbol===d.example).tx,tab:d.view,kind:"usage"});
        document.querySelector(".detail").scrollIntoView({block:"nearest"});return;
      }
      if(d.set)return choose(d.set);
      if(d.action)return actions[d.action]();
      if(d.tab){s.tab=d.tab;detail();return;}
      if(d.id){
        tooltip.hidden=true;select(d.id);
        if(target.tagName==="TR")document.querySelector(".detail").scrollIntoView({block:"nearest"});
        return;
      }
      if(d.page){s.page+=+d.page;table();$("ranking").parentElement.scrollTop=0;return;}
      if(d.remove){delete s.filters[d.remove];refresh();return;}
      if(d.sort){
        s.direction=d.sort===s.sort?-s.direction:(["rank","symbol","tx","type"].includes(d.sort)?1:-1);
        s.sort=d.sort;refresh();
      }
    });
    chart.onpointermove=e=>{
      const id=e.target.dataset.id,a=id&&rows.find(x=>x.r.tx===id);
      if(!a){tooltip.hidden=true;return;}
      const spec=Plot.specs[s.kind],[x,y]=spec.pair(a);
      tooltip.innerHTML=`<b>${esc(a.r.symbol)} · Rank ${a.rank}</b><br>${spec.y} &nbsp; ${spec.fmt(y)}<br>${spec.x} &nbsp; ${spec.fmt(x)}`;
      tooltip.hidden=false;
      tooltip.style.left=Math.max(4,Math.min(innerWidth-tooltip.offsetWidth-8,e.clientX+15))+"px";
      tooltip.style.top=Math.max(4,Math.min(innerHeight-tooltip.offsetHeight-8,e.clientY+14))+"px";
    };
    chart.onpointerleave=()=>tooltip.hidden=true;
    new ResizeObserver(()=>plot()).observe(chart);
  }
  try{
    data=JSON.parse($("data").textContent);
    template=JSON.parse($("template").textContent);
    Tx.validate(data.items);
    data.items.forEach(r=>r.lookup=Tx.index(r));
    document.querySelectorAll("[data-icon]").forEach(el=>el.innerHTML=icon(el.dataset.icon));
    $("sets").innerHTML=Tx.sets.map(([id,name,keep,hint])=>`<button data-set="${id}" title="${esc(hint)}">${name} <b>${data.items.filter(keep).length}</b></button>`).join("");
    $("legend").innerHTML=Plot.groups.map((name,i)=>`<span>${Plot.dot(i)}${name}</span>`).join("");
    window.locateGene=id=>{
      const r=data.items.find(x=>x.id===id);
      if(r){choose("strict",{selected:r.tx,kind:"usage"});select(r.tx);window.scrollTo(0,0)}
    };
    choose("strict");
    bind();
  }catch(e){
    console.error("Explorer failed to initialise",e);
    $("notice").hidden=false;
    $("notice").textContent="The explorer could not verify and load the data. Download a fresh copy and open it in a current browser.";
    document.querySelectorAll("button,input,select").forEach(el=>el.disabled=true);
  }
})();
