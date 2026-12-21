"use strict";
(()=>{
  const $=id=>document.getElementById(id);
  const escape=Plots.clean;
  document.body.classList.toggle("integrated",window!==parent);
  const fmt=n=>n.toLocaleString("en-GB");
  const points=n=>n.toLocaleString("en-GB",{maximumFractionDigits:6});
  const iconPaths={
    search:"M20 20l-5-5 M17 10.5a6.5 6.5 0 1 1-13 0 6.5 6.5 0 1 1 13 0",
    help:"M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0 M9.2 9a2.8 2.8 0 1 1 4.3 2.5Q12 12.5 12 14 M12 17h.1",
    info:"M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0 M12 11v6 M12 7h.05",
    undo:"M3 5v6h6 M3 11a9 9 0 1 1 2 7",
    download:"M12 3v12 M7 10l5 5 5-5 M4 15v4q0 2 2 2h12q2 0 2-2v-4",
    filter:"M3 4h18l-7 8v6l-4 2v-8z",
    weights:"M3 6h4m4 0h10M3 12h11m4 0h3M3 18h6m4 0h8M11 6a2 2 0 1 1-4 0 2 2 0 1 1 4 0 M18 12a2 2 0 1 1-4 0 2 2 0 1 1 4 0 M13 18a2 2 0 1 1-4 0 2 2 0 1 1 4 0",
    down:"M6 9l6 6 6-6",left:"M15 5l-7 7 7 7",right:"M9 5l7 7-7 7",close:"M5 5l14 14M19 5L5 19",
    locate:"M20 12a8 8 0 1 1-16 0 8 8 0 1 1 16 0 M12 1v5m0 12v5M1 12h5m12 0h5 M14 12a2 2 0 1 1-4 0 2 2 0 1 1 4 0",
    grid:"M3 3h7v7H3z M14 3h7v7h-7z M3 14h7v7H3z M14 14h7v7h-7z",
    sort:"M8 20V4M4 8l4-4 4 4m4-4v16m-4-4 4 4 4-4",
    arrow:"M12 20V4 M6 10l6-6 6 6",
    expand:"M4 10V4h6m4 0h6v6M4 14v6h6m4 0h6v-6"
  };
  const icon=(name,size=16)=>`<svg aria-hidden="true" width="${size}" height="${size}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.85" stroke-linecap="round" stroke-linejoin="round"><path d="${iconPaths[name]}"/></svg>`;
  for(const node of document.querySelectorAll("[data-icon]")) node.innerHTML=icon(node.dataset.icon);
  const data=JSON.parse($("data").textContent);
  const templates=JSON.parse($("spreadsheet").textContent);
  const profiles=data.profiles;
  const records={genes:Model.hydrate(data.genes),transcripts:Model.hydrate(data.transcripts)};
  const pageSize=20;
  let mode="genes",s,rows=[],ranked=[],pool=[],selected,hover,toastTimer,exportBusy=false;
  const tx=()=>mode==="transcripts";
  const setup=(key,cohort,id,plot)=>({weights:Model.defaults(key),useLocation:true,cohort,
    selected:id,plot,filters:{},query:"",sort:"rank",direction:1,page:0,tab:"expression",
    log:false,usage:false,expanded:new Set()});
  const state={
    genes:setup("genes","core","ENSG00000219435","tissue"),
    transcripts:setup("transcripts","review","ENSG00000186298","usage")
  };
  const active=()=>Model.applied(s.weights,s.useLocation);
  const weightHelp=WeightHelp.install({read:()=>{
    const weights=active(),record=selected?.row;
    return {mode,controls:Model.controls(mode),weights,location:s.useLocation,record,
      points:record?Model.contributions(record,mode,weights):{}};
  }});
  $("localisationTip").innerHTML=WeightHelp.button("location","Use localisation");
  const changed=()=>Model.controls(mode).some(([k,,original])=>active()[k]!==original);
  const cohortLabel=()=>Model.sets[mode].find(c=>c[0]===s.cohort)[1];
  const info=message=>{
    $("toast").textContent=message;
    $("toast").hidden=false;
    clearTimeout(toastTimer);
    toastTimer=setTimeout(()=>$("toast").hidden=true,4100);
  };
  function modal(title,content,wide=false) {
    $("dialog").classList.toggle("wide",wide);
    $("modalHeading").textContent=title;
    $("modalContent").innerHTML=content;
    if(!$("dialog").open) $("dialog").showModal();
    $("modalContent").scrollTop=0;
  }
  function close() {$("dialog").close();}
  $("close").onclick=close;
  $("dialog").addEventListener("click",event=>{
    if (event.target!==$("dialog")) return;
    const r=$("dialog").getBoundingClientRect();
    if(event.clientX<r.left||event.clientX>r.right||event.clientY<r.top||event.clientY>r.bottom) close();
  });

  function guide() {
    modal("Using the target explorer",`
      <h3>Choose the population</h3>
      <p>Genes opens on the 770 core candidates. Each has RNA and protein evidence in sperm, with the highest median tissue expression in the testis. To explore less restrictive criteria, choose All sperm genes to see all 8,171.</p>
      <p>Strict candidates have a tissue specificity score (τ) of at least 0.99 and a testis log₂ expression ratio of at least 5. Tractable candidates have at least one positive Open Targets flag. Both groups come from the core set.</p>
      <p>Transcripts opens on all 371 testis-preferred transcripts. The review set contains 198. Choose Sperm evidence to see all 207 supported genes, including the nine without a qualifying tractability or localisation flag. All strict transcripts includes the full set of 371.</p>
      <p>To remove the influence of localisation on both selection and scoring in the transcript view, choose <b>Sperm evidence</b> and switch off <b>Use localisation</b>.</p>
      <h3>Change the ranking</h3>
      <p>Rank 1 has the highest score. Clicking a column heading changes the display order. The first row can therefore be the lowest-scoring candidate. Use <b>Show top hit</b> to restore rank order and select the leader. With filters, <b>Show best match</b> selects the best remaining rank.</p>
      <p><b>Compare scores</b> puts any two matching candidates side by side. Bars show the points earned from each feature. A slider can change every score by the same amount without changing a single rank.</p>
      <p><b>Tissue weights only</b> gives τ and testis preference 10 points each and sets the other weights to zero. For the clearest comparison start with Core candidates. In the broader sets a high τ can reflect expression in a different tissue. Use <b>Set cut-offs</b> to require the highest expression in testis, a minimum fold difference or a limit on expression elsewhere. Reset restores weights and rank order. Clear filters removes cut-offs and searches.</p>
      <p><b>Tissue scores</b> plots each gene’s potential to earn the two tissue scores. A dashed line marks combinations earning the same tissue points as the selected gene. Slide the weights to change the line. Each point represents a gene, and points can coincide at the scoring cap.</p>
      <p>Select the <b>?</b> beside a weight or a row in <b>Score breakdown</b>. The box explains the term, shows the original and current weights and gives the points for the selected candidate. Click elsewhere or press Escape to close it.</p>
      <p>Neither screen requires a transmembrane (TM) feature. Switch off Use localisation to remove the points for cell surface, secretion and membrane evidence. The protein class and Open Targets weights still apply. For transcripts, the joint protein and modality bonus has its own control.</p>
      <p>To use TM as the only localisation term, keep localisation on, set the first three sliders to zero and raise the extra TM points. This optional bonus adds the value shown for each explicitly annotated gene. Both study scores set the bonus to zero.</p>
      <p>The selected set stays fixed. Rank gain compares each candidate with its position under the original weights in that same set. A positive number indicates a move towards rank 1. Reset restores the study weights.</p>
      <h3>Explore expression</h3>
      <p>Select a point or table row to inspect a gene. Where a transcript was selected, use Compare transcript usage to see the independent data. Hover for values. Open the tissue list to see all 68 gene medians. The transcript view shows the available leading tissues, with abundance and usage separately.</p>
      <p>Search within a set by symbol, name or identifier. Paste several symbols separated by spaces or commas to see matches for any term. Use the heatmap to compare the first ten results in the current order.</p>
      <h3>Keep your results</h3>
      <p>Export Excel saves every matching row, the active settings, component scores and expression data. The download beside the plot saves a PNG. All calculations run in this browser. Reopening the file restores the study settings.</p>
      <button id="more" class="link">Data and scoring ${icon("right",13)}</button>`);
    $("more").onclick=methods;
  }
  function methods() {
    modal("Data and scoring",`
      <h3>Gene ranking</h3>
      <p>The default score awards one point each for sperm RNA and protein, four for small molecules, two for antibodies and two for degradation. Location and protein class each supply a separate term multiplied by 3/8.</p>
      <p>The first supported location counts in this order — cell surface (5), secreted (4), then membrane (2). This order still applies when you set a weight to zero. A channel, transporter or receptor gains 3 class points and an enzyme gains 2. The fixed scale stays the same when weights change. Tied scores are ordered by gene symbol.</p>
      <p>The optional tissue terms use τ on a scale of 0 to 1 and the gene’s log₂ testis-to-highest-other ratio divided by 5, bounded between 0 and 1. Both weights start at zero. The stored log₂ ratio adds 10⁻⁸ TPM to each median to handle zero values. The fold filter uses the unadjusted medians. A positive testis value passes any minimum fold cut-off if all other medians are zero.</p>
      <p>The testis-enriched RNA set requires sperm RNA, highest expression in testis, τ of at least 0.95 and median testis expression of at least 5 TPM. The additional candidates meet the strict, tractable and testis-enriched RNA criteria and fall outside the reproductive reference.</p>
      <h3>Transcript ranking</h3>
      <p>The default score adds the study’s transcript priority score to gene evidence points. RNA, protein and reproductive evidence contribute 3, 4 and 3. Small molecules, antibodies and degradation contribute 4, 3 and 3. Cell surface, secretion and membrane evidence contribute 3, 2 and 2 independently. Protein detection together with any Open Targets modality adds 5.</p>
      <p>The transcript multiplier changes the contribution from the original expression, usage and GENCODE annotation score. Ties use that original transcript score, then Ensembl gene and transcript IDs. Protein evidence here applies to the parent gene. Distinguishing peptide counts refer to other translations of the same gene in GENCODE v47.</p>
      <h3>What the annotations mean</h3>
      <p>TM denotes an explicit UniProt transmembrane feature. The broader membrane flag also includes membrane keywords and localisation annotations. A missing flag can reflect limited annotation. An unassessed field has no matching observation.</p>
      <p>The extra TM slider starts at zero in both studies. Raising it awards full points independently of the broader location terms, so the same protein could benefit twice. Turn off localisation to remove all four terms. A TM feature alone cannot establish that a protein is accessible on the surface of a sperm cell.</p>
      <h3>Public sources</h3>
      <p>Gene release 2.0.0 and public transcript tables T1 and T3 (25 November 2026). GTEx v11 supplies tissue medians. The gene profiles cover 68 tissues. The transcript summaries use within-gene RNA fractions and transcript TPM from the separate transcript analysis.</p>
      <p>Sperm RNA comes from one processed library, GSM987942 in GSE40181, with a detection threshold above 0.1 TPM. Protein calls come from PXD037531. A negative detection flag means the study did not record support under its criteria.</p>
      <p>Tractability comes from Open Targets. The gene reference draws on HPO, ClinVar and selected literature. Transcript reproductive evidence uses the study’s separate HPO, pathogenic ClinVar and literature rule. The scores for the two datasets use different scales.</p>`);
  }
  $("guide").onclick=guide;
  $("methods").onclick=$("sourceInfo").onclick=methods;

  function sliders() {
    $("sliders").innerHTML=Model.groups[mode].map((group,index)=>{
      const open=s.expanded.size?s.expanded.has(group.label):index<2 && innerWidth>845;
      return `<details ${open?"open":""} data-label="${group.label}" class="${group.location?"location":""}">
        <summary>${group.label}${icon("down",15)}</summary>
        ${group.hint?`<p class="section-hint">${group.hint}</p>`:""}
        ${group.controls.map(([key,label,base,max,step=.5])=>`<div class="slider" id="box-${key}">
          <div class="slider-top"><div class="wh-label"><label for="w-${key}">${label}</label>${WeightHelp.button(key,label)}</div>
          <input type="number" id="num-${key}" min="0" max="${max}" step="${step}" aria-label="${label} weight" title="Study weight ${base}"></div>
          <input type="range" id="w-${key}" min="0" max="${max}" step="${step}" aria-label="${label}"></div>`).join("")}
      </details>`;
    }).join("");
    for(const [key,,,max,step=.5] of Model.controls(mode)) {
      const slider=$("w-"+key),number=$("num-"+key);
      const set=value=>{
        const bounded=Math.max(0,Math.min(max,value));
        s.weights[key]=Number((Math.round(bounded/step)*step).toFixed(2));
        syncControls();
        updateScores();
      };
      slider.oninput=()=>set(slider.valueAsNumber);
      number.onchange=()=>set(Number.isFinite(number.valueAsNumber)?number.valueAsNumber:s.weights[key]);
      number.onkeydown=e=>{if(e.key==="Enter") number.blur();};
    }
    syncControls();
  }
  function syncControls() {
    $("useLocation").checked=s.useLocation;
    $("locationHelp").textContent=s.useLocation?
      "A transmembrane feature is optional. Switch off to remove all location points.":
      "All location points are off. The candidate set stays the same.";
    document.querySelector("details.location").classList.toggle("off",!s.useLocation);
    const effective=active();
    for(const [key,,base,max] of Model.controls(mode)) {
      const slider=$("w-"+key),num=$("num-"+key);
      const off=Model.locationKeys.includes(key)&&!s.useLocation;
      slider.value=num.value=effective[key];
      slider.disabled=num.disabled=off;
      slider.style.setProperty("--pct",effective[key]/max*100+"%");
      $("box-"+key).classList.toggle("changed",base!==effective[key]&&!off);
    }
  }
  window.studySelection=()=>selected?.row.id;
  $("adjust").onclick=()=>{
    const section=$("sidebar");
    section.querySelector("details").open=true;
    section.scrollIntoView({block:"start",behavior:"instant"});
    section.focus({preventScroll:true});
    section.querySelector("input[type=range]:not(:disabled)")?.focus({preventScroll:true});
  };
  $("reset").onclick=()=>{
    s.weights=Model.defaults(mode);
    s.useLocation=true;
    s.sort="rank";s.direction=1;
    syncControls();updateScores();
    info("Study weights restored.");
  };
  $("tissueOnly").onclick=()=>{
    if(tx()) return;
    s.weights=Model.tissueWeights();
    s.useLocation=false;
    s.sort="rank";s.direction=1;
    s.plot="specificity";$("plotMode").value=s.plot;
    for(const el of $("sliders").querySelectorAll("details"))
      el.open=el.dataset.label==="Tissue expression";
    syncControls();updateScores();
    info("Only τ and testis preference earn points. Your filters still apply.");
  };
  $("tissueFilters").onclick=()=>openFilters();
  $("useLocation").onchange=()=>{
    s.useLocation=$("useLocation").checked;
    syncControls();updateScores();
  };

  const yesNo=[["yes","Yes"],["no","No"]];
  function filterSpecs() {
    const classes=[...new Set(records[mode].map(r=>r.class).filter(Boolean))].sort();
    return [
      ...(!tx()?[
        ["dominant","Highest expression in testis",yesNo],
        ["fold","Minimum testis fold difference",null],
        ["tau","Minimum specificity (τ)",null,1],
        ["outside","Maximum TPM outside testis",null]
      ]:[]),
      ["tm","Transmembrane feature",[["yes","Annotated"],["no","No annotation"],...(tx()?[["unknown","Unassessed"]]:[])]],
      ["protein","Sperm protein detected",yesNo],
      ["kind","Protein class",classes.map(k=>[k,Model.titles[k]])],
      ["reference",tx()?"Reproductive evidence":"In reproductive reference",yesNo],
      ["assay","Sperm RNA (TPM)",[["0.1","> 0.1"],["0.5","> 0.5"],["1","> 1"],["5","> 5"]]],
      ["testis","Minimum testis TPM",null],
      ...(tx()?[["usage","Minimum testis usage (%)",null,100]]:[])
    ];
  }
  const options=(list,value)=>list.map(([key,name])=>`<option value="${escape(key)}" ${key===value?"selected":""}>${escape(name)}</option>`).join("");
  function openFilters() {
    const specs=filterSpecs();
    const fields=specs.map(([key,label,choices,max])=>{
      const value=s.filters[key]||"";
      const field=choices?`<select name="${key}">${options([["","Any"],...choices],value)}</select>`:
        `<input name="${key}" type="number" min="${key==="fold"?1:0}" ${max?`max="${max}"`:""} step="any" value="${escape(value)}" placeholder="Any">`;
      return `<label>${label}${field}</label>`;
    });
    modal("Filter candidates",`<p>Filters narrow the visible results and the Excel export. Ranks refer to the entire selected set.</p>
      ${tx()?"":`<p>Fold difference compares testis with the highest of 67 other medians. A minimum of 2 requires at least twice as much RNA in testis. Use the maximum TPM to limit expression elsewhere.</p>
       <button type="button" class="link" id="applyStrict">Fill in the strict tissue cut-offs (τ ≥ 0.99 and ≥32×)</button>`}
      <form id="filtersForm"><div class="inputs">${fields.join("")}</div>
      <div class="dialogEnd"><button type="button" id="clearModal" class="link">Clear filters</button><button class="primary" type="submit">Apply filters</button></div></form>`);
    if(!tx()) $("applyStrict").onclick=()=>{
      const fields=$("filtersForm").elements;
      fields.namedItem("tau").value="0.99";
      fields.namedItem("fold").value="32";
      fields.namedItem("dominant").value="yes";
    };
    $("clearModal").onclick=()=>{for(const el of $("filtersForm").elements)if(el.name)el.value="";};
    $("filtersForm").onsubmit=e=>{
      e.preventDefault();
      s.filters=Object.fromEntries([...new FormData(e.currentTarget)].filter(([,v])=>v!==""));
      close();refresh(true);
    };
  }
  $("filters").onclick=openFilters;
  $("activeFilters").onclick=e=>{
    const chip=e.target.closest("[data-remove]");
    if(!chip) return;
    delete s.filters[chip.dataset.remove];refresh(true);
  };
  $("query").oninput=()=>{s.query=$("query").value;refresh(true);};
  $("clear").onclick=()=>{s.query="";s.filters={};$("query").value="";refresh(true);};
  $("cohort").onchange=()=>{s.cohort=$("cohort").value;startSet();};
  $("heat").onclick=()=>modal("Tissue expression",Plots.heatmap(rows,profiles),true);

  function startSet() {
    pool=Model.cohort(records[mode],mode,s.cohort);
    updateScores();
  }
  function updateScores() {
    ranked=Model.rank(pool,mode,active());
    refresh(true);
  }
  const columns=()=>[
    ["rank","Rank"],["symbol","Gene",true],["score","Score"],["change","Rank gain"],
    ["testis","Testis TPM"],...(tx()?[["usage","Usage"]]:[]),
    ["sperm","Sperm TPM"],["protein","Protein"],["tm","TM feature"],["class","Class",true]
  ];
  function sortRows() {
    if(s.sort==="rank"&&s.direction===1) return;
    const get=item=>s.sort in item?item[s.sort]:item.row[s.sort];
    rows.sort((a,b)=>{
      const x=get(a),y=get(b);
      if(x===null||y===null) return Number(x===null)-Number(y===null)||a.rank-b.rank;
      return s.direction*Model.textOrder(x,y)||a.rank-b.rank;
    });
  }
  function refresh(first=false) {
    rows=Model.filter(ranked,s.filters,s.query);
    sortRows();
    if(first) s.page=0;
    selected=rows.find(item=>item.row.id===s.selected)||rows[0];
    if(selected) s.selected=selected.row.id;
    const count=Object.keys(s.filters).length;
    $("activeFilters").hidden=!count;
    $("activeFilters").innerHTML=filterSpecs().filter(([k])=>Object.hasOwn(s.filters,k))
      .map(([k,label,choices])=>{
        const value=choices?choices.find(([code])=>code===s.filters[k])[1]:s.filters[k];
        return `<button data-remove="${k}" title="Remove this cut-off">${escape(label)} · ${escape(value)} &nbsp; ✕</button>`;
      }).join("");
    $("filterCount").textContent=count?`Filters (${count})`:"Filters";
    $("filters").classList.toggle("active",!!count);
    $("clear").hidden=!(count||s.query);
    $("export").disabled=exportBusy||!rows.length;
    $("heat").hidden=tx();
    $("heat").disabled=$("savePlot").disabled=!rows.length;
    $("total").textContent=rows.length===ranked.length?fmt(rows.length):fmt(rows.length)+" of "+fmt(ranked.length);
    const moved=ranked.filter(a=>a.rank!==a.baseline).length;
    const changedScores=ranked.filter(a=>a.score!==a.row.original_score).length;
    const top=Math.min(20,pool.length);
    const retained=ranked.slice(0,top).filter(a=>a.baseline<=top).length;
    $("tissueTools").hidden=tx();
    if(!tx()) {
      const isolated=Object.entries(Model.tissueWeights()).every(([k,v])=>active()[k]===v);
      $("tissueOnly").classList.toggle("active",isolated);
      $("tissueOnly").setAttribute("aria-pressed",String(isolated));
      const both=pool.every(({row})=>row.rna&&row.protein);
      $("box-rna").parentNode.querySelector(".section-hint").textContent=both?
        "Every candidate here has both signals. These two weights add the same points to every score and cannot change the ranking.":
        "Each positive assay adds its weight. Only differences between candidates can change their order.";
    }
    $("adjust").querySelector(".editFlag").hidden=!changed();
    $("sidebar").classList.toggle("changedWeights",changed());
    $("wtExplain").textContent=changed()?
      "Your weights · "+fmt(moved)+" of "+fmt(pool.length)+" ranks changed. Rank 1 has the highest score.":
      "Weights change scores. Cut-offs narrow the list. Rank 1 has the highest score.";
    $("rankNote").textContent=changed()?
      `${fmt(changedScores)} scores changed · ${fmt(moved)} of ${fmt(pool.length)} ranks changed · ${retained} of the original top ${top} remain in the top ${top}.`:
      "Study weights · Rank gain compares positions in the full set.";
    renderTable();renderDetail();plot();weightHelp.refresh();
  }

  function changeBadge(n) {
    return n?`<span class="change ${n>0?"up":"down"}">${n>0?"↑":"↓"} ${fmt(Math.abs(n))}</span>`:'<span class="muted">—</span>';
  }
  function openPair({leader,selected}) {
    Ranking.open({rows,leader,selected, name:mode, show:(title,html)=>modal(title,html,true),
      tieRule:tx()?"Ties use transcript score and identifiers.":"Ties are ordered by gene symbol.",
      notes:"Features with the biggest differences come first. Both bars share one scale. A feature is hidden if neither candidate earns points for it.",
      save:({text,filename})=>download(new Blob([text],{type:"text/tab-separated-values;charset=utf-8"}),filename),
      detail:item=>{
        const r=item.row;
        const per=Model.contributions(r,mode,active());
        return {
          profile:tx()?r.transcript:`Testis ${Plots.num(r.testis)} TPM · ${r.other>0?`${Plots.foldText(r.testis/r.other)} vs ${r.other_tissue} (${Plots.num(r.other)} TPM)`:"Zero in every other tissue"} · τ ${Math.min(1,r.tau).toFixed(4)}`,
          points:Object.fromEntries(Model.controls(mode).map(([key,label])=>[label,per[key]]))
        };
      }});
  }
  function renderTable() {
    Ranking.render({rows,sort:s.sort,direction:s.direction,selected,size:pool.length,
      label:columns().find(c=>c[0]===s.sort)[1], compare:openPair, go:leader=>{
        Object.assign(s,{sort:"rank",direction:1,selected:leader.row.id,tab:"expression"});
        refresh(true);$("geneHead").scrollIntoView({block:"nearest"});
      }});
    const headers=columns();
    const start=s.page*pageSize;
    const shown=rows.slice(start,start+pageSize);
    const high=ranked[0]?.score||1;
    const table=$("rankTable");
    table.tHead.innerHTML="<tr>"+headers.map(([key,title,left])=>{
      const order=s.sort!==key?"none":s.direction===1?"ascending":"descending";
      const arrow=order==="none"?"":s.direction===1?"↑":"↓";
      const tip={tm:"Explicit UniProt transmembrane annotation",protein:"Public sperm protein detection at gene level",
        change:"Positive values mean a move towards rank 1",sperm:"Gene-level sperm RNA from GSM987942",
        usage:"Median testis share of the gene’s RNA",rank:"Full selected cohort before filtering"};
      return `<th class="${left?"left":""}" aria-sort="${order}"><button title="${tip[key]||"Sort by "+title}" data-sort="${key}">${title} ${arrow}</button></th>`;
    }).join("")+"</tr>";
    table.tBodies[0].innerHTML=shown.map(a=>{
      const r=a.row;
      const cells=[fmt(a.rank),escape(r.symbol),`<div class="score-cell"><span class="spark"><i style="width:${a.score/high*100}%"></i></span>${points(a.score)}</div>`,
        changeBadge(a.change),Plots.num(r.testis),...(tx()?[Plots.showPct(r.usage)]:[]),
        Plots.num(r.sperm),r.protein?"Yes":'<span class="none">No</span>',
        r.tm===null?'<span class="none">Unassessed</span>':r.tm?'<span class="tag tm">Yes</span>':'<span class="none">No</span>',
        Model.titles[r.class]];
      return `<tr data-id="${escape(r.id)}" class="${r.id===s.selected?"chosen":""}" tabindex="0" aria-label="Open ${escape(r.symbol)} at rank ${a.rank}">
        ${cells.map((content,i)=>`<td class="${headers[i][2]?"left":""} ${i===1?"symbol":""}">${content}</td>`).join("")}</tr>`;
    }).join("")||`<tr><td class="empty" colspan="${headers.length}">No candidates match. Clear the filters or choose a broader set.</td></tr>`;
    const last=Math.ceil(rows.length/pageSize);
    $("pagination").innerHTML=rows.length?`<span>${fmt(start+1)}–${fmt(start+shown.length)} of ${fmt(rows.length)}</span>
      <div><button id="prev" class="icon" aria-label="Previous page" ${s.page===0?"disabled":""}>${icon("left")}</button>
      ${s.page+1} / ${last}<button id="next" class="icon" aria-label="Next page" ${s.page+1>=last?"disabled":""}>${icon("right")}</button></div>`:"";
    if(rows.length) {
      $("prev").onclick=()=>page(-1);
      $("next").onclick=()=>page(1);
    }
  }
  function page(delta) {
    s.page+=delta;renderTable();
    $("rankTable").scrollIntoView({block:"nearest"});
    if($("rankTable").getBoundingClientRect().top<0) $("rankTable").scrollIntoView({block:"start"});
  }
  function selectRow(id,reveal=false) {
    const index=rows.findIndex(a=>a.row.id===id);
    if(index<0)return;
    s.selected=id;selected=rows[index];
    if(reveal) s.page=Math.floor(index/pageSize);
    renderDetail();renderTable();plot();
  }
  $("rankTable").onclick=e=>{
    const heading=e.target.closest("[data-sort]");
    if(heading) {
      const key=heading.dataset.sort;
      s.direction=s.sort===key?-s.direction:["rank","class","symbol"].includes(key)?1:-1;
      s.sort=key;refresh(true);return;
    }
    const tr=e.target.closest("tr[data-id]");
    if(tr) {
      selectRow(tr.dataset.id);
      if($("geneHead").getBoundingClientRect().top<0) $("geneHead").parentElement.scrollIntoView({block:"start"});
    }
  };
  $("rankTable").onkeydown=e=>{
    const tr=e.target.closest("tr[data-id]");
    if(tr&&(e.key==="Enter"||e.key===" ")) {e.preventDefault();tr.click();}
  };
  $("locate").onclick=()=>{
    selectRow(s.selected,true);
    document.querySelector("tr.chosen")?.scrollIntoView({block:"center"});
  };
  $("tabs").onclick=e=>{
    const button=e.target.closest("button");
    if(button){s.tab=button.dataset.tab;renderDetail();}
  };
  const kv=(k,v,css="")=>`<div class="kv ${css}"><span>${escape(k)}</span><b>${escape(v)}</b></div>`;
  function renderDetail() {
    $("locate").hidden=$("tabs").hidden=!selected;
    if(!selected) {
      $("geneHead").innerHTML="<h2>Candidate details</h2>";
      $("profile").innerHTML='<p class="empty">Select a candidate to see its expression and score.</p>';
      return;
    }
    const r=selected.row;
    $("locateName").textContent="Find "+r.symbol;
    const sub=tx()?r.transcript+(r.name?" · "+r.name:""):r.name||r.id;
    $("geneHead").innerHTML=`<div class="detail-head">
      <div class="head-identity"><h2 title="${escape(r.symbol)}">${escape(r.symbol)}</h2><span class="tag rankTag" title="Rank in the full set, before filters">Rank ${fmt(selected.rank)} / ${fmt(pool.length)}</span></div>
      <div class="summary-num">Score <strong>${points(selected.score)}</strong></div></div>
      <p class="subname" title="${escape(sub)}">${escape(sub)}</p>`;
    if(parent!==window){
      const hasPanel=records.transcripts.some(t=>t.id===r.id);
      for(const [to,label] of [["genome","Genome"],...(hasPanel?[["iso","Isoforms"]]:[])]){
        const item=document.createElement("button");item.className="mapbtn";item.textContent=label;
        item.onclick=()=>parent.switchTab(to,r.id);$("geneHead").append(item);
      }
    }
    if(parent!==window&&records.transcripts.some(t=>t.id===r.id)){
      const link=document.createElement("button");link.className="link";
      link.textContent="Compare evidence ↗";
      link.onclick=()=>parent.compareGene(r.id);$("geneHead").append(link);
    }
    for(const el of $("tabs").children) el.setAttribute("aria-pressed",String(el.dataset.tab===s.tab));
    if(s.tab==="expression") {
      expression(r);return;
    }
    if(s.tab==="points") {
      const per=Model.contributions(r,mode,active());
      const content=Model.controls(mode).map(([key,label])=>
        `<div class="kv ${per[key]?"positive":""}"><span class="wh-label">${escape(label)}${WeightHelp.button(key,label)}</span><b>${points(per[key])}</b></div>`).join("");
      $("profile").innerHTML=`<div class="kv-list">${kv("Original rank → current rank",selected.baseline+" → "+selected.rank)}
        ${content}${kv("Total",points(selected.score),"total")}</div>`;
      return;
    }
    const bool=v=>v===null?"Unassessed":v?"Yes":"No";
    const loc=v=>tx()&&!r.assessed?"Unassessed":bool(v);
    const ot=[r.small?"Small molecule":"",r.antibody?"Antibody":"",r.degradation?"Degradation":""].filter(Boolean).join(", ");
    const evidence=[["Ensembl gene",r.id],...(tx()?[["Transcript",r.transcript],["Protein",r.translation]]:[]),
      ["UniProt",r.uniprot||"Unavailable"],["TM feature",bool(r.tm)],["Membrane",loc(r.membrane)],
      ["Cell surface",loc(r.surface)],["Secreted",loc(r.secreted)],["Class",Model.titles[r.class]],
      ["Open Targets",ot||(r.ot_record?"No positive flag":"No record")],["Sperm RNA (TPM)",Plots.num(r.sperm)],
      ["Sperm protein",r.protein?"Detected":"No detection recorded"],
      ...(tx()?[["Reproductive evidence",bool(r.evidence)],["CDS comparison",Model.cds[r.cds]],
        ["Peptide matches",r.peptides??"Unassessed"],["Distinguishing within gene",r.unique??"Unassessed"]]:
        [["Reproductive reference",bool(r.reference)],["Specificity (τ)",r.tau.toFixed(4)],
         ["Testis log₂ ratio",r.log2.toFixed(3)],["Strict",bool(r.strict)],["Tractable",bool(r.tractable)]])];
    $("profile").innerHTML='<div class="kv-list">'+evidence.map(([k,v])=>kv(k,v)).join("")+"</div>";
  }

  function expression(r) {
    const usage=tx()&&s.usage;
    const all=Plots.profile(r,profiles,usage);
    const entries=tx()?all:[all.find(v=>v[0]==="Testis"),...all.filter(v=>v[0]!=="Testis").slice(0,5)];
    const menu=tx()?`<select class="compact" id="metric" aria-label="Transcript measurement">${options([["tpm","TPM"],["usage","Usage"]],usage?"usage":"tpm")}</select>`:"";
    const unit=tx()?"Transcript": "Gene";
    $("profile").innerHTML=`<div class="profile-title"><span>GTEx v11 · ${unit} ${usage?"usage":"median TPM"}</span>
      <div class="mini-tools">${menu}<button class="icon" id="bigProfile" title="View tissue values" aria-label="Expand tissue values">${icon("expand",14)}</button></div></div>
      ${tx()?"":`<div class="tissueSummary"><b>τ ${Math.min(1,r.tau).toFixed(3)}</b>
      <span title="Testis TPM divided by the highest other tissue median">${r.other===0?"Zero in every other tissue":`<b>${Plots.foldText(r.testis/r.other)}</b> vs ${escape(r.other_tissue)}`}</span></div>`}
      <div class="bars">${Plots.bars(entries,s.log,usage)}</div>
      <div class="bar-foot">${usage?"<span>Within-gene share</span>":`<label title="Use log₁₀(TPM + 1) for bar lengths. Values remain in TPM."><input id="log" type="checkbox" ${s.log?"checked":""}>Log scale</label>`}
        <button class="link" id="allTissues">${tx()?"Top tissues and testis":"View all 68 tissues"} ${icon("right",13)}</button></div>`;
    if($("log")) $("log").onchange=e=>{s.log=e.target.checked;expression(r);};
    if(tx()) $("metric").onchange=e=>{s.usage=e.target.value==="usage";expression(r);};
    $("bigProfile").onclick=$("allTissues").onclick=()=>{
      const note=tx()?"The transcript study reports the five leading tissues for each measure. Testis is included for comparison.":
        "Median gene expression across all 68 tissue categories in GTEx v11.";
      modal(r.symbol+" — "+(usage?"transcript usage":"tissue expression"),
        `<p>${note}</p><div class="profile-title">${usage?"Within-gene share":"Median TPM"+(s.log?" (log₁₀ scale with offset 1)":" (linear scale)")}</div>
         ${Plots.bars(all,s.log,usage)}`);
    };
  }
  function plotArgs() {
    return {items:rows,kind:s.plot,selected:s.selected,tx:tx(),maximum:pool.length,weights:active()};
  }
  function plot() {
    $("tip").hidden=true;
    $("plotHeading").textContent=s.plot==="ranks"?"Ranking":s.plot==="specificity"?"Tissue scores":"Expression";
    const groups=new Set(rows.map(item=>Plots.mark(item.row)));
    $("legend").innerHTML=["no","yes","unknown"].filter(k=>groups.has(k)).map(k=>
      `<span><i class="dot" style="--colour:${Plots.colours[k]}"></i>${Plots.labels[k]}</span>`).join("");
    hover=Plots.draw({canvas:$("scatter"),...plotArgs()});
    $("plotNote").textContent=hover.desc.note;
    $("plotted").textContent=fmt(hover.points.length)+(hover.points.length!==rows.length?" of "+fmt(rows.length):"")+" plotted";
  }
  $("plotMode").onchange=e=>{s.plot=e.target.value;plot();};
  const hit=e=>Plots.nearest(hover.points,e.offsetX,e.offsetY);
  $("scatter").onpointermove=e=>{
    const p=hit(e);
    $("scatter").style.cursor=p?"pointer":"crosshair";
    const tip=$("tip");
    tip.hidden=!p;
    if(!p)return;
    const d=hover.desc;
    tip.innerHTML=`<b>${escape(p.item.row.symbol)}</b> &nbsp; #${fmt(p.item.rank)}<br>
      ${d.tip?d.tip(p.item):`${d.y} &nbsp; ${d.fmt(p.b)}<br>${d.x} &nbsp; ${d.fmt(p.a)}`}<br>Score &nbsp; ${points(p.item.score)}`;
    tip.style.left=Math.max(0,Math.min(e.offsetX+12,$("canvasBox").clientWidth-tip.offsetWidth-4))+"px";
    tip.style.top=Math.max(0,Math.min(e.offsetY+12,$("canvasBox").clientHeight-tip.offsetHeight-4))+"px";
  };
  $("scatter").onpointerleave=()=>{$("tip").hidden=true;};
  $("scatter").onclick=e=>{const p=hit(e);if(p) selectRow(p.item.row.id,true);};

  function download(blob,name) {
    if(!blob) throw new Error("The browser could not create this download.");
    const url=URL.createObjectURL(blob);
    const a=document.createElement("a");
    a.href=url;a.download=name;
    document.body.append(a);a.click();a.remove();
    setTimeout(()=>URL.revokeObjectURL(url),60000);
  }
  $("savePlot").onclick=()=>{
    const img=document.createElement("canvas");
    Plots.draw({canvas:img,exporting:true,...plotArgs()});
    const name=`sperm_${mode}_${s.cohort}_${s.plot}.png`;
    img.toBlob(blob=>download(blob,name),"image/png");
  };
  function exportState() {
    const fields=filterSpecs().filter(([key])=>s.filters[key]).map(([key,label,choices])=>[
      label,choices?choices.find(c=>c[0]===s.filters[key])[1]:Number(s.filters[key])]);
    const order=columns().find(c=>c[0]===s.sort)[1]+(s.direction===1?" ascending":" descending");
    return {mode,items:[...rows],weights:active(),cohortLabel:cohortLabel(),useLocation:s.useLocation,
       query:s.query,filters:fields,total:pool.length,order};
  }
  $("export").onclick=async()=>{
    if(exportBusy||!rows.length) return;
    const snap=exportState();
    const name=`sperm_${mode}_${s.cohort}_${changed()?"custom":"study"}_${rows.length}.xlsx`;
    const label=$("exportLabel");
    exportBusy=true;$("export").disabled=true;label.textContent="Preparing…";
    try {
      await new Promise(resolve=>setTimeout(resolve,45));
      const blob=await Exporter.make(snap,profiles,templates);
      download(blob,name);
      info(`Excel workbook prepared for ${fmt(snap.items.length)} ${snap.items.length===1?"candidate":"candidates"}.`);
    } catch(error) {
      console.error(error);
      info("Excel export failed. "+error.message);
    } finally {
      exportBusy=false;
      $("export").disabled=!rows.length;label.textContent="Export Excel";
    }
  };

  function switchMode(next) {
    if (s) s.expanded=new Set([...document.querySelectorAll("details[open]")].map(el=>el.dataset.label));
    mode=next;s=state[mode];
    document.querySelector(".intro h1").textContent=tx()?"Testis transcripts":"Sperm genes";
    for(const el of document.querySelectorAll("nav button")) el.setAttribute("aria-pressed",String(el.id===mode));
    $("cohort").innerHTML=options(Model.sets[mode].map(([id,name,keep])=>[id,name+" ("+fmt(records[mode].filter(keep).length)+")"]),s.cohort);
    $("query").placeholder=tx()?"Search gene or transcript ID":"Search gene, name or ID";
    $("query").value=s.query;
    $("plotMode").innerHTML=options(Plots.options(tx()),s.plot);
    sliders();startSet();
  }
  window.locateGene = id => {
    if(!records.genes.some(r=>r.id===id))return;
    Object.assign(state.genes,{cohort:"all",query:"",filters:{},selected:id,tab:"expression",page:0});
    switchMode("genes");selectRow(id,true);window.scrollTo(0,0);
  };
  $("genes").onclick=()=>switchMode("genes");
  $("transcripts").onclick=()=>switchMode("transcripts");
  try {
    switchMode("genes");
    new ResizeObserver(()=>plot()).observe($("canvasBox"));
    document.fonts.ready.then(()=>plot());
  } catch(error) {
    $("notice").textContent="Could not load the study data. "+error.message;
    $("notice").hidden=false;
    console.error(error);
  }
})();
