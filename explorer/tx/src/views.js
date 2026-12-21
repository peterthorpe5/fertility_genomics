"use strict";
const Views=(()=>{
  const iconPaths={
    search:"M20 20l-5-5 M17 10.5a6.5 6.5 0 1 1-13 0 6.5 6.5 0 1 1 13 0",
    help:"M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0 M9.2 9a2.8 2.8 0 1 1 4.3 2.5Q12 12.5 12 14 M12 17h.1",
    info:"M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0 M12 11v6 M12 7h.05",
    undo:"M3 5v6h6 M3 11a9 9 0 1 1 2 7",
    download:"M12 3v12 M7 10l5 5 5-5 M4 15v4q0 2 2 2h12q2 0 2-2v-4",
    filter:"M3 4h18l-7 8v6l-4 2v-8z",
    sliders:"M3 6h4m4 0h10M3 12h11m4 0h3M3 18h6m4 0h8M11 6a2 2 0 1 1-4 0 2 2 0 1 1 4 0 M18 12a2 2 0 1 1-4 0 2 2 0 1 1 4 0 M13 18a2 2 0 1 1-4 0 2 2 0 1 1 4 0",
    down:"M6 9l6 6 6-6",left:"M15 5l-7 7 7 7",right:"M9 5l7 7-7 7",close:"M5 5l14 14M19 5L5 19",
    focus:"M20 12a8 8 0 1 1-16 0 8 8 0 1 1 16 0 M12 1v5m0 12v5M1 12h5m12 0h5 M14 12a2 2 0 1 1-4 0 2 2 0 1 1 4 0",
    layers:"M2 7l10-5 10 5-10 5z M2 12l10 5 10-5 M2 17l10 5 10-5",grid:"M3 3h7v7H3z M14 3h7v7h-7z M3 14h7v7H3z M14 14h7v7h-7z",
    sort:"M8 20V4M4 8l4-4 4 4m4-4v16m-4-4 4 4 4-4",
    arrow:"M12 20V4 M6 10l6-6 6 6",
    expand:"M4 10V4h6m4 0h6v6M4 14v6h6m4 0h6v-6"
  };
  const icon=(name,size=16)=>`<svg aria-hidden="true" width="${size}" height="${size}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.85" stroke-linecap="round" stroke-linejoin="round"><path d="${iconPaths[name]}"/></svg>`;

  const {esc,num,pct,numInt}=Plot;
  const pretty=n=>Number(n.toFixed(5)).toString();
  const yn=x=>x==null?"Unassessed":x?"Yes":"No";
  const pill=(s,k="")=>`<span class="pill ${k}">${esc(s)}</span>`;
  const hint=key=>`<button class="hint" data-help="${key}" aria-label="Explain this section">${icon("help")}</button>`;
  const kv=(k,v,kind="")=>`<div class="keyrow ${kind}"><span>${esc(k)}</span><b>${esc(v)}</b></div>`;
  const button=(k,v)=>`<button class="text" data-action="${k}">${esc(v)} ${icon("expand",14)}</button>`;
  const support=r=>r.rna?(r.protein?"RNA + protein":"RNA only"):(r.protein?"Protein only":"Neither");
  const strip=(fraction,col)=>`<span class="strip"><i style="--pct:${Math.min(100,100*fraction)}%;--bar:${col}"></i></span>`;
  const heading=(title,key)=>`<div class="flex rowTitle"><h3>${esc(title)}</h3>${hint(key)}</div>`;
  const title=(a,total)=>`<div class="row"><div class="flex"><h2 title="${esc(a.r.name||a.r.symbol)}">${esc(a.r.symbol)}</h2>
    <span class="badge" title="Rank in the full set before filtering">Rank ${a.rank}${total?" / "+total:""}</span></div>
    <button class="scoretext" data-tab="points" title="How the score was calculated">Score <strong>${a.score.toFixed(2)}</strong>${icon("right",13)}</button></div>
    <p class="minor" title="${esc(a.r.name)}">${esc(a.r.tx)} &nbsp;·&nbsp; ${esc(a.r.label||a.r.chr)} &nbsp;·&nbsp; ${esc(a.r.name||a.r.id)}</p>`;

  function expression(r){
    const other=r.otherUse===0?"All other medians were zero":r.usage.find(([k])=>k!=="Testis")[0];
    const boxes=[["Testis",r.use,"Median share of gene RNA"],["Highest other tissue",r.otherUse,other]];
    return `<div class="profileWrap"><div class="row">${heading("Share of the gene’s RNA","usage")}${button("tissues","Compare tissues")}</div>
      <div class="pair">${boxes.map(([name,v,sub],i)=>`<div class="metricbox"><span>${name}</span><strong>${pct(v)}</strong>
      ${strip(v,i?"#758ec1":"#04897d")}<small title="${esc(sub)}">${esc(sub)}</small></div>`).join("")}</div>
      <div class="kv">${kv("Transcript abundance in testis",num(r.tpm)+" TPM")}
      ${kv("Highest abundance elsewhere",num(r.other)+" TPM")}
      ${kv("Testis samples at or above 1 TPM",pct(r.detect))}</div>
      <div class="row"><div class="pillrow">${pill("Usage rank "+r.usageRank)}${pill("TPM rank "+r.tpmRank,"grey")}</div>
      <button class="text" data-tab="evidence">Sperm evidence ${icon("right",13)}</button></div></div>`;
  }
  function tissues(r){
    const section=(arr,testis,fmt,label)=>{
      const values=[["Testis",testis],...arr.filter(p=>p[0]!=="Testis")];
      const max=Math.max(...values.map(p=>p[1]));
      return `<div><h3>${label}</h3><div class="barlist" style="margin-top:16px">${values.map(([k,v],i)=>
        `<div><div class="row ${i?"":"strong"}"><span>${esc(k)}</span><b>${fmt(v)}</b></div>${strip(v/max,i?"#788ebf":"#008578")}</div>`).join("")}</div></div>`;
    };
    return `<div class="stack"><p>${esc(r.tx)} · GTEx v11 tissue medians. Each panel shows its five leading tissues, with testis always shown first. The two lists can differ.</p>
      <div class="pair wrapSmall">${section(r.usage,r.use,pct,"Within-gene usage") + section(r.tissues,r.tpm,num,"Transcript abundance (TPM)")}</div>
      <div class="note">Bars are scaled to the highest value in each panel. A tissue omitted from the list may still express this transcript. The table reports rounded summaries.</div>
      <button data-help="usage" class="text">How are abundance and usage different?</button></div>`;
  }
  const reasons={mane_select:"MANE Select",non_candidate_longest_cds:"Longest alternative CDS"};
  function structure(r,geometry){
    const c=r.comparison;
    const how=heading("Coding sequence (CDS)","structure");
    if(!c)return how+"<p>Only the 198 review candidates had a structural comparison. This transcript falls outside that set.</p>";
    if(!c.distinct)return how+`<div class="note warn">The comparator was the selected transcript itself (${esc(r.tx)}). ERICH6B therefore has no distinct comparison. It is excluded from both the changed and identical CDS counts.</div>`;
    const max=Math.max(c.candidate_cds,c.reference_cds);
    const bar=(key,label,colour)=>`<div><div class="row"><span>${label}</span><b>${numInt(c[key+"_cds"])} bp</b></div>
      <div class="cdsBar"><span style="width:${100*c.shared_cds/max}%;background:#b4c5d2"></span><span style="width:${100*c[key+"_specific_cds"]/max}%;background:${colour}"></span></div></div>`;
    const text=Tx.changed(r)?`They share ${numInt(c.shared_cds)} coding bases. ${numInt(c.candidate_specific_cds)} occur only in the candidate and ${numInt(c.reference_specific_cds)} only in the comparator.`:
      "Both transcripts use the same coding bases. They differ elsewhere in their exons.";
    return `<div class="stack"><div class="row">${how}${button("intervals","All lengths")}</div>
      <div><div class="pillrow">${pill(Tx.type(r))}</div><p style="margin-top:6px">Compared with ${esc(c.tx)} (${esc(reasons[c.reason])}). ${text}</p></div>
      ${geometry?`<div>${Plot.tracks(geometry)}${button("diagram","Full gene model and SVG")}</div>`:
       `<div class="kv">${bar("candidate","Candidate","#008a7c")+bar("reference","Comparator","#7660af")}</div><p>Grey shows shared bases. Bars compare lengths only.</p>`}</div>`;
  }
  function intervals(r){
    const c=r.comparison;
    const labels=[["candidate_cds","Candidate CDS"],["reference_cds","Comparator CDS"],["shared_cds","Shared CDS"],
      ["candidate_specific_cds","CDS only in candidate"],["reference_specific_cds","CDS only in comparator"],
      ["candidate_exon","Candidate exons"],["reference_exon","Comparator exons"],["candidate_specific_exon","Exons only in candidate"],["reference_specific_exon","Exons only in comparator"]];
    return `<div class="stack"><p>${esc(r.tx)} compared with ${esc(c.tx)}. Values count genomic bases in the annotated intervals.</p>
      <div class="kv">${labels.map(([k,v])=>kv(v,c[k]==null?"—":numInt(c[k])+" bp")).join("")}</div>
      <button class="text" data-help="structure">How to read these lengths</button></div>`;
  }

  function peptides(r){
    const how=heading("Peptides in PXD037531","peptides");
    if(!r.peptides)return how+"<p>Peptide matching covered only the 198 review candidates. This transcript was not assessed.</p>";
    if(!r.peptides.length)return how+"<p>No reported peptide matched this predicted translation under the study’s rules. Protein detection for the parent gene can still come from another sequence.</p>";
    return `<div class="stack"><div class="row">${how}${button("matches","All "+r.peptides.length+" matches")}</div>
      <p>${r.unique?`<b>${r.unique} of ${r.peptides.length}</b> matched only this candidate among the annotated translations of ${esc(r.symbol)} in GENCODE v47.`:
      "Every matching sequence also occurs in at least one other translation of this gene."}</p>
      ${r.symbol==="PRDX4"?'<div class="note warn">All five distinguishing peptides also occur in a longer human prediction. They cannot resolve the full protein length.</div>':""}
      <div>${r.peptides.slice(0,Math.max(4,r.unique)).map(([s,n])=>`<div class="seq ${n===1?"unique":""}"><code>${esc(s)}</code>${n===1?pill("1 translation in gene","alt"):pill("Shared by "+n,"grey")}</div>`).join("")}</div>
      <p>Sequence matches alone cannot confirm which full-length protein is present.</p></div>`;
  }
  function evidence(r){
    const flags=[["surface","Cell surface"],["secreted","Secreted"],["membrane","Membrane"],["tm","Transmembrane feature"]];
    const tags=[["small","Small molecule"],["antibody","Antibody"],["degradation","Targeted degradation"],["hpo","HPO"],["clinvar","ClinVar"],["literature","Selected literature"]];
    return `<div>${heading("Evidence for the parent gene","evidence")}<p>${esc(r.id)}${r.uniprot?" · "+esc(r.uniprot):""}. These data do not distinguish transcripts.</p>
      <div class="kv">${kv("Sperm RNA · GSE40181",yn(r.rna)+(r.spermTpm==null?"":" · "+num(r.spermTpm)+" TPM"))}
      ${kv("Sperm protein · PXD037531",yn(r.protein))}${kv("In the study review set",yn(r.review),"strong")}
      <div class="eyebrow">UniProt</div>${flags.map(([k,name])=>kv(name,yn(r.assessed?r[k]:null))).join("")}
      <div class="eyebrow">Open Targets</div>${tags.slice(0,3).map(([k,name])=>kv(name,yn(r.ot?r[k]:null))).join("")}
      <div class="eyebrow">Reproductive evidence</div>${tags.slice(3).map(([k,name])=>kv(name,yn(r[k]))).join("")}</div></div>`;
  }
  function breakdown(a,w){
    const {parts:p}=a;
    const term=(key,v,label=Tx.labels[key])=>`<div class="keyrow"><span class="wh-label">${esc(label)}${WeightHelp.button(key,label)}</span><b>${esc(v)}</b></div>`;
    return `<div><div class="row">${heading("Score breakdown","score")}${button("weights","Adjust weights")}</div>
      <div class="kv">${term("mult",pretty(p.part),"Transcript subtotal × "+w.mult)}${kv("Gene evidence",pretty(p.gene))}
      ${kv("Total points",pretty(a.score),"total")}${kv("Study rank → current rank",a.old+" → "+a.rank)}
      <div class="eyebrow">Transcript before multiplier</div>${term("fixed",65,"Strict criteria")}
      ${Tx.txKeys.map(k=>term(k,pretty(Tx.round(p.transcript[k],5)))).join("")}${kv("Subtotal",pretty(p.raw),"strong")}
      <div class="eyebrow">Gene evidence</div>${Tx.geneKeys.map(k=>term(k,pretty(p.evidence[k]))).join("")}</div></div>`;
  }
  return {icon,esc,num,pct,pretty,yn,pill,hint,kv,button,support,title,expression,tissues,structure,intervals,peptides,evidence,breakdown};
})();
if(typeof module!=="undefined")module.exports=Views;
