"use strict";
const Plot=(()=>{
  const esc=value=>String(value??"").replaceAll("&","&amp;").replaceAll("<","&lt;")
    .replaceAll(">","&gt;").replaceAll('"',"&quot;").replaceAll("'","&#39;");
  const num=n=>n==null?"—":n.toLocaleString("en-GB",{maximumSignificantDigits:5});
  const pct=x=>x==null?"—":(100*x).toFixed(1)+"%";
  const colours=["#91a4b7","#00897e","#8060be"];
  const groups=["Outside review","Other review","Distinguishing peptide"];
  const group=r=>r.unique?2:r.review?1:0;
  const dot=(n,svg=false)=>svg?colours[n]:`<i style="--colour:${colours[n]}" class="dot"></i>`;
  const specs={
    usage:{title:"Transcript usage",x:"Highest usage outside testis",y:"Testis usage",
      pair:a=>[a.r.otherUse,a.r.use],fmt:pct,guide:"Dashed line = twice the highest usage outside testis.",help:"usage"},
    tpm:{title:"Abundance",x:"Highest other tissue (TPM)",y:"Testis (TPM)",pair:a=>[a.r.other,a.r.tpm],
      fmt:num,guide:"Axes show log₁₀(TPM + 1). The diagonal marks equal abundance.",help:"usage"},
    contrast:{title:"Tissue preference",x:"Gene abundance contrast (log₂)",y:"Usage contrast (log₂)",
      pair:a=>[a.r.geneContrast,a.r.contrast],fmt:num,guide:"Testis compared with the highest other tissue. Large ratios can reflect near-zero usage elsewhere.",help:"usage"},
    ranks:{title:"Rank changes",x:"Study rank in this set",y:"New rank",pair:a=>[a.old,a.rank],fmt:num,
      guide:"Points above the diagonal moved towards rank 1.",help:"score"}
  };
  const lin=(lo,hi,ticks,fmt=num)=>({at:n=>(n-lo)/(hi-lo),ticks,fmt});
  function axis(kind,max,values,y) {
    if(kind==="ranks")return lin(1,max,[...new Set([1,Math.round(max/4),Math.round(max/2),Math.round(3*max/4),max])]);
    if(kind==="usage")return y?lin(0,1,[0,.25,.5,.75,1],n=>Math.round(n*100)+"%"):
      lin(0,.5,[0,.1,.2,.3,.4,.5],n=>Math.round(n*100)+"%");
    if(kind==="contrast"){
      const low=y?0:Math.min(-1,Math.floor(Math.min(0,...values)));
      const high=y?Math.max(2,Math.ceil(Math.max(0,...values))):1;
      const step=Math.max(1,Math.ceil((high-low)/5));
      const ticks=[];
      for(let v=Math.ceil(low/step)*step;v<=high;v+=step) ticks.push(v);
      return lin(low,high,ticks);
    }
    const limit=Math.max(1,Math.log10(Math.max(...values,0)+1)*1.05);
    return {at:n=>Math.log10(n+1)/limit,ticks:[0,1,10,100,1000,10000,100000].filter(n=>Math.log10(1+n)<=limit),
      fmt:n=>n>=1000?(n/1000)+"k":String(n)};
  }

  /** Draw the exact measurements. No jitter or imputed measurements. */
  function scatter({items,kind,chosen,max,width,height,exported=false,title=""}) {
    const spec=specs[kind];
    const W=Math.max(270,width),H=Math.max(168,height);
    const l=W<390?47:56,top=exported?85:15,w=W-l-17,h=H-top-46;
    const points=items.map(item=>({item,xy:spec.pair(item),g:group(item.r)}));
    const x=axis(kind,max,points.map(p=>p.xy[0]),false);
    const y=axis(kind,max,points.map(p=>p.xy[1]),true);
    const rx=n=>l+x.at(n)*w, ry=n=>top+(kind==="ranks"?y.at(n):1-y.at(n))*h;
    const label=(a,b,s,attrs="")=>`<text x="${a}" y="${b}" ${attrs}>${esc(s)}</text>`;
    const line=(x,y,a,b,attr="")=>`<line x1="${x}" y1="${y}" x2="${a}" y2="${b}" stroke="#dfe8ee" ${attr}/>`;
    const out=[`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" font-family="DM,Arial,sans-serif" font-size="${exported?14:11}" fill="#466075" role="img" aria-label="${esc(spec.title)} for ${points.length} candidates"><rect width="100%" height="100%" fill="#fff"/>`];
    if(exported){
      out.push(label(l,27,spec.title+"   /   "+title+"   ·   n = "+items.length,'font-size="20" font-weight="700" fill="#142e46"'));
      groups.forEach((v,j)=>out.push(`<circle cx="${l+j*205}" cy="51" r="5" fill="${colours[j]}"/>`,label(l+12+j*205,56,v)));
      out.push(label(l,74,spec.guide,'font-size="12"'));
    }
    for (const v of x.ticks) out.push(line(rx(v),top,rx(v),top+h),label(rx(v),top+h+17,x.fmt(v),'text-anchor="middle"'));
    for (const v of y.ticks) out.push(line(l,ry(v),l+w,ry(v)),label(l-7,ry(v)+4,y.fmt(v),'text-anchor="end"'));
    out.push(label(l+w/2,H-5,spec.x,`font-size="${exported?15:12}" text-anchor="middle" fill="#243f59"`),
      label(0,0,spec.y,`font-size="${exported?15:12}" text-anchor="middle" fill="#243f59" transform="translate(12,${top+h/2}) rotate(-90)"`));
    const dash='style="stroke:#7797ac;stroke-dasharray:4 4;stroke-width:1.2"';
    if(kind==="usage")out.push(line(l,top+h,l+w,top,dash));
    if(kind==="ranks")out.push(line(l,top,l+w,top+h,dash));
    if(kind==="contrast")out.push(line(rx(0),top,rx(0),top+h,dash));
    if(kind==="tpm"){
      const factor=y.at(1)/x.at(1);
      out.push(line(l,top+h,l+w*Math.min(1,1/factor),top+h*(1-Math.min(1,factor)),dash));
    }
    const byGroup=[...points].sort((a,b)=>a.g-b.g);
    const active=points.find(p=>p.item.r.tx===chosen);
    for(const p of byGroup){
      const a=rx(p.xy[0]),b=ry(p.xy[1]),r=p.item.r;
      const radius=(p.g===2?5:points.length>250?3.45:4.1)*(exported?1.25:1);
      const key=exported?"":`data-id="${esc(r.tx)}"`;
      out.push(`<circle ${key} cx="${a.toFixed(2)}" cy="${b.toFixed(2)}" r="${radius}" fill="${colours[p.g]}" opacity="${p.g===2?1:.76}" stroke="white" stroke-width=".55"/>`);
    }
    if(active){
      const a=rx(active.xy[0]),b=ry(active.xy[1]),name=active.item.r.symbol;
      const boxW=Math.max(49,name.length*(exported?10:8.3)+15);
      const start=a+11+boxW>W-4?Math.max(2,a-10-boxW):a+10;
      const end=b<top+24?b+4:b-23;
      out.push(`<g pointer-events="none"><circle cx="${a}" cy="${b}" r="7" fill="white" stroke="#142f48" stroke-width="2"/><circle cx="${a}" cy="${b}" r="4.5" fill="${colours[active.g]}"/><rect x="${start}" y="${end}" rx="5" width="${boxW}" height="21" fill="#142f48"/>`,
        label(start+boxW/2,end+14.5,name,'font-weight="700" fill="white" text-anchor="middle"'),"</g>");
    }
    if(!points.length)out.push(label(l+w/2,top+h/2,"No matching transcripts",'text-anchor="middle" font-size="14" font-weight="700"'));
    out.push("</svg>");
    return out.join("");
  }
  function tracks(model,full=false) {
    const records=model.tracks.filter(t=>full||t.label===model.reference_id||/^[PS]: /.test(t.label));
    const W=full?900:540,x=full?180:110,w=W-x-16,step=full?38:32;
    const origin=model.minimum,at=n=>x+w*(n-origin)/(model.maximum-origin);
    const h=records.length*step+26;
    const out=[`<svg class="model" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="${esc(model.gene)} gene model" viewBox="0 0 ${W} ${h}" font-family="DM,Arial,sans-serif" font-size="13" fill="#24445a"><rect width="100%" height="100%" fill="#fff"/>`];
    // Use the same scale for all grey and purple transcripts, including non-coding ones.
    const standardPeak=Math.max(...model.tracks.filter(t=>t.label.startsWith("ENST"))
      .flatMap(t=>t.rectangles.map(b=>b.height)));
    records.forEach((t,i)=>{
      const y=i*step+step/2;
      const candidate=/^[PS]: /.test(t.label),reference=t.label===model.reference_id;
      const colour=candidate?"#007b70":reference?"#6656ab":"#8ea1af";
      const label=full?t.label.replace(/^[PS]: /,""):candidate?"Candidate":"Comparator";
      out.push(`<text x="2" y="${y+4}" fill="${colour}" font-weight="${candidate||reference?700:400}">${esc(label)}</text><line x1="${at(t.start)}" x2="${at(t.end)}" y1="${y}" y2="${y}" stroke="${colour}"/>`);
      const peak=t.label.startsWith("ENST")?standardPeak:Math.max(...t.rectangles.map(b=>b.height));
      for(const block of t.rectangles){
        const height=18*block.height/peak;
        out.push(`<rect x="${at(block.start)}" y="${y-height/2}" width="${Math.max(.85,at(block.end)-at(block.start))}" height="${height}" fill="${colour}"><title>${esc(label)} · ${numInt(block.start)}–${numInt(block.end)} bp</title></rect>`);
      }
    });
    out.push(`<text x="${x}" y="${h-6}" fill="#506779">${esc(model.chromosome)} · ${numInt(origin)}</text><text x="${x+w}" text-anchor="end" y="${h-6}" fill="#506779">${numInt(model.maximum)} bp</text></svg>`);
    return out.join("");
  }
  const numInt=n=>Math.round(n).toLocaleString("en-GB");
  return {esc,num,pct,numInt,colours,groups,group,dot,specs,axis,scatter,tracks};
})();
if(typeof module!=="undefined")module.exports=Plot;
