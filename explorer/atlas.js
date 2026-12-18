/* Linked study views. All genomic positions in this module are 1-based, inclusive.
 * Feature tuples contain stable ID, annotation name, chr, start, end, strand,
 * release, sperm-list symbol and core membership. Models contain versioned ID,
 * chromosome, strand, exons, CDS and (for HPA only) share/TPM pairs.
 */
const atlas=(()=>{
  const panel=new Map(rows.map(r=>[r.gene_id,r]));
  const byId=new Map(),byChr=new Map(),byName=new Map();
  const teal="#087e73",purple="#7155a7",orange="#c4521b",ink="#15394c",grey="#587485";
  let snapshot,initialising,current,isoId,centre,span,serial=0,expanded=false,drawn=[];
  const label=g=>g[7]||panel.get(g[0])?.symbol||g[1];
  const mid=g=>(g[3]+g[4])/2;
  const fmt=n=>Math.round(n).toLocaleString("en-GB");
  const chr=c=>c==="chrM"?"MT":c.substring(3);
  const tidy=s=>s.replace(/\b\w/g,c=>c.toUpperCase());
  const range=(a,b)=>fmt(a)+"–"+fmt(b);
  const text=(x,y,str,size=14,colour=ink,anchor="start",weight=400)=>
    `<text x="${x}" y="${y}" fill="${colour}" font-size="${size}" text-anchor="${anchor}" font-weight="${weight}">${esc(str)}</text>`;
  const rect=(x,y,w,h,fill,r=0)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${r}" fill="${fill}"/>`;
  const rule=(a,b,c,d,col,w=1)=>`<line x1="${a}" y1="${b}" x2="${c}" y2="${d}" stroke="${col}" stroke-width="${w}"/>`;
  const svg=(w,h,name,body)=>`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" font-family="DM, Arial, sans-serif" aria-label="${esc(name)}"><title>${esc(name)}</title>${body}</svg>`;
  const help=t=>"<title>"+esc(t)+"</title>";
  const clamp=(v,a,b)=>Math.min(b,Math.max(a,v));
  const idBase=s=>s.split(".")[0];
  const saveSVG=(el,name)=>{
    const node=$(el).querySelector("svg").cloneNode(true);
    node.removeAttribute("style");
    const xml=new XMLSerializer().serializeToString(node);
    const a=document.createElement("a");
    a.href=URL.createObjectURL(new Blob([xml],{type:"image/svg+xml;charset=utf-8"}));
    a.download=name+".svg";a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000);
  };
  /** Inflate once on first visit, without any external request. */
  async function load(){
    if(!window.DecompressionStream)throw Error("Please open the downloaded file in a current browser that supports gzip decompression.");
    const bin=atob($("atlasData").textContent.trim());
    const bytes=new Uint8Array(bin.length);
    for(let n=0;n<bin.length;n++)bytes[n]=bin.charCodeAt(n);
    const decoded=new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
    snapshot=await new Response(decoded).json();
    for(const c of Object.keys(snapshot.lengths))byChr.set(c,[]);
    for(const g of snapshot.features){
      byId.set(g[0],g);byChr.get(g[2]).push(g);
      const r=panel.get(g[0]);
      byName.set(g[0],[label(g),g[0],g[1],r?.transcript||"",r?.symbol||""].join(" ").toUpperCase());
    }
    for(const arr of byChr.values())arr.sort((a,b)=>mid(a)-mid(b));
    $("chrom").innerHTML=[...byChr.keys()].map(c=>`<option value="${c}">${c==="chrM"?"MT":"Chr "+chr(c)}</option>`).join("");
    $("tissue").innerHTML=snapshot.tissues.map(([t,n],i)=>t==="testis"?"":`<option value="${i}">${esc(tidy(t))} (n = ${n})</option>`).join("");
    bind();document.body.dataset.loaded="ready";
  }
  /** Searches are scoped to all loci or the 371 selected study transcripts. */
  function search(prefix,tab){
    const input=$(prefix+"Search"),box=$(prefix+"Found");
    function find(){
      const q=input.value.toUpperCase().trim().replace(/^(ENS[GT]\d+)\.\d+$/,"$1");
      box.hidden=false;
      const matches=[];
      for(const [key,val] of byName){
        if((tab==="iso"&&!panel.has(key))||(q&&!val.includes(q)))continue;
        const g=byId.get(key),exact=val.split(" ").includes(q);
        matches.push({g,value:exact?0:val.startsWith(q)?1:2});
        if(!q&&matches.length>=12)break;
      }
      matches.sort((a,b)=>a.value-b.value||label(a.g).localeCompare(label(b.g)));
      box.innerHTML=matches.slice(0,14).map(({g})=>`<button data-id="${g[0]}">${esc(label(g))}<small>${tab==="iso"?panel.get(g[0]).transcript:g[0]+" · "+chr(g[2])}</small></button>`).join("")||"<p>No matching "+(tab==="iso"?"study transcript":"gene")+".</p>";
    }
    input.oninput=find;
    input.onfocus=()=>{input.select();if(input.value)find()};
    input.onkeydown=e=>{
      if(e.key==="Escape")box.hidden=true;
      if(e.key==="Enter"){find();box.querySelector("button")?.click()}
      if(e.key==="ArrowDown"){e.preventDefault();box.querySelector("button")?.focus()}
    };
    box.onclick=e=>{
      const btn=e.target.closest("button");
      if(!btn)return;
      box.hidden=true;input.value="";switchTab(tab,btn.dataset.id);
    };
    box.onkeydown=e=>{
      if(e.key==="Escape"){input.focus();box.hidden=true}
      if(e.key==="ArrowDown"){e.preventDefault();e.target.nextElementSibling?.focus()}
      if(e.key==="ArrowUp"){e.preventDefault();(e.target.previousElementSibling||input).focus()}
    };
    input.parentElement.onfocusout=e=>{if(!input.parentElement.contains(e.relatedTarget))box.hidden=true};
  }
  function links(target,g){
    const key=g[0],isTx=panel.has(key),iso=target==="iLinks";
    const choices=[[iso?"genome":"iso",iso?"Genome":"Isoforms",iso||isTx],
      ["compare","Compare",isTx],["genes","Gene score",!!g[7]],["tx","Transcript score",isTx]];
    $(target).innerHTML=choices.filter(a=>a[2]).map(([id,name],i)=>
      `<button data-open="${id}" class="${i===0?"hot":""}">${name}</button>`).join("");
    $(target).onclick=e=>{
      const dest=e.target.closest("button")?.dataset.open;
      if(dest==="compare")compareGene(key);else if(dest)switchTab(dest,key);
    };
  }
  function focus(g){
    if(!g)return;
    current=g;centre=mid(g);span=Math.max(180000,Math.round((g[4]-g[3]+1)*1.86));
    if(g[2]==="chrM")span=5100;
    $("gState").textContent="";$("gBoard").hidden=false;
    $("gTitle").textContent=label(g);
    $("gDesc").textContent=`${g[0]}  ·  ${g[2]}:${range(g[3],g[4])}  (${g[5]==="-"?"−":"+"})  ·  v${g[6]}`;
    $("chrom").value=g[2];
    $("gSearch").value="";$("gFound").hidden=true;
    links("gLinks",g);ring();region();
  }
  /** GRCh38 chromosome sectors, two independently clickable study tracks. */
  function ring(){
    const tau=2*Math.PI,gap=.020,radius=185;
    const chroms=[...byChr.keys()].filter(c=>c!=="chrM");
    const total=chroms.reduce((n,c)=>n+snapshot.lengths[c],0);
    let theta=.01,body="",markers="",halo="";
    const xy=(r,a)=>[r*Math.sin(a),-r*Math.cos(a)].map(n=>+n.toFixed(2));
    const path=(r,a,b,col,w)=>`<path d="M${xy(r,a)} A${r} ${r} 0 0 1 ${xy(r,b)}" stroke="${col}" stroke-width="${w}" fill="none"/>`;
    const ray=(a,r1,r2,c,w)=>rule(...xy(r1,a),...xy(r2,a),c,w);
    for(const [i,c] of chroms.entries()){
      const len=snapshot.lengths[c],delta=(tau-chroms.length*gap)*len/total,end=theta+delta;
      const ang=pos=>theta+delta*pos/len, isSel=current[2]===c;
      const point=xy(210,theta+delta/2);
      body+=`<g data-chr="${c}">${help("Chromosome "+chr(c)+" · "+fmt(len)+" bp")}`+
        path(radius,theta,end,isSel?orange:(i%2?"#86a7b4":"#4a758a"),17)+
        text(point[0],point[1]+5,chr(c),16,isSel?orange:ink,"middle",700)+
        path(157,theta,end,"#e3f2ef",27)+path(126,theta,end,"#f1edf8",23);
      for(let p=10000000;p<len;p+=10000000)body+=ray(ang(p),p%50000000?190:186,194,"#fff",1);
      body+="</g>";
      for(const g of byChr.get(c)){
        const a=ang(mid(g)),k=g[0],tx=panel.has(k);
        if(g[8]||tx)markers+=`<g data-pick="${g[0]}">${help(label(g)+" · "+c+"  "+range(g[3],g[4]))}`+
          (g[8]?ray(a,145,169,teal,1.65):"")+(tx?ray(a,116,136,purple,1.75):"")+"</g>";
        if(k===current[0])halo=ray(a,100,199,"white",6)+ray(a,100,199,orange,3.4)+
          `<circle cx="${xy(101,a)[0]}" cy="${xy(101,a)[1]}" r="5.5" fill="${orange}" stroke="white" stroke-width="2"/>`;
      }
      theta=end+gap;
    }
    const c=current[2],t=panel.has(current[0]);
    body+=markers+halo+text(0,-40,c==="chrM"?"MITOCHONDRIAL":"CHROMOSOME "+chr(c),13,orange,"middle",700)+
      text(0,-4,label(current),Math.min(33,275/label(current).length),ink,"middle",700)+
      text(0,20,c==="chrM"?fmt(mid(current))+" bp":(mid(current)/1e6).toFixed(2)+" Mb",17,grey,"middle")+
      text(0,52,t&&current[8]?"Both study sets":t?"Transcript panel":current[8]?"Gene core":current[7]?"Sperm evidence":"Local annotation",15,t?purple:teal,"middle",700);
    $("circle").innerHTML=svg(446,446,"Study loci and selected gene "+label(current),'<g transform="translate(223 223)">'+body+'</g>');
  }
  const length=()=>snapshot.lengths[current[2]];
  const left=()=>Math.max(1,Math.round(centre-(span-1)/2));
  const minSpan=()=>current[2]==="chrM"?100:1000;
  function move(amount,anchor=.5){
    const next=clamp(Math.round(span*amount),minSpan(),length());
    centre+=(anchor-.5)*(span-next);span=next;region();
  }
  function browse(c,fraction=.5){
    const arr=byChr.get(c),pos=fraction*snapshot.lengths[c];
    const g=arr.reduce((a,b)=>Math.abs(mid(a)-pos)<Math.abs(mid(b)-pos)?a:b);
    focus(g);span=length();region();
  }
  /** Allocate non-overlapping text lanes, retaining every interval in exports. */
  function region(){
    const c=current[2],len=length(),arr=byChr.get(c),W=730,x0=12,x1=W-12;
    span=clamp(Math.round(span),minSpan(),len);
    centre=clamp(centre,1+(span-1)/2,len-(span-1)/2);
    const a=left(),b=a+span-1,scale=(x1-x0)/span;
    const X=x=>clamp(x0+(x-a)*scale,x0,x1);
    drawn=arr.filter(g=>g[3]<=b&&g[4]>=a&&(g[6]===49||g===current||c==="chrM"));
    const index=arr.indexOf(current);
    const band=x=>12+706*x/len;
    $("gPrev").disabled=index===0;$("gNext").disabled=index===arr.length-1;
    $("range").textContent=range(a,b)+" bp";
    $("zoom").value=100*Math.log(len/span)/Math.log(len/minSpan());
    $("zoomOut").disabled=span>=len;$("zoomIn").disabled=span<=minSpan();
    $("span").textContent=span>=1e6?+(span/1e6).toFixed(2)+" Mb":span>=1e3?+(span/1000).toFixed(2)+" kb":span+" bp";
    let strip=rect(12,5,706,12,"#e2edf0",6);
    for(const g of arr)if(g[8]||panel.has(g[0]))strip+=rect(band(mid(g))-1,5,2,12,g[8]?teal:purple);
    const windowX=band(a),windowW=Math.max(6,band(b)-windowX);
    strip+=`<rect x="${Math.min(windowX,718-windowW)}" y="2" width="${windowW}" height="18" rx="3" fill="#eb9a6736" stroke="${orange}" stroke-width="2"/>`;
    $("chrBand").innerHTML=svg(W,23,c+" overview, window outlined in orange",strip+rule(band(mid(current)),0,band(mid(current)),22,orange,3));
    let out="",h=254;
    const bins=70,packed=drawn.length>36;
    for(let i=0;i<=4;i++){
      const pos=a+i*(span-1)/4,x=X(pos);
      out+=text(x,17,fmt(pos),14,grey,i===0?"start":i===4?"end":"middle",700)+rule(x,25,x,h-6,"#e0e9ed");
    }
    out+=rule(x0,28,x1,28,"#becfd5",1.5);
    if(packed){
      const counts=Array(bins).fill(0),step=(x1-x0)/bins;
      for(const g of drawn)if(mid(g)>=a&&mid(g)<=b)counts[Math.min(bins-1,Math.floor((mid(g)-a)/span*bins))]++;
      const top=Math.max(1,...counts);
      out+=text(18,54,"Gene midpoints per "+fmt(span/bins)+" bp",15,ink,"start",700);
      counts.forEach((n,i)=>{
        const dy=n*155/top;
        out+=`<g data-bin="${i}">${help(n+" gene midpoints")}${rect(x0+i*step,231-dy,step-1,dy,"#6392a3",1)}</g>`;
      });
      if(mid(current)>=a&&mid(current)<=b)out+=rule(X(mid(current)),28,X(mid(current)),235,orange,3);
    }else{
      const lanes=[],marks=[];
      for(const g of [...drawn].sort((p,q)=>p[3]-q[3])){
        const u=X(g[3]),v=Math.max(u+4,X(g[4]+1)),isSel=g===current;
        const short=label(g).replace(/^ENSG0+/,"ENSG…"),width=short.length*9+8;
        const tx=clamp((u+v)/2,x0+width/2,x1-width/2);
        const l=Math.min(u,tx-width/2),r=Math.max(v,tx+width/2);
        let lane=lanes.findIndex(z=>z+6<l);if(lane<0)lane=lanes.length;
        lanes[lane]=r;marks.push({g,u,v,tx,short,lane,isSel});
      }
      const dy=clamp(199/Math.max(1,lanes.length),36,52);
      h=Math.max(254,lanes.length*dy+54);
      const extra=(h-45-lanes.length*dy)/2;
      for(const {g,u,v,tx,short,lane,isSel} of marks){
        const y=41+lane*dy+extra+21;
        const colour=isSel?orange:g[8]?teal:panel.has(g[0])?purple:"#63879b";
        const n=Math.min(7,(v-u)*.65),p=g[5]==="+";
        const points=p?[[u,y-4],[v-n,y-4],[v-n,y-8],[v,y],[v-n,y+8],[v-n,y+4],[u,y+4]]:
          [[v,y-4],[u+n,y-4],[u+n,y-8],[u,y],[u+n,y+8],[u+n,y+4],[v,y+4]];
        out+=`<g role="button" tabindex="0" data-pick="${g[0]}" aria-label="${esc(label(g))}">${help(label(g)+" · "+g[0]+" · "+range(g[3],g[4])+" ("+g[5]+") · v"+g[6])}`+
          (isSel?rect(u-4,y-28,v-u+8,40,"#fff0e5",5):"")+
          text(tx,y-10,short,isSel?17:14.5,isSel?orange:ink,"middle",isSel?700:500)+
          `<polygon points="${points.join(" ")}" fill="${colour}"/></g>`;
      }
    }
    $("neighbours").innerHTML=svg(W,h,c+" · "+range(a,b)+" bp",out);
    $("gHint").textContent=drawn.length+" features in view. "+(packed?"Select a bar to zoom in and reveal gene names.":"Select a gene to centre it. Drag to pan or scroll here to zoom.")+
      (!drawn.includes(current)?" The selected gene is outside this window. Use Centre to return.":"");
    $("saveRegion").disabled=!drawn.length;
  }

  /** Keep exon boundaries aligned using a common scale for the visible models. */
  function axis(models,lo,hi){
    const sorted=models.flatMap(m=>m[3]).map(([a,b])=>[a,b+1]).sort((a,b)=>a[0]-b[0]);
    const blocks=[];
    for(const [a,b] of sorted){
      const last=blocks.at(-1);
      if(last&&a<=last[1])last[1]=Math.max(last[1],b);else blocks.push([a,b]);
    }
    const start=blocks[0][0],end=blocks.at(-1)[1];
    const short=$("compress").checked;
    let cursor=start,d=0;
    const spans=[];
    for(const [u,v] of blocks){
      for(const [a,b,isGap] of [[cursor,u,true],[u,v,false]]){
        if(b<=a)continue;
        const width=short?(isGap?Math.min(b-a,175):b-a):(b-a);
        spans.push({a,b,w:width,d});d+=width;
      }
      cursor=v;
    }
    const project=x=>{
      const e=spans.find(s=>x<=s.b)||spans.at(-1);
      return lo+(hi-lo)*(e.d+(x-e.a)*e.w/(e.b-e.a))/d;
    };
    return {project,start,end:end-1};
  }
  const testis=()=>snapshot.tissues.findIndex(([t])=>t==="testis");
  function openIso(id){
    const r=panel.get(id);
    if(!r){
      $("iBoard").hidden=true;$("iMore").hidden=true;$("iState").textContent=
        (byId.has(id)?label(byId.get(id))+" is outside the 371-transcript panel. ":"")+
        "Search for a study transcript above or choose an example such as CAPZB.";
      $("iMeta").textContent="";
      for(const k of ["saveUsage","saveExon","saveIso"])$(k).disabled=true;
      isoId=null;return;
    }
    isoId=id;expanded=false;
    $("iSearch").value="";$("iFound").hidden=true;
    $("model").value=r.hpa_matched?"hpa":"study";
    $("model").options[0].disabled=!r.hpa_matched;
    const other=snapshot.tissues.findIndex(([t])=>t===(r.hpa_top_other||"").split("|")[0]);
    $("tissue").value=String(other<0?0:other);
    $("iState").textContent="";$("iBoard").hidden=false;$("iMore").hidden=false;
    for(const k of ["saveExon","saveIso"])$(k).disabled=false;
    $("saveUsage").disabled=!r.hpa_matched;
    $("iTitle").textContent=r.symbol;
    $("iDesc").textContent=r.transcript+"  ·  GTEx testis "+pct(r.gtex_share)+"  ·  highest elsewhere "+pct(r.gtex_other_share);
    links("iLinks",byId.get(id));isoforms();
  }
  /** Display v43 HPA measurements separately from the v47 study comparison. */
  function isoforms(){
    const r=panel.get(isoId);
    if(!r)return;
    const [study,hpa]=snapshot.panels[isoId],usage=$("model").value==="hpa"&&r.hpa_matched;
    const j=+$("tissue").value,i=testis(),tr=snapshot.tissues[j],selected=idBase(r.transcript);
    const isChosen=m=>idBase(m[0])===selected;
    const models=usage?[...hpa].sort((a,b)=>
      Number(isChosen(b))-Number(isChosen(a))||b[5][2*i]-a[5][2*i]||a[0].localeCompare(b[0])):study;
    const showAll=expanded||models.length<=4,count=showAll?models.length:4;
    const vis=models.slice(0,count),W=1100,dy=75,height=54+dy*vis.length;
    const L=222,R=usage?698:905,ax=axis(vis,L,R),x=ax.project;
    const reverse=r.strand==="-";
    const compressed=$("compress").checked;
    const scale=compressed?"Long introns shortened":"Genomic scale";
    const label5=reverse?"3′":"5′",label3=reverse?"5′":"3′";
    const chrom=r.chromosome+"   "+range(ax.start,ax.end);
    let out=rect(0,0,W,54,"#edf3f6")+text(20,24,"Transcript",17,ink,"start",700)+text(20,43,usage?"RNA share and TPM":"Structure",14,grey)+
      text(L,32,label5,17,grey,"start",700)+text(R,32,label3,17,grey,"end",700)+
      text((L+R)/2,22,chrom,15,ink,"middle",700)+text((L+R)/2,42,scale,13,grey,"middle");
    if(usage){
      out+=text(728,23,"Testis",16,teal,"start",700)+text(728,42,"n = "+snapshot.tissues[i][1],14,grey);
      const title=tidy(tr[0]);
      out+=text(917,23,title,Math.min(16,269/title.length),purple,"start",700)+text(917,42,"n = "+tr[1],14,grey);
    }else out+=text(932,33,"Coding bases",16,ink,"start",700);
    const fraction=(m,t,x0,y,colour)=>{
      const share=m[5][2*t],tpm=m[5][2*t+1];
      const per=share>0&&share<.0005?"<0.1%":pct(share);
      return `<g>${help("Median RNA share "+num(share*100)+"% · "+num(tpm)+" TPM")}`+
        rect(x0,y-12,96,11,"#dfe8ee",2)+rect(x0,y-12,96*share,11,colour,2)+
        text(x0+158,y-1,per,16.5,colour,"end",700)+text(x0,y+20,num(tpm)+" TPM",14,grey)+"</g>";
    };
    vis.forEach((m,index)=>{
      const top=54+dy*index,y=top+dy/2,colour=isChosen(m)?teal:"#496c84";
      const first=x(m[3][0][0]),last=x(m[3].at(-1)[1]+1);
      const cds=m[4].reduce((n,[a,b])=>n+b-a+1,0);
      const ref=study[1]&&idBase(study[1][0])===idBase(m[0]);
      const title=isChosen(m)?"Selected transcript":ref?(m[0]===study[1][0]?"Study comparator":"Comparator by ID"):m[3].length+(m[3].length===1?" exon":" exons");
      out+=`<g data-enst="${m[0]}">`+rect(0,top,W,dy,isChosen(m)?"#e5f6f2":"#fff")+
        rule(0,top,W,top,"#dbe7eb")+(isChosen(m)?rect(0,top,5,dy,teal):"")+
        text(20,y-3,m[0],16,ink,"start",700)+text(20,y+18,title,14,isChosen(m)?teal:grey)+
        rule(first,y,last,y,colour,1.6);
      for(let k=1;k<m[3].length;k++){
        const a=x(m[3][k-1][1]+1),b=x(m[3][k][0]);
        if(b-a<11)continue;
        const p=(a+b)/2,s=reverse?-1:1;
        out+=`<path d="M${p-s*2} ${y-3.5} l${4*s} 3.5 l${-4*s} 3.5" stroke="${colour}" stroke-width="1.5" fill="none"/>`;
      }
      for(const k of [3,4])for(const [a,b] of m[k]){
        const dh=k===3?10:26;
        out+="<g>"+help((k===3?"Exon ":"CDS ")+range(a,b)+" · "+fmt(b-a+1)+" bp")+
          rect(x(a),y-dh/2,Math.max(2,x(b+1)-x(a)),dh,colour,1)+"</g>";
      }
      out+=usage?fraction(m,i,728,y,teal)+fraction(m,j,917,y,purple):text(932,y+5,fmt(cds)+" bp",17,colour,"start",700);
      out+="</g>";
    });
    $("models").innerHTML=svg(W,height,r.symbol+" · "+(usage?"HPA median gene shares and TPM, GENCODE v43":"GENCODE v47 study transcripts"),out);
    $("expand").hidden=!usage||models.length<=4;
    $("expand").textContent=expanded?"Show first four":"Show all "+models.length+" transcripts";
    $("withTissue").hidden=!usage;
    $("iNote").hidden=true;
    let note="";
    if(!r.hpa_matched)note="No HPA match for this gene and transcript. Only the study annotation is shown.";
    else if(!r.identical_exons)note="The v43 and v47 exon boundaries differ for this transcript ID. Check both annotations before interpreting the HPA share.";
    if(!usage&&study.length===1)note+=(note?" ":"")+(r.symbol==="ERICH6B"?"The reference was the selected transcript itself.":"No distinct comparator was assessed for this gene.");
    if(note){$("iNote").textContent=note;$("iNote").hidden=false}
    $("iMeta").textContent=usage?`Median share of gene RNA and abundance · ${vis.length} of ${models.length} transcripts shown`:"GENCODE v47 · coding sequence excludes the stop codon";
    const gt=`In GTEx, ${esc(r.transcript)} contributed ${pct(r.gtex_share)} of ${esc(r.symbol)} RNA in testis. Its median abundance there was ${num(r.gtex_transcript_tpm)} TPM.`;
    let message="";
    if(usage){
      const top=vis[0][5];
      message=` In the HPA tissue series, its share was <b class="signal">${pct(top[i*2])} in testis</b> and <b>${pct(top[j*2])} in ${esc(tr[0])}</b>.`;
      if(r.hpa_top_other.split("|").includes(tr[0]))message+=" This was the highest median share outside testis.";
      if(r.hpa_rank>1)message+=" Another transcript accounted for a larger share in testis.";
      if(tr[1]===1)message+=" Only one sample was available for this tissue.";
    }
    const extra=r.symbol==="CAPZB"?"<p>The selected transcript uses an alternative first exon at the right of the diagram. Its predicted protein matches all 301 amino acids of actin capping protein β3 (NP_001269091.1), described in human sperm by <a target='_blank' rel='noopener' href='https://doi.org/10.1093/humrep/dew353'>Soda et al. (2017)</a>.</p>":"";
    $("iMore").innerHTML="<h3>Reading the "+esc(r.symbol)+" diagram</h3><p>"+gt+message+"</p>"+extra;
  }
  function writeExons(){
    const h=$("model").value==="hpa",id=isoId;
    const items=snapshot.panels[id][h?1:0].flatMap(m=>[3,4].flatMap(k=>m[k].map(([a,b])=>({
      gene_id:id,transcript:m[0],release:h?43:47,chromosome:m[1],strand:m[2],feature:k===3?"exon":"CDS",start_1based:a,end_inclusive:b
    }))));
    download(panel.get(id).symbol+"_v"+(h?43:47)+"_models.tsv",items);
  }
  function writeUsage(){
    const id=isoId;
    const items=snapshot.panels[id][1].flatMap(m=>snapshot.tissues.map(([t,n],i)=>({
      gene_id:id,transcript_v43:m[0],tissue:t,n_samples:n,median_gene_share:m[5][i*2],median_transcript_tpm:m[5][i*2+1]
    })));
    download(panel.get(id).symbol+"_HPA_isoforms.tsv",items);
  }
  function bind(){
    search("g","genome");search("i","iso");
    $("chrom").onchange=e=>browse(e.target.value);
    $("fit").onclick=()=>{span=length();region()};
    $("home").onclick=()=>focus(current);
    $("zoomOut").onclick=()=>move(2);
    $("zoomIn").onclick=()=>move(.5);
    $("zoom").oninput=e=>move(length()*(minSpan()/length())**(+e.target.value/100)/span);
    for(const [id,d] of [["gPrev",-1],["gNext",1]])$(id).onclick=()=>{
      const list=byChr.get(current[2]);focus(list[list.indexOf(current)+d]);
    };
    const frac=(e,el)=>{
      const rec=el.querySelector("svg").getBoundingClientRect();
      return clamp(((e.clientX-rec.left)/rec.width*730-12)/706,0,1);
    };
    $("chrBand").onclick=e=>{
      const at=frac(e,$("chrBand"))*length();
      if(span===length())span=Math.min(420000,length()/4);
      centre=at;region();
    };
    $("circle").onclick=e=>{
      const p=e.target.closest("[data-pick]"),c=e.target.closest("[data-chr]");
      if(p)focus(byId.get(p.dataset.pick));else if(c)browse(c.dataset.chr);
    };
    $("circle").addEventListener("wheel",e=>{
      if(e.ctrlKey||e.metaKey||!e.deltaY)return;
      e.preventDefault();move(e.deltaY>0?1.32:1/1.32);
    },{passive:false});
    const area=$("neighbours");
    let drag=null,moved=false;
    area.onpointerdown=e=>{
      if(e.button!==0||e.pointerType==="touch")return;
      drag=[e.clientX,centre,area.querySelector("svg").getBoundingClientRect().width];
      moved=false;
    };
    area.onpointermove=e=>{
      if(!drag)return;
      if(!moved&&Math.abs(e.clientX-drag[0])>4){moved=true;area.setPointerCapture(e.pointerId)}
      if(moved){centre=drag[1]-(e.clientX-drag[0])/drag[2]*span*730/706;region()}
    };
    window.addEventListener("pointerup",()=>{drag=null;setTimeout(()=>{moved=false},50)});
    area.onpointercancel=()=>{drag=null;moved=false};
    area.onclick=e=>{
      if(moved)return;
      const node=e.target.closest("[data-pick]");
      if(node){focus(byId.get(node.dataset.pick));return}
      const fracHere=frac(e,area);
      centre=left()+fracHere*(span-1);
      if(drawn.length>36)span=Math.max(minSpan(),Math.round(span/6));
      region();
    };
    area.onkeydown=e=>{
      if(["Enter"," "].includes(e.key)&&e.target.dataset.pick){
        e.preventDefault();focus(byId.get(e.target.dataset.pick));
      }
    };
    area.addEventListener("wheel",e=>{
      if(e.ctrlKey||e.metaKey||!e.deltaY)return;
      e.preventDefault();move(e.deltaY>0?1.32:1/1.32,frac(e,area));
    },{passive:false});
    $("saveCircle").onclick=()=>saveSVG("circle",label(current)+"_genome");
    $("saveWindow").onclick=()=>saveSVG("neighbours",current[2]+"_"+left()+"_"+(left()+span-1));
    $("saveRegion").onclick=()=>download(current[2]+"_"+left()+"_genes.tsv",drawn.map(g=>({
      gene_id:g[0],symbol:label(g),chromosome:g[2],start_1based:g[3],end_inclusive:g[4],strand:g[5],
      gencode_release:g[6],gene_core:!!g[8],study_transcript:panel.get(g[0])?.transcript||"",
      region_start:left(),region_end:left()+span-1,selected:g===current
    })));
    $("model").onchange=$("tissue").onchange=$("compress").onchange=isoforms;
    $("expand").onclick=()=>{expanded=!expanded;isoforms()};
    $("saveUsage").onclick=writeUsage;$("saveExon").onclick=writeExons;
    $("saveIso").onclick=()=>saveSVG("models",panel.get(isoId).symbol+"_"+($("model").value==="hpa"?"HPA_"+snapshot.tissues[+$("tissue").value][0].replaceAll(" ","_"):"v47"));
  }
  async function open(tab,id){
    const seq=++serial;
    try{
      await(initialising??=load());
      if(serial!==seq)return;
      const chosen=id||active||rows.find(r=>r.symbol==="CAPZB").gene_id;
      if(tab==="genome"){
        if(!byId.has(chosen))throw Error("No matching genome position for this identifier.");
        if(current?.[0]!==chosen)focus(byId.get(chosen));
      }else if(!panel.has(chosen)){
        openIso(rows.find(r=>r.symbol==="CAPZB").gene_id);
        $("iState").textContent=(byId.has(chosen)?label(byId.get(chosen)):"Your selection")+" is outside the 371-transcript panel. Showing CAPZB as an example. Choose another study transcript using the search above.";
      }else if(isoId!==chosen||$("iState").textContent)openIso(chosen);
      $(tab).scrollTop=0;
    }catch(error){
      $((tab==="genome"?"g":"i")+"State").textContent=error.message;
      console.error(error);
    }
  }
  return {open,id:tab=>tab==="genome"?current?.[0]:isoId};
})();

