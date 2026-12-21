"use strict";
const Plots = (()=>{
  const colours = {yes:"#c96532",no:"#078975",unknown:"#95a5b3",selected:"#183d57"};
  const mark = r=>r.tm===null?"unknown":r.tm?"yes":"no";
  const labels = {yes:"TM annotated",no:"No TM annotation",unknown:"Unassessed"};
  const num = n=>n===null?"—":n.toLocaleString("en-GB",{maximumSignificantDigits:5});
  const showPct = n=>(n*100).toFixed(1)+"%";
  const clean = value=>String(value).replaceAll("&","&amp;").replaceAll("<","&lt;")
    .replaceAll(">","&gt;").replaceAll('"',"&quot;").replaceAll("'","&#39;");
  /** Report the raw fold difference without inventing a denominator. */
  const foldText = fold => {
    if(!Number.isFinite(fold)) return "No other signal";
    if(fold===1) return "1.00×";
    if(fold>1 && fold<1.005) return ">1.00×";
    if(fold<1 && fold>.995) return "<1.00×";
    if(fold>0 && fold<.01) return "<0.01×";
    return (fold>=100 ? num(fold) : fold.toFixed(2))+"×";
  };
  /** Endpoints on the unit square for the selected gene's equal-points line. */
  function isoline({tau,contrast,x,y}) {
    if(!(tau>0 || contrast>0)) return [];
    if(!tau) return [[x,0],[x,1]];
    if(!contrast) return [[0,y],[1,y]];
    const total=tau*y+contrast*x;
    const clamp=v=>Math.min(1,Math.max(0,v));
    return [[clamp((total-tau)/contrast),clamp(total/tau)],
            [clamp(total/contrast),clamp((total-contrast)/tau)]];
  }
  const options = tx=>[
    ...(tx?[["usage","Transcript usage"]]:[]),
    ["tissue","Testis vs other"],...(!tx?[["specificity","Tissue scores"]]:[]),["sperm","Testis vs sperm RNA"],["ranks","Rank changes"]
  ];

  function axis(values,kind,maximum) {
    const peak=values.reduce((a,b)=>Math.max(a,b),0);
    if (kind==="ranks") {
      const high=Math.max(2,maximum);
      return {at:x=>(x-1)/(high-1),ticks:[...new Set([1,.25,.5,.75,1].map((v,i)=>i===0?1:Math.max(1,Math.round(v*high))))],
        format:x=>x.toLocaleString("en-GB")};
    }
    if (kind==="specificity") return {at:v=>v,ticks:[0,.2,.4,.6,.8,1],format:v=>v.toFixed(1)};
    if (kind==="fold") return {at:v=>v,ticks:[0,.2,.4,.6,.8,1],
      format:v=>["≤1×","2×","4×","8×","16×","≥32×"][Math.round(v*5)]};
    if (kind==="usage") return {at:x=>x,ticks:[0,.25,.5,.75,1],format:x=>Math.round(x*100)+"%"};
    const limit=Math.max(1,Math.log10(1+peak)*1.04);
    const ticks=[0,1,10,100,1000,10000,100000,1000000].filter(x=>Math.log10(x+1)<=limit);
    return {at:x=>Math.log10(x+1)/limit,ticks,format:x=>x>=1000?(x/1000)+"k":String(x)};
  }

  function describe(kind,tx) {
    if (kind==="ranks") return {x:"Original rank",y:"Current rank",value:a=>[a.baseline,a.rank],
      note:"Above the line = higher priority",fmt:num};
    if (kind==="specificity") return {x:"Testis / highest other tissue",y:"Tissue specificity (τ)",
      value:item=>[Math.max(0, Math.min(1,item.row.log2/5)),Math.max(0,Math.min(1,item.row.tau))],
      note:"Sliders at zero · no tissue points",fmt:num,
      tip:item=>`Specificity τ &nbsp; ${Math.min(1,item.row.tau).toFixed(4)}<br>Testis / highest other &nbsp; ${foldText(item.row.testis/item.row.other)}`};
    if (kind==="usage") return {x:"Highest other usage",y:"Testis usage",value:a=>[a.row.other_usage,a.row.usage],
      note:"Median share of the gene’s RNA",fmt:showPct};
    const other=kind==="tissue";
    return {x:other?"Highest other tissue (TPM)":"Sperm RNA (gene TPM)",y:tx?"Testis transcript (TPM)":"Testis (TPM)",
      value:a=>[other?a.row.other:a.row.sperm,a.row.testis],
      note:"Axes use log₁₀(TPM + 1)",fmt:num};
  }

  /** Draw on a high-resolution canvas, retaining per-point hit coordinates. */
  function draw({canvas,items,kind,selected,tx,maximum,weights={},exporting=false}) {
    const width=exporting?1000:Math.max(250,Math.round(canvas.clientWidth));
    const height=exporting?680:Math.max(140,Math.round(canvas.clientHeight));
    const dpr=exporting?2:Math.max(1,window.devicePixelRatio||1);
    canvas.width=Math.round(width*dpr);
    canvas.height=Math.round(height*dpr);
    const g=canvas.getContext("2d");
    g.scale(dpr,dpr);
    g.fillStyle="#fff";
    g.fillRect(0,0,width,height);
    const large=exporting?1.48:1;
    const pad={l:54*large,r:20*large,t:exporting?91:17,b:45*large};
    const w=width-pad.l-pad.r,h=height-pad.t-pad.b;
    const desc=describe(kind,tx);
    const points=[];
    for (const item of items) {
      const [a,b]=desc.value(item);
      if (Number.isFinite(a)&&Number.isFinite(b)) points.push({item,a,b});
    }
    const x=axis(points.map(p=>p.a),kind==="specificity"?"fold":kind,maximum);
    const y=axis(points.map(p=>p.b),kind,maximum);
    const rank=kind==="ranks";
    const xa=v=>pad.l+w*x.at(v);
    const ya=v=>pad.t+h*(rank?y.at(v):1-y.at(v));
    function line(x1,y1,x2,y2) {
      g.beginPath();g.moveTo(x1,y1);g.lineTo(x2,y2);g.stroke();
    }
    function dot(cx,cy,rad,colour) {
      g.fillStyle=colour;
      g.beginPath();g.arc(cx,cy,rad,0,Math.PI*2);g.fill();
    }
    if(exporting) {
      g.fillStyle="#183d57";
      g.font='bold 24px "DM Sans", Arial';
      g.fillText((tx?"Transcripts":"Genes")+"   /   "+options(tx).find(v=>v[0]===kind)[1]+"   (n = "+points.length+")",pad.l,32);
      g.font='16px "DM Sans", Arial';
      let offset=pad.l;
      for(const key of ["no","yes","unknown"]) {
        if(!points.some(p=>mark(p.item.row)===key)) continue;
        dot(offset+5,60,5,colours[key]);
        g.fillStyle="#405a6c";
        g.fillText(labels[key],offset+19,66);
        offset+=g.measureText(labels[key]).width+53;
      }
      if(kind!=="specificity") g.fillText(desc.note,offset+20,66);
    }
    g.font=`${11*large}px "DM Sans", Arial`;
    g.strokeStyle="#e1e9ed";g.lineWidth=1;
    g.fillStyle="#566e7c";
    g.textAlign="center";
    for(const value of x.ticks) {
      const xx=xa(value);
      line(xx,pad.t,xx,pad.t+h);
      g.fillText(x.format(value),xx,pad.t+h+17*large);
    }
    g.textAlign="right";
    for(const value of y.ticks) {
      const yy=ya(value);
      line(pad.l,yy,pad.l+w,yy);
      g.fillText(y.format(value),pad.l-7*large,yy+3*large);
    }
    g.strokeStyle="#b8c9d2";
    line(pad.l,pad.t,pad.l,pad.t+h);
    line(pad.l,pad.t+h,pad.l+w,pad.t+h);
    g.font=`${12*large}px "DM Sans", Arial`;
    g.fillStyle="#374e5e";g.textAlign="center";
    g.fillText(desc.x,pad.l+w/2,height-5*large);
    g.save();g.translate(13*large,pad.t+h/2);g.rotate(-Math.PI/2);
    g.fillText(desc.y,0,0);g.restore();
    if(kind==="specificity") {
      const chosen=points.find(p=>p.item.row.id===selected);
      if(chosen && (weights.tau||weights.contrast)) {
        const path=isoline({tau:weights.tau,contrast:weights.contrast,x:chosen.a,y:chosen.b});
        const parts=Model.contributions(chosen.item.row,"genes",weights);
        const total=Number((parts.tau+parts.contrast).toFixed(4));
        const equal=Math.abs(path[0][0]-path[1][0])+Math.abs(path[0][1]-path[1][1]);
        desc.note=`${chosen.item.row.symbol} · ${total} / ${weights.tau+weights.contrast} tissue points`;
        if(equal>.055){
          g.setLineDash([5,3]);g.strokeStyle="#674da3";g.lineWidth=1.65*large;
          line(xa(path[0][0]),ya(path[0][1]),xa(path[1][0]),ya(path[1][1]));
          g.setLineDash([]);
          desc.note+=" · dashed line = same points";
        }
      }
      if(exporting) {
        g.fillStyle="#455065";g.font='14px "DM Sans", Arial';g.textAlign="left";
        g.fillText(desc.note,pad.l+374,65,width-pad.l-405);
      }
    } else if(kind!=="sperm"){
      g.setLineDash([4,4]);g.strokeStyle="#9aafbb";
      if(rank) line(pad.l,pad.t,pad.l+w,pad.t+h);
      else {
        const ratio=y.at(1)/x.at(1);
        line(pad.l,pad.t+h,pad.l+w*Math.min(1,1/ratio),pad.t+h*(1-Math.min(1,ratio)));
      }
      g.setLineDash([]);
    }
    const radius=(points.length>2600?2.35:points.length>500?3.25:4.1)*large;
    g.globalAlpha=points.length>2500?.46:.70;
    for(const p of points) {
      p.x=xa(p.a);p.y=ya(p.b);
      dot(p.x,p.y,radius,colours[mark(p.item.row)]);
    }
    g.globalAlpha=1;
    const active=points.find(p=>p.item.row.id===selected);
    if(active) {
      dot(active.x,active.y,7.1*large,colours.selected);
      dot(active.x,active.y,5*large,"#fff");
      dot(active.x,active.y,3.5*large,colours[mark(active.item.row)]);
      g.font=`700 ${11*large}px "DM Sans", Arial`;
      const name=active.item.row.symbol;
      const tagWidth=g.measureText(name).width+14*large;
      const txStart=Math.max(0,Math.min(active.x+8*large,width-tagWidth-3));
      const ty=active.y<pad.t+22*large?active.y+9*large:active.y-25*large;
      g.fillStyle=colours.selected;g.beginPath();
      if(g.roundRect) g.roundRect(txStart,ty,tagWidth,19*large,5);
      else g.rect(txStart,ty,tagWidth,19*large);
      g.fill();
      g.fillStyle="#fff";
      g.fillText(name,txStart+tagWidth/2,ty+13*large);
    }
    if(!points.length) {
      g.fillStyle="#244757";g.font='bold 14px "DM Sans",Arial';
      g.fillText(items.length?"No available measurements":"No matching candidates",pad.l+w/2,pad.t+h/2);
    }
    return {points,desc};
  }

  function nearest(points,x,y) {
    let min=12*12, point=null;
    for(const p of points) {
      const distance=(x-p.x)**2+(y-p.y)**2;
      if(distance<min) {min=distance;point=p;}
    }
    return point;
  }

  function profile(row,profiles,usage=false) {
    if (!row.transcript) {
      const numbers=profiles.values[row.id];
      const rows=profiles.labels.map((label,i)=>[label,numbers[i]]);
      return rows.sort((a,b)=>b[1]-a[1]||Model.textOrder(a[0],b[0]));
    }
    const values=(usage?row.top_usage:row.top_tissues).split(";").map(t=>{
      const split=t.lastIndexOf(":");
      return [t.slice(0,split),Number(t.slice(split+1))];
    });
    // Provide the precise testis value, including when outside the reported top five.
    return [["Testis",usage?row.usage:row.testis],...values.filter(v=>v[0]!=="Testis")];
  }

  function bars(entries,logScale,usage) {
    const transform=v=>logScale && !usage ? Math.log10(v+1) : v;
    const top=usage?1:Math.max(...entries.map(pair=>transform(pair[1])),1e-10);
    return entries.map(([name,value])=>{
      const fraction=100*transform(value)/top;
      const shown=usage?showPct(value):value===0?"0":value<0.01?value.toPrecision(2):value.toLocaleString("en-GB",{maximumFractionDigits:2});
      const tooltip=clean(name+" — "+(usage?showPct(value):num(value)+" TPM"));
      return `<div class="bar ${name==="Testis"?"focus":""}" title="${tooltip}"><span class="tissue">${clean(name)}</span>
        <span class="strip"><i style="width:${fraction}%"></i></span><b>${shown}</b></div>`;
    }).join("");
  }

  function heatmap(items,profiles) {
    const first=items.slice(0,10).map(x=>x.row);
    const labels=profiles.labels.map((label,i)=>({label,i}));
    const cells=labels.map(({label,i})=>({label,values:first.map(r=>profiles.values[r.id][i])}));
    const maximum=Math.max(1,...cells.flatMap(r=>r.values));
    cells.sort((a,b)=>Number(b.label==="Testis")-Number(a.label==="Testis") || Math.max(...b.values)-Math.max(...a.values));
    const body=cells.map(r=>{
      const row=r.values.map((v,i)=>{
        const scaled=Math.log10(1+v)/Math.log10(1+maximum);
        const tone=96-69*scaled;
        const title=clean(first[i].symbol+" — "+r.label+" — "+num(v)+" TPM");
        const display=v===0?"0":v<.01?v.toPrecision(2):v.toLocaleString("en-GB",{maximumFractionDigits:2});
        return `<td title="${title}" style="color:${tone<44?"white":"#103640"};background:hsl(173,48%,${tone}%)">${display}</td>`;
      }).join("");
      return `<tr><td title="${clean(r.label)}">${clean(r.label)}</td>${row}</tr>`;
    }).join("");
    return `<p>Median GTEx v11 expression in TPM for ${first.length===1?"the selected gene":"the first "+first.length+" genes in the table"}. Colour shows log₁₀(TPM + 1) on a shared scale. Hover over a value for details.</p>
      <div class="heat-wrap"><table class="heat-grid"><thead><tr><th>Tissue</th>${first.map(r=>"<th>"+clean(r.symbol)+"</th>").join("")}</tr></thead><tbody>${body}</tbody></table></div>`;
  }

  return {draw,nearest,num,clean,foldText,isoline,profile,bars,heatmap,showPct,options,colours,labels,mark,describe,axis};
})();
