"use strict";
const test=require("node:test");
const assert=require("node:assert/strict");
const fs=require("node:fs");
const path=require("node:path");
const Tx=global.Tx=require("../src/model.js");
const Plot=global.Plot=require("../src/plots.js");
const Report=require("../src/report.js");
const Exporter=require("../src/workbook.js");
const Guide=require("../src/help.js");
const WeightHelp=global.WeightHelp=require("../src/weight-help.js");
const Views=require("../src/views.js");
const input=fs.readFileSync(path.join(__dirname,"../Transcript_Isoforms.html"),"utf8");
const db=JSON.parse(input.match(/<script id="data" type="application\/json">(.+?)<\/script>/)[1]);
const {items,models}=db;
const w=Tx.defaults();
const rankSet=(key,preset="study")=>Tx.rank(Tx.cohort(items,key),Tx.weights(Tx.preset(preset)));
const all=rankSet("strict");
const filter=filters=>Tx.visible(all,{filters});
const symbols=rows=>rows.map(a=>a.r.symbol);
const sample=name=>all.find(a=>a.r.symbol===name);

test("Every study score, strict rank, review rank and Figure 5 position",()=>{
  assert.equal(Tx.validate(items),true);
  assert.throws(()=>Tx.validate([{...items[0],original:-1}]),/mismatch/);
  assert.deepEqual(Tx.sets.map(([id])=>rankSet(id).length),[371,207,198,159,143,8]);
  for(const a of all){
    assert.equal(a.old,a.rank);
    assert.equal(a.gain,0);
    assert.equal(a.score,a.r.original);
    assert.equal(a.part,a.r.base);
  }
  assert.equal(sample("PPP1CC").rank,30);
  assert.throws(()=>Tx.cohort(items,"bad"));
});

test("Scoring switches, non-negative bounds, fixed inclusion and ties",()=>{
  for(const bad of [NaN,Infinity,9,-1,"5"]){
    assert.throws(()=>Tx.weights({location:true,values:{surface:bad}}));
  }
  assert.throws(()=>Tx.preset("bad"));
  assert.equal(Tx.defaults().tm,0);
  for(const name of ["strict","review","cds"]){
    const changed=rankSet(name,"off");
    assert.equal(changed.length,rankSet(name).length);
    assert.equal(changed.filter(a=>a.rank<=20&&a.old<=20).length,name==="cds"?18:16);
    for(const a of changed){
      assert.equal(a.gain,a.old-a.rank);
      assert.ok(Tx.locKeys.every(k=>a.parts.evidence[k]===0));
      assert.equal(a.score,Tx.round(a.r.original-(a.r.surface?3:0)-(a.r.secreted?2:0)-(a.r.membrane?2:0),5));
    }
  }
  assert.ok(rankSet("strict","transcript").every(a=>a.score===a.r.base));
  assert.ok(rankSet("strict","gene").every(a=>a.score===a.r.evidence));
  assert.equal(Tx.order("abc","bbc"),-1);
  assert.equal(Tx.compare(all[0],all[0]),0);
  const none=Object.fromEntries(Object.keys(w).map(k=>[k,0]));
  const tied=Tx.rank(Tx.cohort(items,"strict"),none);
  assert.ok(tied.every((a,i)=>a.score===0&&(!i||a.r.id>tied[i-1].r.id)));
});

test("Changing the optional transmembrane weight affects only flagged records",()=>{
  assert.equal(filter({tm:"yes"}).length,40);
  assert.equal(filter({tm:"unassessed"}).length,164);
  for(const r of items){
    const result=Tx.points(r,{...w,tm:2.5});
    assert.equal(result.total,Tx.round(r.original+(r.tm?2.5:0),5));
    assert.ok(Object.values(Tx.factors(r)).every(v=>v>=0&&v<=1));
  }
});

test("Structure and peptide filters preserve missing, zero and self-comparisons",()=>{
  assert.deepEqual(["different","same","missing","self","fig5"].map(structure=>filter({structure}).length),[159,38,173,1,20]);
  assert.deepEqual(["any","within","shared","zero","missing"].map(peptide=>filter({peptide}).length),[143,8,135,55,173]);
  const self=sample("ERICH6B").r;
  assert.equal(Tx.changed(self),false);
  assert.equal(self.comparison.tx,self.tx);
  assert.equal(Tx.type(self),"No distinct comparator");
  assert.equal(sample("PRDX4").r.unique,5);
  assert.equal(sample("PPP1CC").r.comparison.shared_cds,943);
  assert.equal(filter({sperm:"any"}).length,207);
  assert.equal(filter({sperm:"none"}).length,164);
  assert.equal(filter({sperm:"both"}).length,items.filter(r=>r.rna&&r.protein).length);
  assert.ok(filter({target:"small",sperm:"detected"}).every(a=>a.r.small&&a.r.protein));
});

test("Search, sorting, threshold boundary conditions and rank stability",()=>{
  for(const r of items)r.lookup=Tx.index(r);
  assert.deepEqual(symbols(Tx.visible(all,{query:"vasglnpsiqk"})),["PPP1CC"]);
  assert.deepEqual(symbols(Tx.visible(all,{query:"ENST00000340766.9,PRDX4"})).sort(),["PPP1CC","PRDX4"]);
  const a=sample("PPP1CC");
  assert.equal(Tx.visible([a],{filters:{tpm:a.r.tpm,use:100*a.r.use,detect:100,contrast:2,chr:"chr12"}}).length,1);
  assert.equal(Tx.visible([a],{filters:{assay:a.r.spermTpm}}).length,0);
  assert.ok(filter({assay:0.5}).every(x=>x.r.spermTpm>0.5));
  assert.equal(filter({tpm:1,use:25,detect:20,contrast:2}).length,371);
  assert.deepEqual(filter({tpm:1e8}),[]);
  assert.equal(Tx.visible(all,{direction:-1,sort:"peptides"}).at(-1).r.peptides,null);
  assert.equal(Tx.visible(all,{query:"PPP1CC"})[0].rank,30);
  for(const sort of ["type","support","gain","score","rank","tx","symbol","unique","use","tpm"]){
    assert.equal(Tx.visible(all,{sort,direction:-1}).length,371);
  }
});

test("All charts cover valid axes and both highlighted models",()=>{
  for(const kind of Object.keys(Plot.specs)){
    for(const rows of [all,[],rankSet("distinct")]){
      for(const exported of [false,true]){
        const svg=Plot.scatter({items:rows,chosen:items[0].tx,kind,max:371,width:880,height:430,exported});
        assert.match(svg,/^<svg/);
        assert.doesNotMatch(svg,/NaN|undefined|Infinity/);
        assert.equal((svg.match(/data-id=/g)||[]).length,exported?0:rows.length);
      }
    }
  }
  for(const m of Object.values(models)){
    assert.match(Plot.tracks(m),/Comparator/);
    const full=Plot.tracks(m,true);
    assert.ok(full.includes(m.candidate_id)&&full.includes(m.reference_id));
    assert.doesNotMatch(full,/NaN|undefined|Infinity/);
  }
  assert.equal(Plot.esc('<a href="&">'),"&lt;a href=&quot;&amp;&quot;&gt;");
  assert.equal(Plot.pct(0.5),"50.0%");
  assert.equal(Plot.num(null),"—");
});

test("Details for every strict record and every guide topic",()=>{
  for(const a of all){
    const r=a.r;
    const html=[Views.title(a),Views.expression(r),Views.tissues(r),Views.structure(r,models[r.symbol]),
      Views.peptides(r),Views.evidence(r),Views.breakdown(a,w),Views.support(r),r.comparison?Views.intervals(r):""].join("");
    assert.doesNotMatch(html,/undefined|NaN|Infinity/);
    assert.match(html,/Testis/);
  }
  assert.equal(Guide.topics.length,9);
  for(const [id,,title] of Guide.topics){
    const article=Guide.render(id);
    assert.ok(article.includes(title));
    for(const [,name] of article.matchAll(/data-example="([^"]+)"/g))assert.ok(sample(name));
  }
  assert.throws(()=>Guide.render("no-topic"));
});

test("XLSX table shapes, fields, settings, and sanitised TSV",()=>{
  const snap={name:"All strict",size:371,items:all,w,query:"",order:"Rank",location:true,filters:[["Minimum TPM","1"]]};
  const sheets=Report.sheets(snap);
  assert.equal(sheets.length,6);
  assert.equal(sheets[5].rows.length,1857);
  assert.equal(sheets[5].rows.filter(x=>x[2]==="Yes").length,16);
  assert.deepEqual(sheets[1].rows,Report.settings(snap));
  for(const sheet of sheets){
    assert.ok(sheet.rows.every(line=>line.length===sheet.columns.length));
    assert.equal(Report.tsv(sheet).trimEnd().split("\n").length,sheet.rows.length+1);
  }
  assert.match(Report.tsv({columns:[{label:"A"}],rows:[["=1\t2"]]}),/'=1 2/);
  assert.equal(Report.sheets({...snap,items:filter({peptide:"zero"})})[5].rows.length,0);
});

test("ZIP headers, XML escaping and stored archive fallback",async()=>{
  assert.equal(Exporter.letter(33),"AG");
  assert.equal(Exporter.xmlText("<&>\x01"),"&lt;&amp;&gt;");
  assert.equal(Exporter.crc32(new TextEncoder().encode("123456789")),0xcbf43926);
  assert.deepEqual([...Exporter.encodeHeader([[2,256],[4,65536]])],[0,1,0,0,1,0]);
  for(const text of ["x","x".repeat(500)]){
    const bytes=Buffer.from(await (await Exporter.archive({"part.xml":text})).arrayBuffer());
    assert.equal(bytes.readUInt32LE(0),0x04034b50);
    assert.equal(bytes.readUInt32LE(bytes.length-22),0x06054b50);
  }
});

test("Weight help keeps the pop-up in the viewport and escapes its button label",()=>{
  const help = require("../src/weight-help.js");
  assert.match(help.button("test","A < B"),/Explain A &lt; B/);
  assert.throws(()=>help.explain({mode:"other",key:"rna"}));
  assert.throws(()=>help.explain({mode:"isoforms",key:"missing"}));
  const defaults = {anchor:{top:24,left:111,width:24,height:24},row:{top:20,bottom:60},
    width:316,height:280,viewportWidth:1280,viewportHeight:751};
  const right = help.position({...defaults,panel:{left:0,right:270}});
  const left = help.position({...defaults,panel:{left:800,right:1280}});
  const phone = help.position({...defaults,viewportWidth:342,panel:{left:0,right:342}});
  assert.equal(right.left,282);
  assert.equal(left.left,472);
  assert.equal(right.top,10);
  assert.equal(phone.top,70);
  assert.ok(phone.left>=10 && phone.left+316<=332);
  const bottom = help.position({...defaults,viewportWidth:342,panel:{left:0,right:342},
    row:{top:645,bottom:679},anchor:{top:645,left:102,width:20,height:20}});
  assert.ok(bottom.top+280<645);
});

test("Every transcript term, including the fixed points, has a verified explanation",()=>{
  assert.equal(Tx.controls.length,22);
  for(const preset of ["study","off","gene","transcript"]){
    const {location}=Tx.preset(preset);
    const weights=Tx.weights(Tx.preset(preset));
    const inputs={mode:"isoforms",controls:Tx.controls,weights,location,transcriptKeys:[...Tx.txKeys,"fixed"]};
    const options=[...Tx.controls,["fixed","Strict criteria"],["location","Use localisation"]];
    for(const [key,title] of options){
      const empty=WeightHelp.details({...inputs,key});
      assert.equal(empty.title,title);
      assert.equal(empty.example,"");
      assert.ok(empty.meaning.length>35&&empty.rule.length>35);
      for(const record of [sample("PPP1CC").r,items[0],items.find(r=>!r.assessed)]){
        const p=Tx.points(record,weights);
        const points={...p.evidence,...p.transcript,mult:p.part};
        const info=WeightHelp.details({...inputs,key,record,points});
        assert.doesNotMatch(JSON.stringify(info),/undefined|NaN|Infinity/);
        if(key!=="location"){
          assert.ok(info.example.includes(record.symbol));
          assert.ok(info.example.includes(points[key].toLocaleString("en-GB",{maximumFractionDigits:5})));
          assert.equal(info.example.includes("before multiplier"),inputs.transcriptKeys.includes(key));
        }
        if(!location&&Tx.locKeys.includes(key))assert.match(info.note,/Localisation is off/);
      }
    }
  }
  const example={...sample("PPP1CC").r,use:0.4,otherUse:0.1,contrast:2};
  assert.equal(Tx.points(example,w).transcript.contrast,3);
  assert.equal(Tx.points(example,w).transcript.use,0.4*12);
  const [meaning,rule]=WeightHelp.explain({mode:"isoforms",key:"contrast"});
  assert.match(meaning,/highest median share/);
  assert.match(rule,/40%.*10%.*3 points/);
});
