"use strict";
const {test} = require("node:test");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const model = require("../src/model.js");
const excel = require("../src/workbook.js");
const input = fs.readFileSync(path.resolve(__dirname, "../index.html"), "utf8");
const data = JSON.parse(input.match(/<script type="application\/json" id="data">([^<]+)<\/script>/)[1]);
const genes = model.hydrate(data.genes);
const tx = model.hydrate(data.transcripts);
const core = model.cohort(genes, "genes", "core");
const weights = model.defaults("genes");
const standard = model.rank(core, "genes", weights);
const plots = vm.runInNewContext(
  fs.readFileSync(path.resolve(__dirname, "../src/plots.js"), "utf8") + "\nPlots;",
  {Model:model}
);

test("the gene and transcript subsets follow the release tables", () => {
  for (const [mode,rows,totals] of [
    ["genes",genes,[770,199,609,106,90,901,2341,4306,5893,8171]],
    ["transcripts",tx,[198,207,159,8,371]]
  ]) {
    assert.deepEqual(model.sets[mode].map(([, , keep]) => rows.filter(keep).length), totals);
    const defaults = model.defaults(mode);
    for (const r of rows) {
      assert.equal(model.score(r,mode,defaults),r.original_score,r.symbol);
      assert.ok(model.titles[r.class]);
      if (r.transcript) assert.ok(model.cds[r.cds]);
    }
  }
  assert.throws(() => model.cohort(genes,"genes","bad"), /Unknown candidate set/);
});

test("study selection follows the evidence without any TM requirement", () => {
  for (const row of genes) {
    const core = row.rna && row.protein && row.dominant;
    const strict = core && row.tau>=0.99 && row.log2>=5;
    const tractable = core && (row.small || row.antibody || row.degradation);
    const enriched = row.dominant && row.rna && row.tau>=0.95 && row.testis>=5;
    assert.equal(row.rna,row.sperm>0.1);
    assert.equal(row.core,core);
    assert.equal(row.strict,strict);
    assert.equal(row.tractable,tractable);
    assert.equal(row.enriched,enriched);
    assert.equal(row.additional,strict && tractable && enriched && !row.reference);
    if (row.tm && core) assert.equal(row.membrane,true);
  }
  for (const row of tx) {
    const supported = row.rna || row.protein;
    const annotated = row.surface || row.secreted || row.membrane ||
      row.small || row.antibody || row.degradation;
    assert.equal(row.review,supported && annotated);
    assert.equal(row.assessed,supported);
    assert.equal(row.tm===null,!row.assessed);
  }
});

test("all original core ranks, strict transcript ranks and review ranks agree", () => {
  for (const item of standard) {
    assert.equal(item.rank, item.row.core_rank);
    assert.equal(item.change,0);
  }
  for (const id of ["all","review"]) {
    const records = model.cohort(tx,"transcripts",id);
    for (const item of model.rank(records,"transcripts",model.defaults("transcripts"))) {
      assert.equal(item.rank,id==="review"?item.row.review_rank:item.row.original_rank);
      assert.equal(item.change,0);
    }
  }
});

test("removing localisation changes points only for the relevant annotations", () => {
  const off = model.applied(weights,false);
  const rows = model.rank(core,"genes",off);
  assert.equal(rows.length,770);
  assert.equal(rows.filter(a=>a.change!==0).length,739);
  assert.equal(rows.filter(a=>a.score!==a.row.original_score).length,283);
  assert.equal(rows.slice(0,20).filter(a=>a.baseline<=20).length,13);
  assert.deepEqual(model.applied(weights,true),model.defaults("genes"));
  for (const {row:r,score} of rows) {
    const delta=(r.surface?5:r.secreted?4:r.membrane?2:0)*3/8;
    assert.equal(r.original_score-score,delta,r.symbol);
  }
});

test("an optional bonus awards only explicit TM features and resets with localisation", () => {
  for (const [mode,rows] of [["genes",genes],["transcripts",tx]]) {
    const initial=model.defaults(mode);
    const plus={...initial,tm_bonus:2.5};
    for (const row of rows) {
      const expected=row.original_score+(row.tm===true?2.5:0);
      assert.ok(Math.abs(model.score(row,mode,plus)-expected)<1e-6);
    }
    assert.deepEqual(model.applied(plus,false),model.applied(initial,false));
  }
  assert.equal(core.filter(i=>i.row.membrane).length,264);
  assert.equal(core.filter(i=>i.row.tm).length,115);
});

test("display filters preserve full ranks, handle nulls and apply strict RNA cut-offs", () => {
  for (const [assay,n] of [["0.1",770],["0.5",304],["1",177]]) {
    assert.equal(model.filter(standard,{assay},"").length,n);
  }
  assert.equal(model.filter(standard,{tm:"no"},"").length,655);
  assert.equal(model.filter(standard,{tm:"yes",protein:"yes"},"").length,115);
  assert.equal(model.filter(standard,{},"catsperz")[0].rank,202);
  assert.equal(model.filter(standard,{},"ATP6V1F; catsperz")[1].row.symbol,"CATSPERZ");
  const all=model.rank(model.cohort(tx,"transcripts","all"),"transcripts",model.defaults("transcripts"));
  assert.equal(model.filter(all,{tm:"unknown"},"").length,164);
  assert.equal(model.filter(all,{usage:"25"},"").length,371);
  assert.equal(model.filter(all,{testis:"1"},"").length,371);
  assert.equal(model.filter(all,{},"ENST00000428034.1").length,1);
  assert.equal(model.filter(standard,{kind:"enzyme",tau:"0.98",reference:"yes"},"")
    .every(i=>i.row.class==="enzyme" && i.row.tau>=0.98 && i.row.reference),true);
  const edge=[{row:{sperm:0.5}},{row:{sperm:null}}];
  assert.equal(model.filter(edge,{assay:"0.5"},"").length,0);
});

test("custom weights and all-zero ties give repeatable component totals", () => {
  const custom={...weights,contrast:7.5,tau:2.5,antibody:0,tm_bonus:4};
  for(const {row,score} of model.rank(core,"genes",custom)) {
    const parts=model.contributions(row,"genes",custom);
    const sum=Object.values(parts).reduce((x,y)=>x+y,0);
    assert.ok(Math.abs(score-sum)<1e-7);
    assert.ok(parts.contrast>=0 && parts.contrast<=7.5);
  }
  const zero=Object.fromEntries(Object.keys(weights).map(k=>[k,0]));
  const tied=model.rank(core,"genes",zero);
  const names=tied.map(i=>i.row.symbol);
  assert.deepEqual(names,[...names].sort());
  assert.ok(tied.every(i=>i.score===0));
  assert.equal(model.compare(tied[0],tied[0]),0);
});

test("Excel snapshot rows carry all measurements and effective settings", () => {
  for (const [mode,rows] of [["genes",genes],["transcripts",tx]]) {
    const pool = model.cohort(rows,mode,"all");
    const weights = model.applied(model.defaults(mode),false);
    const items = model.rank(pool,mode,weights);
    const sheets = excel.report({mode,items,weights,cohortLabel:"All",useLocation:false,
      query:"",filters:[["Test","All"]],order:"Rank ascending",total:pool.length},data.profiles);
    assert.deepEqual(sheets.map(s=>s.name),["Ranking","Settings","Contributions","Expression"]);
    for (const sheet of sheets) {
      assert.ok(sheet.rows.every(r=>r.length===sheet.columns.length && !r.includes(undefined)));
    }
    assert.equal(sheets[3].rows.length,rows.length);
    assert.equal(sheets[1].rows.find(row=>row[0]==="Membrane")[1],0);
    assert.equal(sheets[1].rows.find(row=>row[0]==="Localisation points")[1],"Off");
    if (mode==="genes") {
      const r=items[0].row;
      assert.deepEqual(sheets[3].rows[0].slice(2),data.profiles.values[r.id]);
    }
  }
});

test("workbook helpers use safe inline strings and valid ZIP headers", async () => {
  assert.equal(excel.letter(1),"A");
  assert.equal(excel.letter(71),"BS");
  assert.equal(excel.xmlText("A\u0000<&>"),"A&lt;&amp;&gt;");
  assert.equal(excel.crc32(new TextEncoder().encode("123456789")),0xcbf43926);
  const zip=Buffer.from(await (await excel.archive({"test.txt":"one","other.txt":"A".repeat(1024)})).arrayBuffer());
  assert.equal(zip.readUInt32LE(0),0x04034b50);
  assert.equal(zip.readUInt32LE(zip.length-22),0x06054b50);
  assert.equal(zip.readUInt16LE(zip.length-12),2);
  assert.deepEqual([...excel.encodeHeader([[2,1],[4,2]])],[1,0,2,0,0,0]);
});

test("the plot geometry, tissue ordering, usage percentages and missing values agree", () => {
  assert.equal(plots.axis([0,9],"tissue",0).at(0),0);
  assert.equal(plots.axis([],"ranks",770).at(770),1);
  assert.equal(plots.describe("ranks",false).value(standard[0])[0],1);
  assert.equal(plots.num(null),"—");
  assert.equal(plots.showPct(0.25),"25.0%");
  assert.equal(plots.mark({tm:null}),"unknown");
  assert.equal(plots.options(true)[0][0],"usage");
  assert.ok(plots.bars([["Testis",0.25]],true,true).includes("width:25%"));
  assert.equal(plots.clean("<&>"),"&lt;&amp;&gt;");
  assert.equal(plots.nearest([{x:8,y:5}],10,4).x,8);
  assert.equal(plots.nearest([{x:8,y:5}],40,40),null);
  assert.equal((plots.heatmap(standard,data.profiles).match(/<tr>/g)||[]).length,69);
  for (const {row} of standard) {
    const result=plots.profile(row,data.profiles);
    assert.equal(result.length,68);
    assert.equal(result[0][0],"Testis");
  }
  for (const r of tx) {
    for (const usage of [true,false]) {
      const result=plots.profile(r,data.profiles,usage);
      assert.equal(result[0][1],usage?r.usage:r.testis);
      assert.ok(result.every(([name,v])=>name && Number.isFinite(v) && v>=0));
    }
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

test("All gene and combined transcript weights have mode-specific explanations",()=>{
  const help = require("../src/weight-help.js");
  for(const [mode, dataRows, expected] of [["genes",genes,13],["transcripts",tx,12]]){
    const controls=model.controls(mode);
    assert.equal(controls.length,expected);
    const defaults=model.defaults(mode);
    for(const location of [true,false]){
      const weights=model.applied(defaults,location);
      const inputs={controls,mode,location,weights};
      assert.equal(help.details({...inputs,key:"location"}).setting,location?"On":"Off");
      for(const [key,title] of controls){
        const card=help.details({...inputs,key});
        assert.equal(card.title,title);
        assert.ok(card.meaning.length>35 && card.rule.length>32);
        assert.equal(card.example,"");
        for(const record of [dataRows[0],dataRows.at(-1), dataRows.find(r=>r.tm)]){
          const points=model.contributions(record,mode,weights);
          const info=help.details({...inputs,key,record,points});
          assert.ok(info.example.startsWith(record.symbol+" · "));
          assert.ok(info.example.includes(points[key].toLocaleString("en-GB",{maximumFractionDigits:6})));
          assert.doesNotMatch(JSON.stringify(info),/undefined|NaN|Infinity/);
        }
      }
    }
  }
  const rule=(mode,key)=>help.explain({mode,key})[1];
  assert.match(rule("genes","surface"),/3\/8/);
  assert.match(rule("transcripts","surface"),/alongside/);
  assert.match(rule("genes","contrast"),/32-fold/);
  assert.match(rule("transcripts","tx_score"),/breaks ties/);
  assert.equal(help.evidence({key:"membrane",record:{surface:true,membrane:true},
    mode:"genes",weights,location:true}),"Cell surface takes priority for this gene.");
});
