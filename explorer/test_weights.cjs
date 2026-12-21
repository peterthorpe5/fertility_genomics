"use strict";
/** Run with node --test test_weights.cjs after building the combined HTML. */
const {test} = require("node:test");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const M = require("./genes/src/model.js");
const T = require("./tx/src/model.js");
const UI = require("./ranking.js");
const plots = vm.runInNewContext(
  fs.readFileSync(path.join(__dirname, "genes/src/plots.js"), "utf8") + "\nPlots;",
  {Model:M}
);
const app = [__dirname, path.dirname(__dirname)].map(d=>path.join(d,"index.html")).find(p=>fs.existsSync(p));
const whole = fs.readFileSync(app,"utf8");
const chunks=whole.match(/const html=\{genes:("[^\n]+"),tx:("[^\n]+")\};/);
const children={genes:JSON.parse(chunks[1]),tx:JSON.parse(chunks[2])};
const load = html => JSON.parse(html.match(/<script [^>]*id="data"[^>]*>([^<]+)<\/script>/)[1]);
const raw = load(children.genes);
const genes = M.hydrate(raw.genes);
const pool = M.cohort(genes,"genes","core");
const weights = M.defaults("genes");
const tx = load(children.tx).items;
const testCase = {...weights, rna:3.5, protein:8, contrast:10, tau:10};
const ranked = M.rank(pool,"genes",testCase);

test("Every core rank in the photographed settings is distinct from its baseline rank",()=>{
  assert.equal(ranked.length,770);
  assert.equal(ranked.filter(x=>x.change!==0).length,770);
  assert.equal(ranked.slice(0,20).filter(x=>x.baseline<=20).length,5);
  assert.equal(ranked[0].row.symbol,"ACR");
  assert.equal(ranked[0].score,41.695304);
  assert.equal(ranked.at(-1).row.symbol,"NUDC");
  assert.equal(ranked.at(-1).score,17.597662);
  assert.deepEqual(ranked.map(x=>x.row.id),
    M.rank(pool,"genes",{...testCase,rna:0,protein:0}).map(x=>x.row.id));
});

test("Each gene control has the expected marginal effect over all 8,171 genes",()=>{
  for(const [key,,,max] of M.controls("genes")){
    for(const r of genes){
      const high = M.score(r,"genes",{...weights,[key]:max});
      const low = M.score(r,"genes",{...weights,[key]:0});
      const diff = high-low;
      assert.ok(diff>=-1e-6 && diff<=max+1e-6,key);
      assert.ok(Math.abs(diff - M.factors(r,"genes")[key]*max)<1e-6,key);
    }
  }
  for(const r of genes) {
    const high = M.applied({...weights,tm_bonus:8,secreted:8,membrane:8,surface:8},false);
    assert.equal(M.score(r,"genes",high),M.score(r,"genes",M.applied(weights,false)));
  }
});

test("All transcript controls are bounded and gene-only mode ignores transcript sliders",()=>{
  assert.equal(T.validate(tx),true);
  const w=T.defaults();
  for(const [key,,,high] of T.controls){
    for(const r of tx){
      const low=T.points(r,{...w,[key]:0});
      const top=T.points(r,{...w,[key]:high});
      assert.ok(top.total >= low.total && Number.isFinite(top.total),key);
      if(key!=="mult") assert.ok(top.total-low.total<=high+.00011,key);
      if(T.txKeys.includes(key))assert.equal(T.points(r,{...w,mult:0,[key]:high}).total,r.evidence);
    }
    assert.throws(()=>T.weights({values:{[key]:high+1},location:true}),/range/);
  }
});

test("Rank labels select the correct leader after reversing, filtering or tying",()=>{
  const reverse = [...ranked].reverse();
  const status = UI.describe({rows:reverse,sort:"score",direction:1});
  assert.equal(status.leader.rank,1);
  assert.equal(status.order,"Lowest scores first");
  assert.equal(UI.describe({rows:reverse.slice(0,3),sort:"rank",direction:-1}).leader.rank,768);
  assert.equal(UI.describe({rows:[],sort:"score",direction:1}),null);
  assert.equal(UI.describe({rows:ranked,sort:"rank",direction:1}).order,"Highest scores first");
  assert.equal(UI.describe({rows:ranked,sort:"testis",label:"Testis",direction:-1}).order,
    "Testis · descending");
  const zero = M.rank(pool,"genes",Object.fromEntries(Object.keys(weights).map(k=>[k,0])));
  assert.equal(UI.describe({rows:zero,sort:"rank",direction:1}).tied,770);
  const only = M.rank(pool,"genes",M.tissueWeights());
  assert.equal(only.filter(a=>a.score===20).length,20);
  assert.equal(only[0].row.symbol,"ATXN3L");
  assert.equal(only.at(-1).row.symbol,"NUDC");
});

test("Tissue cut-offs preserve original ranks and handle a zero maximum outside testis",()=>{
  const strict = M.filter(ranked,{fold:"32",tau:"0.99",dominant:"yes"},"");
  assert.deepEqual(strict,ranked.filter(i=>i.row.strict));
  assert.equal(strict.length,199);
  assert.equal(M.filter(ranked,{fold:"2"},"").some(i=>i.row.symbol==="NUDC"),false);
  assert.deepEqual(M.filter(ranked,{outside:"0"},""),ranked.filter(i=>i.row.other===0));
  const all = M.rank(M.cohort(genes,"genes","all"),"genes",weights);
  assert.equal(M.filter(all,{dominant:"yes"},"").length,2341);
  assert.ok(M.filter(all,{dominant:"no"},"").every(i=>i.row.testis<=i.row.other));
  assert.equal(M.filter([{row:{testis:0,other:0}}],{fold:"2"},"").length,0);
});

test("Tissue axes, contour and zero-denominator labels are physically meaningful",()=>{
  assert.equal(plots.foldText(Infinity),"No other signal");
  assert.equal(plots.foldText(141.22/135.119),"1.05×");
  assert.equal(plots.foldText(0),"0.00×");
  assert.equal(plots.foldText(.001),"<0.01×");
  assert.equal(plots.foldText(.9999),"<1.00×");
  assert.equal(plots.foldText(1),"1.00×");
  assert.equal(plots.foldText(1.001),">1.00×");
  assert.equal(plots.axis([],"fold",770).format(1),"≥32×");
  assert.equal(plots.axis([],"specificity",770).format(.6),"0.6");
  const spec = plots.describe("specificity",false);
  for(const item of ranked) {
    const [x,y]=spec.value(item);
    for(const [tau,contrast] of [[10,10],[.5,8],[0,10],[10,0],[0,0]]){
      const endpoints=plots.isoline({tau,contrast,x,y});
      assert.equal(endpoints.length,tau+contrast===0?0:2);
      for(const [a,b] of endpoints){
        assert.ok(a>=0 && a<=1 && b>=0 && b<=1);
        assert.ok(Math.abs(a*contrast+b*tau-x*contrast-y*tau)<1e-9);
      }
    }
  }
  assert.match(spec.tip(ranked.at(-1)),/1\.05×/);
});

test("Score comparisons use the largest difference first and reject missing contributions",()=>{
  assert.deepEqual(UI.differences({first:{x:5,y:3,z:0},second:{x:5,y:0,z:0}}),
    [["y",3,0],["x",5,5]]);
  assert.throws(()=>UI.differences({first:{x:1},second:{}}),/invalid/);
  assert.throws(()=>UI.differences({}),/two records/);
});
