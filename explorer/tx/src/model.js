"use strict";
/* All scoring and selection functions are shared by the offline UI and tests. */
const Tx = (() => {
  const sets = [
    ["strict","All strict",() => true,"371 testis-preferred coding transcripts, one per gene."],
    ["sperm","Sperm evidence",r=>r.sperm,"Parent gene detected in sperm RNA or the public proteome."],
    ["review","Review set",r=>r.review,"Sperm evidence and a qualifying tractability or localisation annotation."],
    ["cds","Different CDS",r=>changed(r),"Coding intervals differ from a distinct same-gene comparator."],
    ["matched","Peptide matches",r=>r.peptides?.length>0,"At least one deposited peptide matches the predicted translation."],
    ["distinct","Distinguishing",r=>r.unique>0,"At least one peptide distinguishes this translation within its gene."]
  ];
  const classes = {
    cds_partial_overlap_change:"Partial overlap",
    candidate_cds_subset_of_reference:"Shorter CDS subset",
    candidate_cds_superset_of_reference:"Longer CDS superset",
    identical_cds_intervals:"Same CDS, different exons",
    no_distinct_comparator:"No distinct comparator"
  };
  const group = (id, title, help, controls) => ({id,title,help,controls});
  const groups = [
    group("loc","Protein localisation","Gene-level annotations can contribute together. Extra TM points start at zero.",[
      ["surface","Cell surface",3,8],["secreted","Secreted",2,8],["membrane","Membrane",2,8],
      ["tm","Extra TM feature",0,8]
    ]),
    group("transcript","Transcript evidence","The multiplier applies to the entire transcript score. Each scale below sets the maximum points for that feature.",[
      ["mult","Transcript score ×",1,2,0.1],["contrast","Usage contrast",12,24],
      ["use","Testis usage",12,24],["tpm","Testis abundance",10,20],
      ["detect","Sample detection",7,14],["first","First by usage",8,16],
      ["usageRank","Usage rank bonus",5,10],["tpmRank","Abundance rank bonus",2,8]
    ]),
    group("tags","Transcript annotation","Every strict transcript also receives 65 fixed points for meeting three screening criteria. This constant never changes their order.",[
      ["alternative","Non-MANE alternative",4,8],["basic","GENCODE Basic",2,8],
      ["mane","MANE Select",1,8]
    ]),
    group("gene","Sperm and reproductive evidence","RNA and protein evidence refer to the parent gene. Reproductive evidence counts once.",[
      ["rna","Sperm RNA",3,8],["protein","Sperm protein",4,8],["fertility","Reproductive evidence",3,8]
    ]),
    group("ot","Open Targets","The last bonus applies when protein is detected and any modality is flagged. Its weight is independent of the others.",[
      ["small","Small molecule",4,8],["antibody","Antibody",3,8],["degradation","Targeted degradation",3,8],
      ["joint","Protein and any modality",5,10]
    ])
  ];
  const controls=groups.flatMap(g=>g.controls);
  const geneKeys=groups.filter(g=>["loc","gene","ot"].includes(g.id)).flatMap(g=>g.controls.map(a=>a[0]));
  const txKeys=controls.filter(([k])=>!geneKeys.includes(k)&&k!=="mult").map(a=>a[0]);
  const locKeys=groups[0].controls.map(c=>c[0]);
  const labels=Object.fromEntries(controls.map(([k,label])=>[k,label]));
  const defaults=()=>Object.fromEntries(controls.map(([k,,v])=>[k,v]));
  const changed=r=>Boolean(r.comparison?.distinct && r.comparison.kind!=="identical_cds_intervals");
  const type=r=>r.comparison?classes[r.comparison.kind]:"Unassessed";
  const round=(x,d=4)=>Math.round((x+Number.EPSILON)*10**d)/10**d;
  const order=(x,y)=>x<y?-1:x>y?1:0;
  const sum = obj=>Object.values(obj).reduce((a,b)=>a+b,0);
  function weights({values,location}) {
    const use={};
    for (const [key,,base,max] of controls) {
      const v=Object.hasOwn(values,key)?values[key]:base;
      if (!Number.isFinite(v)||v<0||v>max) throw Error("Out of range: "+key);
      use[key]=!location&&locKeys.includes(key)?0:v;
    }
    return use;
  }
  function preset(id) {
    const w=defaults();
    if(id==="transcript") for(const k of geneKeys) w[k]=0;
    if(id==="gene") w.mult=0;
    if(!["study","transcript","gene","off"].includes(id)) throw Error("Unknown preset");
    return {values:w,location:id!=="off"&&id!=="transcript"};
  }
  function factors(r) {
    return {
      contrast:Math.min(8,Math.max(0,r.contrast))/8, use:r.use, tpm:Math.min(8,Math.log2(1+r.tpm))/8,
      detect:r.detect,first:+(r.usageRank===1),usageRank:(4-r.usageRank)/3,tpmRank:1/Math.min(99,Math.max(1,r.tpmRank)),
      alternative:+!r.mane,basic:+r.basic,mane:+r.mane
    };
  }
  function points(r,w) {
    const f=factors(r);
    const transcript={fixed:65};
    for (const key of txKeys) transcript[key]=f[key]*w[key];
    const raw=round(sum(transcript));
    const part=round(raw*w.mult,5);
    const evidence=Object.fromEntries(geneKeys.map(key=>[key,r[key]===true?w[key]:0]));
    const gene=sum(evidence);
    return {transcript,evidence,raw,part,gene,total:round(gene+part,5)};
  }
  function compare(a,b) {
    return b.score-a.score || b.part-a.part || order(a.r.id,b.r.id) || order(a.r.tx,b.r.tx);
  }
  function cohort(items,id) {
    const spec=sets.find(x=>x[0]===id);
    if(!spec) throw Error("Unknown set");
    const pool=items.filter(spec[2]).map(r=>({r,score:r.original,part:r.base}));
    pool.sort(compare);
    return pool.map(({r},i)=>({r,old:i+1}));
  }
  function rank(pool,w) {
    const result=pool.map(({r,old})=>{
      const parts=points(r,w);
      return {r,old,parts,part:parts.part,score:parts.total};
    }).sort(compare);
    result.forEach((it,i)=>{it.rank=i+1;it.gain=it.old-it.rank;});
    return result;
  }
  function index(r) {
    const fields=[r.symbol,r.id,r.tx,r.protein_id,r.uniprot,r.name,r.label,r.comparison?.tx];
    return {names:fields.join("|").toUpperCase(),seq:(r.peptides||[]).map(p=>p[0]).join("|")};
  }
  function visible(entries,{filters={},query="",sort="rank",direction=1}={}) {
    const tokens=query.toUpperCase().split(/[\s,;]+/).filter(Boolean);
    const f=filters;
    const result=entries.filter(({r})=>{
      const matches=tokens.length? r.lookup||index(r):null;
      if(tokens.length&&!tokens.some(t=>matches.names.includes(t)||matches.seq.includes(t))) return false;
      if(f.tpm && r.tpm<+f.tpm || f.use && r.use*100<+f.use ||
          f.detect && r.detect*100<+f.detect || f.contrast && r.contrast<Math.log2(+f.contrast)) return false;
      if(f.assay && (r.spermTpm===null||r.spermTpm<=+f.assay)) return false;
      if(f.chr && f.chr!==r.chr) return false;
      const test={
        both:r.rna&&r.protein,onlyRna:r.rna&&!r.protein,onlyProtein:r.protein&&!r.rna,
        detected:r.protein,none:!r.sperm,any:r.sperm
      };
      if(f.sperm&&!test[f.sperm])return false;
      if(f.structure && !({different:changed(r),same:r.comparison?.kind==="identical_cds_intervals",
        self:r.comparison&&!r.comparison.distinct,missing:!r.comparison,fig5:!!r.fig5})[f.structure])return false;
      if(f.peptide&&!({any:r.peptides?.length,within:r.unique>0,shared:r.peptides?.length&&r.unique===0,
        zero:r.peptides?.length===0,missing:!r.peptides})[f.peptide])return false;
      if(f.tm && (r.tm===null?"unassessed":r.tm?"yes":"no")!==f.tm)return false;
      if(f.target && !(f.target==="any"?(r.small||r.antibody||r.degradation):r[f.target]===true))return false;
      return true;
    });
    const get=a=>{
      if(sort==="peptides")return a.r.peptides?.length??null;
      if(sort==="type")return type(a.r);
      if(sort==="support")return +a.r.rna+2*(+a.r.protein);
      return Object.hasOwn(a,sort)?a[sort]:a.r[sort];
    };
    return result.sort((a,b)=>{
      const x=get(a),y=get(b);
      if(x==null||y==null) return Number(x==null)-Number(y==null)||a.rank-b.rank;
      return direction*order(x,y)||a.rank-b.rank;
    });
  }
  function validate(items) {
    const w=defaults();
    for (const r of items) {
      const result=points(r,w);
      if(r.original!==result.total||r.base!==result.raw||r.evidence!==result.gene)
        throw Error("Score mismatch for "+r.symbol+" "+r.base+" vs "+result.raw);
    }
    for(const [id,key] of [["strict","strictRank"],["review","reviewRank"],["cds","fig5"]]){
      const list=rank(cohort(items,id),w);
      for(const a of list) if((id!=="cds"||a.rank<=20)&&a.r[key]!==a.rank)
        throw Error("Rank mismatch for "+a.r.tx);
    }
    return true;
  }
  return {sets,classes,groups,controls,geneKeys,txKeys,locKeys,labels,defaults,changed,type,round,
    order,weights,preset,factors,points,compare,cohort,rank,index,visible,validate};
})();
if(typeof module!=="undefined")module.exports=Tx;
