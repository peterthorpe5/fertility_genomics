/* Deterministic scoring of the public study cohorts, shared by the app and tests. */
"use strict";

const Model = (() => {
  const common = [
    ["small", "Small molecule", 4, 8],
    ["antibody", "Antibody", 2, 8],
    ["degradation", "Targeted degradation", 2, 8]
  ];
  const tmBonus = ["tm_bonus", "Extra points for a TM feature", 0, 8];
  const groups = {
    genes: [
      {label:"Localisation", location:true, hint:"The first matching location below counts at 3/8 of its weight. The optional transmembrane (TM) bonus adds full points.",
        controls:[["surface","Cell surface",5,8], ["secreted","Secreted",4,8], ["membrane","Membrane",2,8], tmBonus]},
      {label:"Open Targets", controls:common},
      {label:"Protein class", hint:"Class weights count at 3/8 of their value, even when localisation is off.",
        controls:[["channel","Channel, transporter or receptor",3,8], ["enzyme","Enzyme",2,8]]},
      {label:"Sperm evidence", hint:"A weight shared by every candidate adds the same points to all scores. It cannot change their order.",
        controls:[["rna","RNA detected",1,8],["protein","Protein detected",1,8]]},
      {label:"Tissue expression", hint:"τ measures specificity to any tissue. Testis preference rewards each doubling over the strongest other tissue, up to 32×. Use filters to require a minimum.",
        controls:[["tau","Tissue specificity (τ)",0,10],["contrast","Testis preference",0,10]]}
    ],
    transcripts: [
      {label:"Localisation", location:true, hint:"All supported gene-level locations contribute. The extra transmembrane (TM) bonus is optional.",
        controls:[["surface","Cell surface",3,8], ["secreted","Secreted",2,8], ["membrane","Membrane",2,8], tmBonus]},
      {label:"Open Targets",controls:[common[0],["antibody","Antibody",3,8],
        ["degradation","Targeted degradation",3,8],["joint","Protein and any modality",5,8]]},
      {label:"Gene evidence",controls:[["rna","Sperm RNA",3,8],["protein","Sperm protein",4,8],
        ["evidence","Reproductive association",3,8]]},
      {label:"Transcript evidence",hint:"Multiplies the original transcript score, which includes expression, usage and GENCODE annotations.",
        controls:[["tx_score","Transcript score ×",1,2,0.1]]}
    ]
  };

  const sets = {
    genes: [
      ["core","Core candidates",r=>r.core],
      ["strict","Strict candidates",r=>r.strict],
      ["tractable","Tractable candidates",r=>r.tractable],
      ["both","Strict and tractable",r=>r.strict && r.tractable],
      ["additional","Additional candidates",r=>r.additional],
      ["enriched","Testis-enriched RNA",r=>r.enriched],
      ["dominant","Testis-dominant genes",r=>r.dominant],
      ["rna","Sperm RNA",r=>r.rna],
      ["protein","Public proteome",r=>r.protein],
      ["all","All sperm genes",()=>true]
    ],
    transcripts: [
      ["review","Review candidates",r=>r.review],
      ["sperm","Any sperm evidence",r=>r.rna || r.protein],
      ["cds","Different coding intervals",r=>["cds_partial_overlap_change","candidate_cds_subset_of_reference","candidate_cds_superset_of_reference"].includes(r.cds)],
      ["peptides","Distinguishing peptides",r=>r.unique>0],
      ["all","All strict transcripts",()=>true]
    ]
  };

  const titles = {
    enzyme:"Enzyme", ion_channel:"Ion channel", transporter:"Transporter",
    GPCR:"GPCR", receptor:"Receptor", secreted_factor:"Secreted factor",
    structural:"Structural", unknown:"Unclassified", "":"Unassessed"
  };
  const cds = {
    cds_partial_overlap_change:"Partial coding overlap",
    candidate_cds_subset_of_reference:"Candidate coding subset",
    candidate_cds_superset_of_reference:"Candidate coding superset",
    identical_cds_intervals:"Matching coding intervals",
    no_distinct_comparator:"No distinct comparator", "":"Not assessed"
  };
  const controls = mode => groups[mode].flatMap(group=>group.controls);
  const defaults = mode => Object.fromEntries(controls(mode).map(([key,,value])=>[key,value]));
  const locationKeys = ["surface","secreted","membrane","tm_bonus"];
  const textOrder = (a,b)=>a<b ? -1 : a>b ? 1 : 0;
  const round = n=>Math.round((n + Number.EPSILON)*1e6)/1e6;

  /** Expand the columnar dataset and create the case-insensitive search index. */
  function hydrate(table) {
    return table.rows.map(row=>{
      const obj = Object.fromEntries(table.fields.map((k,i)=>[k,row[i]]));
      obj.search = [obj.symbol,obj.name,obj.id,obj.uniprot,obj.transcript,obj.translation].join(" ").toUpperCase();
      return obj;
    });
  }

  /** Per-record feature values before the user-defined point weights. */
  function factors(row, mode) {
    const base = {
      small:+row.small, antibody:+row.antibody, degradation:+row.degradation,
      rna:+row.rna, protein:+row.protein, tm_bonus:+(row.tm===true)
    };
    if (mode==="transcripts") {
      return {...base, surface:+row.surface, secreted:+row.secreted, membrane:+row.membrane,
        joint:+(row.protein && (row.small || row.antibody || row.degradation)),
        evidence:+row.evidence, tx_score:row.tx_score};
    }
    const scale = 3/8;
    const isChannel = ["GPCR","ion_channel","transporter","receptor"].includes(row.class);
    return {...base, surface:row.surface?scale:0, secreted:!row.surface && row.secreted?scale:0,
      membrane:!row.surface && !row.secreted && row.membrane?scale:0,
      enzyme:row.class==="enzyme"?scale:0, channel:isChannel?scale:0,
      tau:Math.max(0,Math.min(1,row.tau)), contrast:Math.max(0,Math.min(1,row.log2/5))};
  }

  /** Isolate the two tissue terms without changing any cohort or filter. */
  function tissueWeights() {
    return Object.fromEntries(controls("genes").map(([key]) =>
      [key, key === "tau" || key === "contrast" ? 10 : 0]));
  }

  function applied(weights, useLocation) {
    if (useLocation) return {...weights};
    return {...weights, surface:0, secreted:0, membrane:0, tm_bonus:0};
  }

  function contributions(row, mode, weights) {
    const values = factors(row,mode);
    return Object.fromEntries(Object.keys(weights).map(key=>[key,round(values[key]*weights[key])]));
  }

  function score(row,mode,weights) {
    const value = factors(row,mode);
    let sum = 0;
    for (const key of Object.keys(weights)) sum += round(value[key]*weights[key]);
    return round(sum);
  }

  function compare(a,b) {
    if (a.score!==b.score) return b.score-a.score;
    if (a.row.transcript) {
      return b.row.tx_score-a.row.tx_score || textOrder(a.row.id,b.row.id)
        || textOrder(a.row.transcript,b.row.transcript);
    }
    return textOrder(a.row.symbol,b.row.symbol);
  }

  /** Set membership is fixed. Baseline ranks always use precisely the same set. */
  function cohort(rows,mode,id) {
    const definition = sets[mode].find(s=>s[0]===id);
    if (!definition) throw new Error("Unknown candidate set");
    return rows.filter(definition[2]).map(row=>({row,score:row.original_score}))
      .sort(compare).map((entry,index)=>({row:entry.row,baseline:index+1}));
  }

  function rank(pool,mode,weights) {
    const entries = pool.map(item=>({...item,score:score(item.row,mode,weights)}));
    entries.sort(compare);
    entries.forEach((item,i)=>{item.rank=i+1; item.change=item.baseline-item.rank;});
    return entries;
  }

  function filter(list, filters, query) {
    const terms = query.toUpperCase().trim().split(/[\s,;]+/).filter(Boolean);
    const match = (flag,choice)=>!choice || (choice==="yes"?flag===true:choice==="no"?flag===false:flag===null);
    return list.filter(({row:r})=>{
      if (terms.length && !terms.some(t=>r.search.includes(t))) return false;
      if (!match(r.tm,filters.tm) || !match(r.protein,filters.protein)) return false;
      if (filters.kind && filters.kind!==r.class) return false;
      if (filters.assay && (r.sperm===null || r.sperm<=Number(filters.assay))) return false;
      if (filters.reference && !match(r.transcript?r.evidence:r.reference,filters.reference)) return false;
      if (filters.testis && r.testis<Number(filters.testis)) return false;
      if (filters.usage && r.usage<Number(filters.usage)/100) return false;
      if (filters.tau && r.tau<Number(filters.tau)) return false;
      if (filters.dominant && !match(r.dominant, filters.dominant)) return false;
      if (filters.fold && !(r.testis > 0 && r.testis >= Number(filters.fold) * r.other)) return false;
      if (filters.outside != null && filters.outside !== "" && r.other > Number(filters.outside)) return false;
      return true;
    });
  }
  return {groups, sets, titles, cds, controls, defaults, locationKeys, textOrder, hydrate, factors,
          tissueWeights, applied, contributions, score, compare, cohort, rank, filter};
})();
if (typeof module!=="undefined") module.exports = Model;
