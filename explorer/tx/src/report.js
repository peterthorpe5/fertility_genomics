"use strict";
/* The workbook is a snapshot of the exact visible order, across all pages. */
const Report=((model)=>{
  const yes=x=>x==null?"Unassessed":x?"Yes":"No";
  const col=(label,width=21,type="text")=>({label,width:Math.max(width,label.length+6),type});
  const integer=(name,width=14)=>col(name,width,"integer");
  const measure=(name)=>col(name,18,"tpm");
  const score=name=>col(name,17,"score");
  const identity=[col("Gene",22),col("Transcript ID",28)];
  const lengthKeys=["candidate_cds","reference_cds","shared_cds","candidate_specific_cds",
    "reference_specific_cds","candidate_exon","reference_exon","candidate_specific_exon","reference_specific_exon"];
  const descriptors=["Candidate CDS","Comparator CDS","Shared CDS","Candidate only CDS","Comparator only CDS",
    "Candidate exons","Comparator exons","Candidate only exons","Comparator only exons"];
  const id=r=>[r.symbol,r.tx];
  const list=pairs=>pairs.map(([k,v])=>k+" = "+v).join(" | ");
  function layout(){
    return [
      {name:"Ranking",title:"Transcript ranking",freeze:4,columns:[
        integer("Rank"),...identity,score("Score"),integer("Study rank in set"),col("Rank gain",16,"signed"),
        score("Study score"),integer("Strict rank"),integer("Review rank"),integer("CDS top 20 rank"),
        measure("Testis TPM"),measure("Usage (%)"),measure("Max other usage (%)"),
        col("CDS comparison",35),integer("Peptide matches"),integer("Distinguishing within gene"),
        col("Sperm RNA"),col("Sperm protein"),measure("Sperm RNA TPM"),col("Review set"),
        col("Cell surface"),col("Secreted"),col("Membrane"),col("TM feature"),col("Small molecule"),
        col("Antibody"),col("Targeted degradation"),col("Reproductive evidence"),
        col("Ensembl gene ID",24),col("Protein ID",25),col("UniProt"),col("Gene name",105)
      ]},
      {name:"Settings",title:"Selection and scoring",freeze:2,columns:[
        col("Parameter",33),col("Active setting",54),col("Study default",20),col("Interpretation",104)
      ]},
      {name:"Contributions",title:"Points per candidate",freeze:3,columns:[
        ...identity,score("Total points"),score("Weighted transcript"),...model.geneKeys.map(k=>score(model.labels[k]))
      ]},
      {name:"Expression",title:"Transcript abundance and usage",freeze:3,columns:[
        ...identity,measure("Testis TPM"),measure("Max other TPM"),measure("Testis usage (%)"),
        measure("Max other usage (%)"),measure("Log2 usage ratio"),measure("Testis samples ≥1 TPM (%)"),
        integer("Usage rank"),integer("TPM rank"),measure("Gene testis TPM"),measure("Gene max other TPM"),
        measure("Log2 gene ratio"),col("MANE Select"),col("GENCODE Basic"),
        col("Leading tissues by transcript TPM",184),col("Leading tissues by usage (fraction)",184)
      ]},
      {name:"Structure",title:"Coding and exon intervals in base pairs",freeze:3,columns:[
        ...identity,col("Comparator ID",27),col("Selection rule",33),col("CDS comparison",34),
        ...descriptors.map(x=>integer(x)),col("Chromosome"),col("Strand"),integer("Start (GRCh38)"),
        integer("End (GRCh38)"),integer("Exon count")
      ]},
      {name:"Peptides",title:"PXD037531 peptide sequence matches",freeze:3,columns:[
        ...identity,col("Distinguishing within gene"),col("Peptide sequence",90),integer("Same-gene translations"),
        integer("Evidence rows"),col("Candidate protein ID",26),col("Matching same-gene transcripts",113)
      ]}
    ];
  }
  function settings(s) {
    const result=[
      ["Candidate set",s.name,"","All ranks are within the selected set, before filtering."],
      ["Candidates in set",s.size,"","The weights change the order within this fixed set."],
      ["Rows exported",s.items.length,"","All matching candidates across all pages."],
      ["Search",s.query||"All","","Search text matches any term."],
      ["Table order",s.order,"","Rank gain equals original rank in this set minus current rank."],
      ["Use localisation",s.location?"Yes":"No","Yes","When disabled, all location weights including the TM bonus are zero."],
      ...s.filters.map(([label,v])=>[label,v,"Any","Display and export filter."]),
      ["Fixed transcript points",65,65,"30 for parent-gene contrast, 20 for coding and 15 for expression."]
    ];
    const notes={mult:"Applied after rounding the transcript subtotal to four decimal places.",
      contrast:"Usage log2 ratio divided by 8 and capped at 1.",use:"Median within-gene share in testis (fraction).",
      tpm:"log2(1 + median testis TPM) divided by 8 and capped at 1.",detect:"Fraction of testis samples reaching 1 TPM.",
      usageRank:"(4 minus usage rank) / 3.",tpmRank:"Reciprocal of rank after capping rank at 99.",
      joint:"Sperm protein and at least one positive Open Targets modality.",
      fertility:"Counts once for HPO, pathogenic ClinVar evidence or selected literature.",
      tm:"Optional extra points for a UniProt transmembrane feature."};
    for(const group of model.groups) for(const [key,label,base] of group.controls){
      result.push([label,s.w[key],base,notes[key]||group.title+" indicator."]);
    }
    return [...result,
      ["Reference data","GTEx v11 and GENCODE v47","","Usage is reported as a percentage except in the leading tissue lists."],
      ["Sperm RNA","GSE40181, GSM987942","","Gene-level detection requires more than 0.1 TPM in one donor library."],
      ["Sperm protein","PXD037531","","Only this public proteome supplies sperm protein and peptide evidence."],
      ["Comparisons","Tables S4 and S6–S8","","Blank peptide counts mean unassessed. Only observed matches appear in Peptides."],
      ["Peptide specificity","Within gene","","A distinguishing match is unique among translations of one gene in GENCODE v47."],
      ["Scoring","Study tables T1 and S13","","This is a snapshot. Change weights in the explorer and export again to update ranks."],
      ["Ties","Weighted transcript, then IDs","","Weighted transcript points descending, then gene and transcript IDs ascending."]
    ];
  }
  function sheets(s){
    const data=layout().map(sheet=>({...sheet,rows:[]}));
    data[1].rows=settings(s);
    for(const a of s.items) {
      const r=a.r,c=r.comparison,t=id(r);
      data[0].rows.push([a.rank,...t,a.score,a.old,a.gain,r.original,r.strictRank,r.reviewRank,r.fig5,
        r.tpm,100*r.use,100*r.otherUse,model.type(r),r.peptides?.length??null,r.unique,
        yes(r.rna),yes(r.protein),r.spermTpm,yes(r.review),
        ...["surface","secreted","membrane"].map(k=>yes(r.assessed?r[k]:null)),yes(r.tm),
        ...["small","antibody","degradation"].map(k=>yes(r.ot?r[k]:null)),yes(r.fertility),r.id,r.protein_id,r.uniprot,r.name]);
      data[2].rows.push([...t,a.score,a.part,...model.geneKeys.map(k=>a.parts.evidence[k])]);
      data[3].rows.push([...t,r.tpm,r.other,100*r.use,100*r.otherUse,r.contrast,100*r.detect,r.usageRank,
        r.tpmRank,r.geneTpm,r.geneOther,r.geneContrast,yes(r.mane),yes(r.basic),list(r.tissues),list(r.usage)]);
      data[4].rows.push([...t,c?.tx??"",c?.reason??"",model.type(r),...lengthKeys.map(k=>c?.[k]??null),
        r.chr,r.strand,r.start,r.end,r.exons]);
      for(const [seq,n,count,refs] of r.peptides||[]) data[5].rows.push([...t,yes(n===1),seq,n,count,r.protein_id,refs.join(" | ")]);
    }
    return data;
  }
  function tsv(sheet){
    const cell=x=>{
      if(x==null)return "";
      if(typeof x==="number")return String(x);
      const clean=String(x).replace(/[\r\n\t]+/g," ");
      return /^[=+\-@]/.test(clean)&&clean.length>1?"'"+clean:clean;
    };
    const rows=[sheet.columns.map(c=>c.label),...sheet.rows];
    return rows.map(row=>row.map(cell).join("\t")).join("\n")+"\n";
  }
  return {layout,settings,sheets,tsv};
})(typeof module!=="undefined"?require("./model.js"):Tx);
if(typeof module!=="undefined")module.exports=Report;
