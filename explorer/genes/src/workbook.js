/* A snapshot export. The embedded workbooks supply Excel styles and page settings.
   All dynamic content is typed here. User-entered text is always an inline string. */
"use strict";
const Exporter = ((model)=>{
  const col = (label, width=19, type="text")=>({label,width,type});
  const flag = x=>x===null?"Unassessed":x?"Yes":"No";
  const field = (key, label, width, type) => ({...col(label,width,type),key});
  const tpm = (s,w=18)=>col(s,w,"tpm");
  const num = (s,w=16)=>col(s,w,"number");
  const int = (s,w=14)=>col(s,w,"integer");

  function layout(mode,labels) {
    const tx=mode==="transcripts";
    const transcriptId = tx?[col("Transcript ID",26)]:[];
    const identity=[col("Gene",24),...transcriptId];
    const exprHeader = tx
      ? [tpm("Testis TPM"),tpm("Highest other TPM",22),num("Testis usage",18),num("Max other usage",20),
         int("Usage rank"),num("Fraction ≥1 TPM",22),col("Top five tissues by transcript TPM",158),
         col("Top five tissues by usage",158)]
      : labels.map(name=>tpm(name,Math.max(17,name.length+6)));
    const points = model.controls(mode).map(([k,title])=>field(k,title,Math.max(16,title.length+6),"score"));
    const rank=[int("Rank",12),...identity,col("Score",15,"score"),int("Original rank",17),
      col("Rank gain",15,"signed"),col("Original score",18,"score"),tpm("Testis TPM"),
      tpm("Highest other TPM",22),...(tx?[num("Testis usage"),num("Max other usage",22)]:
        [col("Highest other tissue",56),num("Tau"),num("Log2 TPM ratio",20)]),
      tpm("Sperm RNA TPM",20),col("Sperm protein",18),col("TM feature",17),
      col("Membrane",16),col("Cell surface",17),col("Secreted",15),col("Protein class",22),
      col("Small molecule",20),col("Antibody",16),col("Degradation",17),col("OT record",16),
      ...(tx?[col("Fertility evidence",22),col("Review set"),col("CDS comparison",33),
        int("Peptide matches",21),int("Distinguishing peptides",28),col("Comparator",27),col("Protein ID",25)]
        :[col("Reproductive reference",28),col("Core",13),col("Strict",13),
          col("Tractable",16),col("Additional",16),col("Testis-enriched RNA",25)]),
      col("Ensembl gene ID",24),col("UniProt",18),col("Gene name",94)];
    return [
      {name:"Ranking",title:tx?"Ranked transcripts":"Ranked genes",columns:rank,freeze:tx?4:3},
      {name:"Settings",title:"Scoring and selection",columns:[col("Parameter",36),col("Active setting",53),
        col("Study default",22),col("Interpretation",112)],freeze:2},
      {name:"Contributions",title:"Points per component",columns:[...identity,col("Total points",18,"score"),...points],
        freeze:tx?3:2},
      {name:"Expression",title:tx?"Transcript abundance and usage":"Median gene expression by tissue (TPM)",
        columns:[...identity,col("Ensembl gene ID",24),...exprHeader],freeze:tx?4:3}
    ];
  }

  function settings({mode,cohortLabel,weights,useLocation,query,filters,order,count,total}) {
    const tx=mode==="transcripts";
    const rows=[
      ["Dataset",tx?"Transcripts":"Genes","","Public study cohorts. All ranks refer to the full selected set."],
      ["Candidate set",cohortLabel,"","The study cohort is fixed when weights change."],
      ["Set size",total,"","Before the search and display filters."],
      ["Rows exported",count,"","Includes all matches on every page."],
      ["Search",query||"All","","Multiple search terms are combined with OR."],
      ["Display order",order,"","Rank gain is the original position minus the new position."],
      ["Localisation points",useLocation?"On":"Off","On","When off, location weights and the extra TM bonus are zero."],
      ...filters.map(([label,value])=>[label,value,"Any","Display filter only. The full set defines rank."])
    ];
    for(const group of model.groups[mode]) {
      for (const [key,label,original] of group.controls) {
        let note = group.label;
        if (group.location) note = tx?"Add all supported locations.":"First matching location in the order shown, scaled by 3/8.";
        if (key==="tm_bonus") note="Optional, unscaled bonus for an explicit UniProt transmembrane feature.";
        if (group.label==="Protein class") note="One broad protein class, scaled by 3/8.";
        if (key==="tau") note="Weight × tau, bounded between 0 and 1.";
        if (key==="contrast") note="Weight × testis log2 contrast divided by 5, bounded between 0 and 1.";
        if (key==="joint") note="Protein detected and at least one Open Targets modality flagged.";
        if (key==="tx_score") note="Multiplier for the original transcript-only priority score.";
        rows.push([label,weights[key],original,note]);
      }
    }
    rows.push(["Ties",tx?"Transcript score, gene ID, transcript ID":"Gene symbol","","Secondary score descends. Identifiers sort alphabetically."],
      ["Expression","GTEx v11","","TPM denotes transcripts per million. "+(tx?"Usage is a fraction of gene RNA, from 0 to 1.":"Each of 68 tissue columns gives a median in TPM.")],
      ["Sperm RNA","GSE40181, GSM987942","","One processed donor library. RNA detection requires more than 0.1 TPM."],
      ["Sperm protein","PXD037531","","Gene-level detection from the public sperm proteome."],
      ["Protein evidence","UniProt and Open Targets (OT)","","TM means an explicit transmembrane feature. A negative flag indicates no positive annotation."],
      ["Study inputs",tx?"Public transcript tables S1 and S3":"Public gene table v2.0.0","",
       tx?"Blank peptide counts mean unassessed. Specificity applies within each gene in GENCODE v47.":
          "The gene reference combines HPO, ClinVar and selected literature."],
      ["Score scope","Exploratory prioritisation","","Rank and weights are a snapshot. Adjust the sliders in the app to generate a new ranking."]);
    if(tx) rows.push(["Missing evidence","Blank measurements","","The sperm measurements and localisation flags cover genes in the public gene table."]);
    return rows;
  }

  function report(state,profiles) {
    const {mode,items,weights}=state;
    const tx=mode==="transcripts";
    const sheets=layout(mode,profiles.labels);
    const keys=model.controls(mode).map(([key])=>key);
    const ranking=[], components=[], expression=[];
    for (const item of items) {
      const r=item.row;
      const identity=tx?[r.symbol,r.transcript]:[r.symbol];
      const loc=key=>tx&&!r.assessed?"Unassessed":flag(r[key]);
      ranking.push([item.rank,...identity,item.score,item.baseline,item.change,r.original_score,
        r.testis,r.other,...(tx?[r.usage,r.other_usage]:[r.other_tissue,r.tau,r.log2]),
        r.sperm, flag(r.protein),flag(r.tm),loc("membrane"),loc("surface"),loc("secreted"),model.titles[r.class],
        flag(r.small),flag(r.antibody),flag(r.degradation),flag(r.ot_record),
        ...(tx?[flag(r.evidence),flag(r.review),model.cds[r.cds],r.peptides,r.unique,r.comparator,r.translation]:
          [flag(r.reference),flag(r.core),flag(r.strict),flag(r.tractable),flag(r.additional),flag(r.enriched)]),
        r.id,r.uniprot,r.name]);
      const per=model.contributions(r,mode,weights);
      components.push([...identity,item.score,...keys.map(k=>per[k])]);
      expression.push([...identity,r.id,...(tx?[r.testis,r.other,r.usage,r.other_usage,r.usage_rank,r.detection,
        r.top_tissues,r.top_usage]:profiles.values[r.id])]);
    }
    const all=[ranking,settings({...state,count:items.length}),components,expression];
    return sheets.map((sheet,i)=>({...sheet,rows:all[i]}));
  }

  function letter(position) {
    let col="";
    while(position>0) {
      position--;
      col=String.fromCharCode(65+position%26)+col;
      position=Math.floor(position/26);
    }
    return col;
  }

  function xmlText(text) {
    return String(text).replace(/[\u0000-\u0008\u000b\u000c\u000e-\u001f]/g,"")
      .replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;");
  }

  /** Populate just the data rows of the preformatted Excel worksheet. */
  function populate(xml,sheet) {
    const doc = new DOMParser().parseFromString(xml,"application/xml");
    const table = doc.getElementsByTagNameNS("*","sheetData")[0];
    const rows = [...table.children];
    const styles = rows.filter(r=>Number(r.getAttribute("r"))>=6).slice(0,2).map(r=>{
      const map={};
      for(const cell of r.children) map[cell.getAttribute("r").replace(/\d+/g,"")]=cell.getAttribute("s")||"0";
      return map;
    });
    const end=letter(sheet.columns.length+1);
    const last=sheet.rows.length+5;
    const ref=`B5:${end}${last}`;
    for(const node of rows.filter(r=>Number(r.getAttribute("r"))>=6)) node.remove();
    const ns=doc.documentElement.namespaceURI;
    const prefix=table.prefix?table.prefix+":":"";
    const create=name=>doc.createElementNS(ns,prefix+name);
    const dims=doc.getElementsByTagNameNS("*","dimension")[0];
    if (dims) dims.setAttribute("ref",`A1:${end}${last}`);
    const view=doc.getElementsByTagNameNS("*","sheetView")[0];
    if (view) {
      for (const x of [...view.children]) if (["selection","pane"].includes(x.localName)) x.remove();
      const pane=create("pane");
      const initial=letter(sheet.freeze+1)+"6";
      for(const [name,val] of Object.entries({xSplit:sheet.freeze,ySplit:5,topLeftCell:initial,
        activePane:"bottomRight",state:"frozen"})) pane.setAttribute(name,String(val));
      view.prepend(pane);
    }
    const filterNode=create("autoFilter");
    filterNode.setAttribute("ref",ref);
    table.after(filterNode);
    const marker=doc.createComment("DATA_ROWS");
    table.append(marker);
    const [head,tail]=new XMLSerializer().serializeToString(doc).split("<!--DATA_ROWS-->");
    if (!tail || styles.length!==2) throw new Error("Workbook template is incomplete.");
    // Use unprefixed children in an explicit namespace, independent of template prefixes.
    const colNames=sheet.columns.map((_,i)=>letter(i+2));
    const total=sheet.columns.findIndex(c=>c.label==="Total points");
    const parts=[head];
    for (const [i,values] of sheet.rows.entries()) {
      if (values.length!==colNames.length) throw new Error("Unexpected export column count.");
      const row=i+6;
      const style=styles[i%2];
      const cells=values.map((value,index)=>{
        const address=colNames[index]+row;
        const tag=`<c r="${address}" s="${style[colNames[index]]||0}"`;
        if (value===null || value==="") return tag+"/>";
        if (value===undefined) throw new Error("Missing export field "+address);
        if (typeof value==="number") {
          if(!Number.isFinite(value)) throw new Error("Invalid number in export.");
          const formula=index===total?`<f>ROUND(SUM(${colNames[index+1]}${row}:${end}${row}),6)</f>`:"";
          return tag+`>${formula}<v>${value}</v></c>`;
        }
        return tag+` t="inlineStr"><is><t xml:space="preserve">${xmlText(value)}</t></is></c>`;
      });
      const height=sheet.name==="Settings"?Math.min(400,Math.max(16,16*Math.ceil(String(values[1]).length/45),16*Math.ceil(String(values[3]).length/92))):14;
      parts.push(`<row xmlns="${ns}" r="${row}" ht="${height}" customHeight="1">${cells.join("")}</row>`);
    }
    parts.push(tail);
    return parts.join("");
  }

  const crcTable=Array.from({length:256},(_,n)=>{
    let crc=n;
    for(let bit=0;bit<8;bit++) crc=crc&1 ? (crc>>>1)^0xedb88320 : crc>>>1;
    return crc>>>0;
  });
  function crc32(data) {
    let crc=0xffffffff;
    for (const byte of data) crc=crcTable[(crc^byte)&255]^(crc>>>8);
    return (crc^0xffffffff)>>>0;
  }
  function encodeHeader(values) {
    const data=new Uint8Array(values.reduce((len,[n])=>len+n,0));
    const view=new DataView(data.buffer);
    let offset=0;
    for(const [size,value] of values) {
      if(size===2) view.setUint16(offset,value,true);
      else view.setUint32(offset,value,true);
      offset+=size;
    }
    return data;
  }

  /** ZIP32 with optional browser-native raw DEFLATE and a stored fallback. */
  async function archive(files) {
    const chunks=[],central=[];
    let cursor=0;
    const encoder=new TextEncoder();
    for(const [name,contents] of Object.entries(files)) {
      const path=encoder.encode(name);
      const raw=encoder.encode(contents);
      let data=raw,method=0;
      if(typeof CompressionStream!=="undefined" && raw.length>200) {
        try {
          const stream=new Blob([raw]).stream().pipeThrough(new CompressionStream("deflate-raw"));
          data=new Uint8Array(await new Response(stream).arrayBuffer());
          method=8;
        } catch { data=raw; }
      }
      const common=[[2,20],[2,0x800],[2,method],[2,0],[2,33],[4,crc32(raw)],[4,data.length],
        [4,raw.length],[2,path.length],[2,0]];
      const local=encodeHeader([[4,0x04034b50],...common]);
      chunks.push(local,path,data);
      central.push(encodeHeader([[4,0x02014b50],[2,20],...common,[2,0],[2,0],[2,0],[4,0],[4,cursor]]),path);
      cursor+=local.length+path.length+data.length;
    }
    const length=central.reduce((n,block)=>n+block.length,0);
    const entries=central.length/2;
    const end=encodeHeader([[4,0x06054b50],[2,0],[2,0],[2,entries],[2,entries],[4,length],[4,cursor],[2,0]]);
    return new Blob([...chunks,...central,end],{type:"application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"});
  }

  async function make(state,profiles,templates) {
    const files={...templates[state.mode]};
    const sheets=report(state,profiles);
    for(const [i,sheet] of sheets.entries()) {
      const path=`xl/worksheets/sheet${i+1}.xml`;
      files[path]=populate(files[path],sheet);
    }
    return archive(files);
  }
  return {layout,settings,report,letter,xmlText,populate,crc32,encodeHeader,archive,make};
})(typeof module!=="undefined"?require("./model.js"):Model);
if(typeof module!=="undefined") module.exports=Exporter;
