"use strict";
const Exporter = (()=>{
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
      const height=sheet.name==="Settings"?Math.min(400,Math.max(16,16*Math.ceil(String(values[1]).length/45),16*Math.ceil(String(values[3]).length/92))):sheet.name==="Peptides"?Math.min(400,16*Math.ceil(String(values[7]).length/85)):14;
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

  async function make(sheets,template){
    const files={...template};
    for (const [i,sheet] of sheets.entries()){
      const path="xl/worksheets/sheet"+(i+1)+".xml";
      files[path]=populate(files[path],sheet);
    }
    return archive(files);
  }
  return {letter,xmlText,crc32,encodeHeader,archive,make,populate};
})();
if(typeof module!=="undefined")module.exports=Exporter;
