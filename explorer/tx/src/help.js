"use strict";
/* Help is local, including the worked examples. Only the source links go online. */
const Guide = (() => {
  const topics = [
    ["start","Start here","What can I learn from a transcript?"],
    ["sets","Candidate sets","How did we get from 371 to 198?"],
    ["usage","Expression and usage","How much RNA, and what share of the gene?"],
    ["evidence","Sperm evidence","What was detected in sperm?"],
    ["structure","Coding intervals","Which parts of the transcripts encode protein?"],
    ["peptides","Peptide matches","Can a peptide distinguish one translation?"],
    ["score","Scoring and ranks","How much weight should each observation carry?"],
    ["filters","Filters and downloads","How do I keep a record of my choices?"],
    ["sources","Sources and terms","Where do the data come from?"]
  ];
  const example=(gene,tab,caption)=>`<button class="border" data-example="${gene}" data-view="${tab}">${caption||gene} ↗</button>`;
  const nextLink=(key,text)=>`<button class="text" data-help="${key}">${text} →</button>`;
  const body = {
    start:`<p>A gene can be active in many tissues, yet one of its transcripts can account for a much larger share of the gene’s RNA in the testis. This explorer lets you follow that observation from the RNA measurements to the predicted protein and any matching sperm peptides.</p>
      <h4>Try a worked example</h4>
      <ol><li>Open <b>PPP1CC</b>. Its selected transcript accounts for about 59% of the gene’s RNA in the testis. The largest median share in any other tissue is about 7%.</li>
      <li>Choose <b>Structure</b> to compare its coding intervals with those of a second PPP1CC transcript. The two use 943 of the same genomic bases for coding.</li>
      <li>Under <b>Peptides</b>, find <code>VASGLNPSIQK</code>. Among the annotated PPP1CC translations, only the selected one contains this sequence.</li>
      <li>Use <b>Evidence</b> to see why this gene entered the review set. <b>Score</b> shows which observations earned points.</li></ol>
      <div class="examples">${example("PPP1CC","profile","Open PPP1CC")}${example("PRDX4","peptides","Five matches in PRDX4")}${example("ERICH6B","structure","A missing comparison")}</div>
      <p class="note">Examples return you to <b>All strict</b> and clear the search and filters. Your weights stay in place.</p>
      <h4>Explore your own question</h4>
      <p>Select a set across the top. Hover over a point for its values and select it to open the transcript. You can also select a table row with Enter. Where points overlap, search by gene or transcript ID to see each record separately.</p>
      <p>Choose <b>Score weights</b> to try a different ranking. For the candidates shown in CDS top 20, choose <b>CDS top 20</b> above the table. Use <b>Export Excel</b> to save the results with the settings you used.</p>`,
    sets:`<p>The screen retained one representative per gene for 4,458 genes. This file covers the <b>371 strict protein-coding representatives</b> from that screen. The numbers across the top are the original study counts. The sets overlap.</p>
      <h4>Which transcripts passed the strict screen?</h4>
      <p>Each transcript had an annotated coding sequence, a median testis abundance of at least 1 TPM and at least 1 TPM in 20% or more of testis samples. It ranked in the top three transcripts of its gene for median usage in testis.</p>
      <p>Usage was highest in testis, reached at least 25% there and was at least twice the highest median usage elsewhere. The parent gene’s testis median was no more than twice its highest median in another tissue. This last condition identifies transcripts that a screen for strong gene-level enrichment would miss.</p>
      <h4>Which genes had sperm evidence?</h4>
      <p><b>207</b> had sperm RNA or protein evidence. Of these, <b>198</b> had at least one Open Targets flag or a qualifying localisation annotation. These 198 formed the review set. The other nine are still available under <b>Sperm evidence</b>.</p>
      <h4>Two separate comparisons within the review set</h4>
      <p><b>Different CDS</b> shows 159 candidates with different coding intervals from a second transcript. <b>Peptide matches</b> shows 143 with at least one matching sequence, including eight under <b>Distinguishing</b>. A transcript can belong to either or both groups.</p>
      <p class="note">Changing the score reorders the selected set. Filtering narrows the rows you see. Neither step repeats the original GTEx screen or changes the representative chosen for a gene.</p>`,
    usage:`<p><b>Abundance</b> measures how much of a transcript is present. TPM means transcripts per million. <b>Usage</b> measures that transcript’s share of its own gene’s RNA.</p>
      <p class="note">For example, a transcript at 6 TPM out of 10 TPM for its gene has 60% usage. In another tissue, it could reach 10 TPM out of 100 TPM. Its abundance is higher there, but its usage is only 10%.</p>
      <h4>Reading the plots</h4>
      <ul><li><b>Usage</b> compares the median share in testis with the largest median share in another tissue. The dashed line marks twofold preference.</li>
      <li><b>Abundance</b> uses the same comparison for transcript TPM. Both axes use log₁₀(TPM + 1). Points below the line have greater abundance elsewhere.</li>
      <li><b>Gene vs transcript</b> compares the whole gene’s testis preference on the horizontal axis with the transcript’s usage preference on the vertical axis. Both are log₂ ratios. A value of 1 means twofold, 2 means fourfold, and 0 means equal.</li></ul>
      <h4>Why do the numbers sometimes look different?</h4>
      <p>The analysis calculated each sample’s usage before taking the tissue median. Dividing the two displayed TPM medians need not give the same result. The highest other tissue can also differ for abundance and usage.</p>
      <p>The study added 10⁻⁸ to both sides of a ratio before taking the logarithm. Near-zero usage outside testis can give a very large contrast. In the score, the contrast term stops increasing at 8 on the log₂ scale.</p>
      <p>Table T1 provides the five leading tissues separately for abundance and usage. The explorer shows those summaries alongside testis. Whole-gene tissue profiles cannot fill gaps in transcript measurements.</p>
      <div class="examples">${example("PPP1CC","profile")}</div>`,
    evidence:`<p>GTEx measures RNA in tissue. The sperm evidence comes from two separate public datasets. Both sperm calls refer to a gene, so each can support a candidate without identifying its precise transcript.</p>
      <h4>Sperm RNA and protein</h4>
      <p>The RNA call requires <b>more than 0.1 TPM</b> in one processed donor library, GSM987942 in GSE40181. The protein call comes from <b>PXD037531</b>. In the review set, 54 genes had RNA only, 66 had protein only and 78 had both.</p>
      <h4>Tractability and location</h4>
      <p>Open Targets records evidence relevant to small molecules, antibodies and targeted protein degradation. Any positive flag qualifies. A database entry with no positive flag does not qualify on its own.</p>
      <p>UniProt annotations describe the parent gene’s protein product. A general membrane annotation can come from a localisation description or keyword. <b>TM</b> is an explicit transmembrane feature. Neither establishes that a binding site is exposed on an intact sperm cell or retained by this isoform.</p>
      <p><b>Unassessed</b> means the relevant comparison or annotation was unavailable. A measured zero or an absent flag is shown separately. Failure to detect a protein in one dataset cannot rule out its presence.</p>
      <h4>What if location is irrelevant to my experiment?</h4>
      <p>Choose <b>Sperm evidence</b> and switch off <b>Use localisation</b> under <b>Score weights</b>. This includes all 207 genes with sperm support, regardless of their target annotations. Keeping <b>Review set</b> selected preserves the original 198 for a direct comparison.</p>
      <p>To check how much the shortlist depends on localisation, select <b>CDS top 20</b>, then choose <b>No localisation points</b>. Eighteen of the original top 20 stay in the top 20 among the 159 candidates with coding differences. Stars mark the original 20.</p>`,
    structure:`<p>A gene can make several transcripts. To examine what changed, we compared the genomic bases annotated as coding in the selected transcript with those of another transcript from the same gene. We call the second transcript the <b>comparator</b>.</p>
      <p>The comparator was chosen using reference annotations, beginning with MANE Select. Where the candidate itself was selected, the analysis looked for another transcript with the longest coding sequence. The comparator need not be the most abundant form in other tissues.</p>
      <h4>How to read the comparison</h4>
      <p><b>CDS</b> means coding sequence. The length bars count shared bases and bases found in only one CDS. They summarise lengths. The four gene diagrams show actual genomic positions, with each transcript drawn along the same axis.</p>
      <ul><li><b>Partial overlap (75)</b> means both transcripts have some coding bases of their own.</li>
      <li><b>Subset (70)</b> means the comparator contains every candidate coding base and some additional ones.</li>
      <li><b>Superset (14)</b> means the candidate contains every comparator coding base and some additional ones.</li>
      <li><b>Same CDS (38)</b> means the coding positions agree but exon or untranslated-region (UTR) structure differs.</li></ul>
      <p>For <b>ERICH6B</b>, the selection rule returned the same transcript twice. This leaves 197 distinct comparisons among 198 candidates. A change in coding positions alone cannot tell us the precise change in amino acid sequence.</p>
      <h4>Examine the four models from the gene model panel</h4><div class="examples">${["PPP1CC","NDRG3","NXT2","PRDX4"].map(g=>example(g,"structure")).join("")}</div>`,
    peptides:`<p>The study searched the predicted GENCODE v47 protein sequence of each review candidate for peptide strings reported in the public PXD037531 sperm proteome. It then checked the other annotated translations of the same gene.</p>
      <h4>Shared or distinguishing?</h4>
      <p>A <b>shared</b> sequence is compatible with several translations. A <b>distinguishing</b> sequence occurs only in the candidate among the annotated translations of its own gene. It may also occur in a different gene, an unannotated isoform or a variant.</p>
      <p>There were 1,857 candidate–peptide matches across 143 candidates. Sixteen matches distinguished eight candidates within their genes. Some of these strings overlap, so counting them as independent observations would overstate the evidence.</p>
      <p class="note"><b>PRDX4</b> illustrates the distinction. All five distinguishing sequences also occur in a longer human prediction. The selected annotation is incomplete at its 3′ end. These matches leave the full protein length unresolved.</p>
      <p>Repeated identical sequences were counted once per candidate. Sequences shorter than seven amino acids were excluded. The matching treated leucine and isoleucine as distinct. The original spectra and identification confidence were not reassessed. These matches are leads for further study and contribute no points to the ranking.</p>
      <p>The detailed list shows the number of annotated same-gene translations containing each string and the number of deposited evidence rows. A zero count means the comparison was performed. A dash means it was outside the review set.</p>
      <div class="examples">${example("PRDX4","peptides")}${example("NXT2","peptides")}</div>`,
    score:`<p>Rank 1 has the highest score. Sorting a column changes the order on screen. Use <b>Show top hit</b> or <b>Show best match</b> to return to the strongest match under your active filters. Select <b>Compare scores</b> to see which features separate two candidates and save their points as a TSV file.</p>
      <p>We add a transcript score and a gene evidence score. The first describes the testis-preferred transcript. The second describes its parent gene. The combined score helps order candidates for follow-up. It is not a probability.</p>
      <p>Choose the <b>?</b> beside a slider or a term on the <b>Score</b> tab. You can compare the study and current weights and see what the selected transcript earns. Transcript components are shown before the multiplier. Press Escape or click elsewhere to close the explanation.</p>
      <h4>Transcript points at the study settings</h4>
      <p>All strict candidates start with 65 points for meeting the parent-gene (30), coding (20) and expression (15) requirements. This constant has no effect on their order.</p>
      <ul><li>Usage contrast contributes up to 12 points, using the log₂ ratio capped at 8 and divided by 8. Testis usage contributes up to 12, proportional to its fraction.</li>
      <li>Abundance contributes up to 10 using log₂(1 + TPM), capped at 8 and divided by 8. The fraction of testis samples reaching 1 TPM contributes up to 7.</li>
      <li>First place for usage adds 8. The usage rank adds 5 × (4 − rank) / 3. Abundance rank adds 2 divided by the rank, with the rank capped at 99.</li>
      <li>A non-MANE alternative receives 4 points, MANE Select receives 1 and GENCODE Basic adds 2. MANE Select identifies a representative reference transcript. GENCODE Basic is a separate annotation tag.</li></ul>
      <p>The <b>Transcript score ×</b> slider scales this entire subtotal. Its default is 1. A value of zero lets gene-level evidence determine the order.</p>
      <h4>Gene evidence points</h4>
      <p>Sperm RNA adds 3, protein adds 4 and reproductive evidence adds 3 once. Small-molecule, antibody and degradation flags add 4, 3 and 3. Protein detection together with any positive modality adds 5. Adjust this joint weight separately if you wish to remove that contribution.</p>
      <p>Cell-surface, secreted and membrane annotations add 3, 2 and 2 independently. The optional explicit TM bonus starts at zero. Increasing it can reward overlapping evidence. Switching off localisation removes all four terms.</p>
      <p>We round the transcript subtotal to four decimal places before applying its multiplier. Ties use the weighted transcript contribution and then ascending Ensembl gene and transcript IDs. At study defaults this reproduces Table T1. A positive rank gain means a move closer to first place.</p>
      <p><b>CDS top 20</b> starts with all 159 coding differences. The paper’s top 20 are marked in the table so that you can see which remain when the weights change. Coding differences and peptide counts earn no points.</p>`,
    filters:`<p>The candidate set controls who is ranked. Filters control which of those ranks appear on screen and in the downloads. If you see a list starting at rank 27, the first 26 candidates fall outside your filters.</p>
      <ul><li>Search for part of a symbol, Ensembl ID, UniProt accession, gene name or peptide string. Separate terms with spaces or commas to match any term. Searches ignore case. The search checks the recorded peptide strings, not entire protein sequences.</li>
      <li>Use <b>Filters</b> to combine expression, usage, location, protein detection and comparison criteria. The sperm RNA filter uses a strict greater-than threshold. Minimum expression and percentage filters include the stated value.</li>
      <li>Click a column heading to sort the table. Sorting leaves the calculated ranks unchanged. Select <b>Find</b> to locate the highlighted transcript.</li>
      <li><b>Excel</b> saves every matching candidate across all pages, together with the settings, score components, expression measurements, comparison lengths and peptide records. <b>TSV</b> exports the ranked table. The plot button saves an editable SVG.</li>
      <li>Use <b>Reset</b> in the scoring panel to restore the study weights. <b>Clear filters</b> clears the search and filters. Selecting a set clears the search and filters but preserves your weights. Reopening the file restores all defaults.</li></ul>
      <p class="note">The workbook records the settings at export. Change the sliders in the explorer and export a second workbook to compare two scenarios.</p>`,
    sources:`<p>The file includes the public transcript study tables and the four gene diagrams. All calculations and downloads run locally. Only the optional source links below require internet access.</p>
      <h4>Study tables</h4>
      <p><b>T1</b> supplies transcript expression, usage, ranks and gene evidence. <b>T4</b> contains the interval comparisons. <b>S6–S8</b> supply peptide totals, matches and the within-gene subset. <b>T13</b> identifies the original top 20 in CDS top 20. the gene model panel supplies the example gene models.</p>
      <p><a href="https://www.gtexportal.org/home/downloads/adult-gtex/overview" target="_blank" rel="noopener noreferrer">GTEx v11</a> provided adult tissue expression. <a href="https://www.gencodegenes.org/human/release_47.html" target="_blank" rel="noopener noreferrer">GENCODE v47</a> supplied the GRCh38 transcript, exon, coding and translation annotations. Coordinates are in base pairs (bp).</p>
      <p>Sperm RNA comes from <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM987942" target="_blank" rel="noopener noreferrer">GSM987942 in GSE40181</a>. The only sperm proteome is <a href="https://www.ebi.ac.uk/pride/archive/projects/PXD037531" target="_blank" rel="noopener noreferrer">PXD037531</a>.</p>
      <p>The reproductive evidence flag combines HPO associations, pathogenic or likely pathogenic ClinVar records and selected literature. The study used UniProt localisation and Open Targets annotations. The extra TM feature and gene descriptions come from the companion public gene table.</p>
      <h4>Useful abbreviations</h4>
      <p>ENSG identifies a gene, ENST a transcript and ENSP its predicted protein. A suffix after a dot identifies the record version. CDS means coding sequence, UTR means untranslated region, and TPM means transcripts per million. A dash indicates an unavailable measurement.</p>`
  };
  function render(key) {
    const i=topics.findIndex(t=>t[0]===key);
    if(i<0)throw Error("Unknown help topic");
    return `<div class="guide"><nav aria-label="Guide topics">${topics.map(([id,title])=>
      `<button data-help="${id}" aria-pressed="${id===key}">${title}</button>`).join("")}</nav>
      <article class="article"><h3>${topics[i][2]}</h3>${body[key]}
      <div class="helpnav">${i?`<button class="text" data-help="${topics[i-1][0]}">← Previous</button>`:"<span></span>"}${i<topics.length-1?nextLink(topics[i+1][0],topics[i+1][1]):'<button class="text" data-close>Return to explorer</button>'}</div></article></div>`;
  }
  return {topics,render};
})();
if(typeof module!=="undefined")module.exports=Guide;
