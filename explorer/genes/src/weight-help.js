"use strict";
/**
 * Explanations shared by the two offline explorers. The host provides the
 * current weights and the actual contributions from its own scoring model.
 * No scores or candidate memberships are calculated by this module.
 */
const WeightHelp = (() => {
  const locationKeys = ["surface", "secreted", "membrane", "tm"];
  const targets = ["small", "antibody", "degradation"];
  const descriptions = {
    surface: "This favours proteins with a UniProt annotation suggesting they may be on the cell surface. You would still need to check whether they are exposed on intact sperm.",
    secreted: "This favours proteins that UniProt identifies as secreted. Cells may release these proteins into their surroundings. Whether sperm release them is a separate question.",
    membrane: "This favours proteins associated with a membrane according to UniProt. That includes internal membranes and proteins that attach to a membrane without crossing it.",
    tm: "A transmembrane (TM) segment crosses a membrane. This bonus requires an explicit UniProt TM feature. A protein can have several such segments and still earn the bonus only once.",
    small: "This favours proteins with Open Targets evidence that a small molecule could bind to them or alter their activity.",
    antibody: "This favours proteins flagged by Open Targets as potential antibody targets. The annotation alone cannot tell you whether an antibody could reach the protein on sperm.",
    degradation: "This favours proteins that Open Targets flags for targeted degradation. The idea is to make a cell break down a chosen protein.",
    channel: "This group includes ion channels, transporters and receptors, including G protein-coupled receptors. Increase the weight to favour proteins that move substances or receive signals.",
    enzyme: "This favours proteins classified as enzymes, which catalyse chemical reactions. Raise the weight if you are interested in changing or measuring enzyme activity.",
    tau: "Tau (τ) measures how concentrated a gene’s expression is across tissues. A value near 0 means similar expression across tissues. A value near 1 means expression is concentrated in very few tissues.",
    geneContrast: "This compares the gene’s median RNA abundance in testis with its highest median abundance in any other GTEx tissue.",
    rna: "A gene counts as detected if its RNA exceeded 0.1 transcripts per million (TPM) in the single processed sperm sample from GSE40181.",
    protein: "This favours genes with protein evidence in the public human sperm proteome PXD037531. The number of peptides makes no difference to this weight.",
    fertility: "This favours genes linked to reproduction through the Human Phenotype Ontology, a pathogenic or likely pathogenic ClinVar record, or a selected publication.",
    joint: "Does the gene have both sperm protein evidence in PXD037531 and at least one Open Targets flag for small molecules, antibodies or targeted degradation?",
    tx_score: "This scales the paper’s original transcript score, which combines the transcript’s share of the gene’s RNA, its abundance and detection in testis, and its annotation.",
    mult: "This scales all transcript points together, including the 65 starting points. The separate points for the parent gene stay the same.",
    usageContrast: "Usage is the share of a gene’s RNA that comes from one transcript. This compares its median share in testis with its highest median share in any other tissue.",
    use: "What share of this gene’s RNA comes from the selected transcript in testis? The study calculated that share in each sample, then took the median across testis samples.",
    tpm: "How much RNA comes from this transcript in testis? GTEx measures abundance in transcripts per million (TPM). This term uses the median across testis samples.",
    detect: "How consistently did GTEx detect this transcript in testis? This is the percentage of testis samples in which it reached at least 1 transcript per million (TPM).",
    first: "Does this transcript account for the largest median share of its gene’s RNA in testis? Raise this weight to favour the top transcript from each gene.",
    usageRank: "Where does this transcript rank by median share of its gene’s RNA in testis? The comparison is with other transcripts from the same gene.",
    tpmRank: "Where does this transcript rank by median abundance in testis, measured in transcripts per million (TPM)? The comparison is with other transcripts from its gene.",
    alternative: "This favours transcripts without the MANE Select tag. They may be alternatives to the gene’s reference transcript, or the gene may have no MANE Select transcript.",
    basic: "This favours transcripts in GENCODE Basic, a subset of representative transcript annotations.",
    mane: "MANE Select identifies a representative transcript agreed by RefSeq and Ensembl. A higher weight favours that reference, even if another form is more common in testis.",
    fixed: "All 371 strict candidates passed the same screening criteria. Each starts with 30 points for the parent-gene comparison, 20 for a coding transcript and 15 for expression."
  };

  const rules = {
    tm: "The full weight is added on top of other location points. It starts at zero. A TM segment is never required for inclusion.",
    tau: "Points equal the weight times τ. At weight 5, a τ of 0.8 earns 4 points. Check Testis preference to see whether testis is the favoured tissue.",
    geneContrast: "Each doubling earns one fifth of the weight, up to the full weight at 32-fold. Equal or lower expression in testis earns zero.",
    fertility: "One or more sources earn the full weight once. This evidence concerns the gene and may relate to a different transcript.",
    joint: "The combination earns this bonus once. It still counts if you set individual protein or Open Targets weights to zero. Set this slider to zero to remove the bonus.",
    tx_score: "A multiplier of 1 keeps the original score and 0.5 halves it. At 0 only gene points count towards the total. The original transcript score still breaks ties.",
    mult: "A multiplier of 1 keeps the subtotal, 0.5 halves it and 0 removes it. At 0, only gene evidence contributes to the score.",
    usageContrast: "For example, 40% in testis versus 10% in the next highest tissue is a fourfold difference, or two doublings. Each doubling earns one eighth of the weight, up to the full weight. At weight 12, this example earns 3 points.",
    use: "Points rise in proportion to the share. At weight 12, a 50% share earns 6 points. Usage contrast separately compares that share with other tissues.",
    tpm: "The score uses log₂(1 + TPM) divided by 8, capped at 1, then multiplied by the weight. At 15 TPM the transcript earns half the weight. At 255 TPM it earns all of it.",
    detect: "At weight 7, detection in 80% of samples earns 5.6 points. This measures consistency across testis samples. Sperm RNA detection is scored separately.",
    first: "First place earns the full weight. Second and third earn zero here. The separate usage rank bonus can also reward first place.",
    usageRank: "First earns the full weight, second earns two thirds and third earns one third. The First by usage bonus is added separately.",
    tpmRank: "Divide the weight by the rank. At weight 2, first earns 2 points, second earns 1 and fourth earns 0.5. Ranks above 99 are treated as 99.",
    alternative: "The full weight applies when the MANE Select flag is absent. The MANE Select and alternative bonuses cannot both apply.",
    basic: "A Basic tag earns the full weight and can count alongside the MANE setting. The tag provides no direct evidence of expression in sperm.",
    mane: "The full weight applies to MANE Select transcripts. A transcript can also receive the GENCODE Basic bonus.",
    fixed: "These points are fixed. The transcript multiplier scales them equally for every candidate, so they cannot change the order."
  };

  /** Return the definition for the exact scoring scheme used by the caller. */
  function explain({mode, key}) {
    if (!["genes", "transcripts", "isoforms"].includes(mode)) throw Error("Unknown scoring scheme");
    const genes = mode === "genes";
    if (key === "location") {
      return [
        "This switch controls all four location weights. Turning it off removes their points. Your slider settings return when you switch it back on.",
        genes ? "The same genes remain in the list. Protein class and Open Targets points still apply." :
          "The review set still contains the same 198 candidates. To include all 207 genes with sperm support, choose " +
          (mode === "isoforms" ? "Sperm evidence." : "Any sperm evidence.")
      ];
    }
    const name = key === "contrast" ? (genes ? "geneContrast" : "usageContrast") :
      key === "tm_bonus" ? "tm" : key === "evidence" ? "fertility" : key;
    if (!Object.hasOwn(descriptions, name)) throw Error("Missing weight description for " + key);
    let rule = rules[name];
    if (locationKeys.includes(name) && name !== "tm") {
      if (genes) {
        rule = {
          surface: "This flag takes priority over Secreted and Membrane, even at weight zero. It earns 3/8 of the weight. A weight of 5 earns 1.875 points.",
          secreted: "This earns 3/8 of the weight only when Cell surface is absent. It takes priority over Membrane, even at weight zero. A weight of 4 earns 1.5 points.",
          membrane: "This earns 3/8 of the weight only when both Cell surface and Secreted are absent. A weight of 2 earns 0.75 points. The extra TM bonus is separate."
        }[name];
      } else {
        rule = "This gene-level flag earns the full weight alongside any other location flags. The selected transcript may encode a different protein form.";
      }
    }
    if (targets.includes(name)) {
      rule = genes ? "A positive flag earns the full weight once. Each of the three Open Targets flags can contribute separately." :
        "This gene-level flag earns the full weight once. Even at zero weight, the flag can still qualify the gene for the separate protein and modality bonus.";
    }
    if (name === "channel" || name === "enzyme") {
      rule = "The assigned class earns 3/8 of the weight. A weight of 4 earns 1.5 points. This still counts when localisation is switched off.";
    }
    if (name === "rna" || name === "protein") {
      rule = genes ? "Detection earns the full weight once. Every core gene qualifies, so changing this weight can reorder a broader set such as All sperm genes, but leaves the core order unchanged." :
        "Detection earns the full weight once for the parent gene. It cannot identify which transcript was present." +
        (name === "protein" ? " The joint Open Targets bonus has its own weight." : "");
    }
    if (!rule) throw Error("Missing scoring rule for " + key);
    return [descriptions[name], rule];
  }

  const number = value => value.toLocaleString("en-GB", {maximumFractionDigits: 5});
  const percent = value => value > 0 && value < .0001 ? "<0.01%" :
    (100 * value).toLocaleString("en-GB", {maximumFractionDigits: 2}) + "%";
  const safe = value => String(value).replaceAll("&", "&amp;").replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;").replaceAll('"', "&quot;").replaceAll("'", "&#39;");

  /** Give a measurement or an explanation for a missing or suppressed term. */
  function evidence({key, record: r, mode, weights, location, transcriptKeys = []}) {
    const gene = mode === "genes";
    if (key === "location" || !r) return "";
    const field = key === "tm_bonus" ? "tm" : key;
    if (locationKeys.includes(field)) {
      if (!location) return "Localisation is off. All four location weights are currently zero.";
      if (r.assessed === false || r[field] == null) return "Localisation was unassessed for this gene.";
      if (gene && field !== "tm" && r[field]) {
        const first = ["surface", "secreted", "membrane"].find(k => r[k]);
        if (first !== field) return (first === "surface" ? "Cell surface" : "Secreted") + " takes priority for this gene.";
      }
      return r[field] ? "This annotation is present." : "No matching annotation was recorded.";
    }
    if (targets.includes(key) && (r.ot_record === false || r.ot === false)) {
      return "No Open Targets record was available for this gene.";
    }
    if (key === "joint") {
      const flagged = targets.some(k => r[k]);
      if (r.protein && flagged) return "Both conditions are met.";
      if (r.protein) return "No qualifying Open Targets flag was recorded.";
      return "No sperm protein detection was recorded for this gene.";
    }
    if (key === "rna") {
      const value = mode === "isoforms" ? r.spermTpm : r.sperm;
      return value == null ? "No sperm RNA measurement was recorded." : "Sperm RNA · " + number(value) + " TPM";
    }
    if (key === "protein") return r.protein ? "Protein detected in PXD037531." : "No protein detection recorded in PXD037531.";
    if (key === "enzyme" || key === "channel") {
      const label = {unknown:"unclassified", GPCR:"G protein-coupled receptor"}[r.class] || r.class?.replaceAll("_", " ");
      return "Assigned class · " + (label || "unassessed");
    }
    if (key === "tau") return "Tissue specificity · τ = " + number(r.tau);
    if (key === "contrast" && gene) return "Testis " + number(r.testis) + " TPM · Highest elsewhere " + number(r.other) + " TPM";
    if (key === "tx_score") return "Original transcript score · " + number(r.tx_score);
    if (transcriptKeys.includes(key) && weights.mult === 0) return "The multiplier is zero, so this subtotal adds no points to the final score.";
    if (key === "contrast") return "Testis " + percent(r.use) + " · Highest elsewhere " + percent(r.otherUse) +
      (r.otherUse < 0.0001 ? ". Near-zero usage elsewhere can give a large contrast." : "");
    if (key === "use") return "Median share in testis · " + percent(r.use);
    if (key === "detect") return "Samples reaching 1 TPM · " + percent(r.detect);
    if (key === "tpm") return "Median abundance in testis · " + number(r.tpm) + " TPM";
    if (key === "first" || key === "usageRank") return "Usage rank within the gene · " + r.usageRank;
    if (key === "tpmRank") return "Abundance rank within the gene · " + r.tpmRank;
    if (key === "mult" || key === "fixed") return "Transcript multiplier · ×" + number(weights.mult);
    if (key === "alternative" || key === "mane") return r.mane ? "MANE Select transcript." : "No MANE Select tag for this transcript.";
    if (key === "basic") return r.basic ? "GENCODE Basic tag present." : "No GENCODE Basic tag recorded.";
    if (key === "evidence" || key === "fertility") return r[key] ? "Reproductive evidence recorded." : "No qualifying reproductive evidence recorded.";
    return "";
  }

  /** Format study settings and live points using the host's scoring precision. */
  function details(context) {
    const {mode, key, controls, weights, location, record, points, transcriptKeys = []} = context;
    const [meaning, rule] = explain({mode, key});
    const control = controls.find(c => c[0] === key);
    let title, setting, base;
    if (key === "location") {
      title = "Use localisation";
      setting = location ? "On" : "Off";
      base = "On";
    } else if (key === "fixed") {
      title = "Strict criteria";
      setting = base = "65";
    } else {
      if (!control) throw Error("Weight is unavailable in this view: " + key);
      title = control[1];
      const prefix = key === "mult" || key === "tx_score" ? "×" : "";
      setting = prefix + number(weights[key]);
      base = prefix + number(control[2]);
    }
    const sample = record && key !== "location";
    const before = transcriptKeys.includes(key);
    let example = "";
    if (sample) {
      if (!Number.isFinite(points[key])) throw Error("Invalid contribution for " + key);
      const value = mode === "isoforms" ? number(points[key]) :
        points[key].toLocaleString("en-GB", {maximumFractionDigits: 6});
      example = record.symbol + " · " + value + (value === "1" ? " point" : " points") +
        (before ? " before multiplier" : "");
    }
    return {title, meaning, rule, setting, base, example, note: evidence(context)};
  }

  /** Create a help button outside the associated input label. */
  function button(key, label) {
    return `<button type="button" class="weight-help" data-explain="${safe(key)}"
      aria-label="Explain ${safe(label)}" aria-haspopup="dialog" aria-expanded="false"><span aria-hidden="true">?</span></button>`;
  }

  /** Put the card beside the source panel, or above/below its row on a narrow screen. */
  function position({anchor, panel, row, width, height, viewportWidth, viewportHeight}) {
    const pad = 10, space = 12;
    const clamp = (v, max) => Math.max(pad, Math.min(v, max - pad));
    let x, y = anchor.top + anchor.height / 2 - height / 2;
    if (panel.right + space + width + pad <= viewportWidth) {
      x = panel.right + space;
    } else if (panel.left >= width + space + pad) {
      x = panel.left - space - width;
    } else {
      x = anchor.left + anchor.width / 2 - width / 2;
      y = viewportHeight - row.bottom >= height + 2 * pad || row.top < viewportHeight - row.bottom ?
        row.bottom + pad : row.top - height - pad;
    }
    return {left: clamp(x, viewportWidth - width), top: clamp(y, viewportHeight - height)};
  }

  /** Keep a single non-modal help card open. Reading it never writes to a control. */
  function install({read}) {
    const box = document.createElement("section");
    box.id = "weight-tip";
    box.hidden = true;
    box.setAttribute("role", "dialog");
    box.setAttribute("aria-labelledby", "weight-tip-title");
    box.setAttribute("aria-describedby", "weight-meaning weight-rule");
    if (typeof box.showPopover === "function") box.setAttribute("popover", "manual");
    box.innerHTML = `<div class="wh-heading"><h3 id="weight-tip-title"></h3>
      <button type="button" class="wh-close" aria-label="Close weight help">×</button></div>
      <p id="weight-meaning"></p><p id="weight-rule"></p>
      <div class="wh-example"><div class="wh-settings">
        <span>Study setting <strong id="weight-base"></strong></span><span>Current setting <strong id="weight-setting"></strong></span>
      </div><strong id="weight-example"></strong><div id="weight-note"></div></div>`;
    const closeButton = box.querySelector(".wh-close");
    let source = null, host = null, frame = null;

    function close(restore = false) {
      if (!source) return;
      const previous = source;
      source = null;
      host = null;
      previous.setAttribute("aria-expanded", "false");
      previous.removeAttribute("aria-controls");
      if (box.hasAttribute("popover") && box.matches(":popover-open")) box.hidePopover();
      box.hidden = true;
      box.remove();
      if (restore && previous.isConnected) previous.focus({preventScroll: true});
    }
    function place() {
      if (!source) return;
      if (!source.isConnected || !source.getClientRects().length || !box.isConnected) return close();
      const anchor = source.getBoundingClientRect();
      const visible = source.closest("#modalBody, #detail, .kv-list")?.getBoundingClientRect();
      if (anchor.bottom < Math.max(0, visible?.top || 0) ||
          anchor.top > Math.min(innerHeight, visible?.bottom ?? innerHeight)) return close();
      const panel = source.closest("#sidebar, .drawer, .detail") || source;
      const coords = position({
        anchor, panel: panel.getBoundingClientRect(), row: host.getBoundingClientRect(),
        width: box.offsetWidth, height: box.offsetHeight,
        viewportWidth: document.documentElement.clientWidth, viewportHeight: innerHeight
      });
      box.style.left = coords.left + "px";
      box.style.top = coords.top + "px";
    }
    function refresh() {
      if (!source) return;
      if (!source.isConnected) return close();
      const card = details({...read(), key: source.dataset.explain});
      for (const [part, text] of Object.entries(card)) {
        const el = box.querySelector(part === "title" ? "#weight-tip-title" : "#weight-" + part);
        if (el.textContent !== text) el.textContent = text;
        el.hidden = !text;
      }
      place();
    }
    function open(target) {
      if (source === target) return close(true);
      close();
      source = target;
      host = source.closest(".slider, .wh-switch, .keyrow, .kv") || source;
      source.setAttribute("aria-expanded", "true");
      source.setAttribute("aria-controls", box.id);
      // A card launched from the modal drawer must remain inside that dialog.
      (source.closest("dialog") || document.body).append(box);
      box.hidden = false;
      if (box.hasAttribute("popover")) box.showPopover();
      refresh();
      box.scrollTop = 0;
      // Preserve keyboard order. Escape and the close button return to the question mark.
      if (source && target.matches(":focus-visible")) closeButton.focus({preventScroll: true});
    }
    function dismissOutside(event) {
      if (source && !box.contains(event.target) && !host.contains(event.target)) close();
    }
    function reposition() {
      if (source && frame === null) {
        frame = requestAnimationFrame(() => {frame = null; place();});
      }
    }
    closeButton.addEventListener("click", () => close(true));
    document.addEventListener("click", event => {
      const target = event.target.closest("button[data-explain]");
      if (target) open(target);
    });
    document.addEventListener("pointerdown", dismissOutside, true);
    document.addEventListener("focusin", dismissOutside, true);
    document.addEventListener("keydown", event => {
      if (source && event.key === "Escape") {
        event.preventDefault();
        event.stopPropagation();
        close(true);
      }
    }, true);
    document.addEventListener("close", event => {
      if (source && event.target.contains(source)) close();
    }, true);
    document.addEventListener("scroll", reposition, true);
    window.addEventListener("resize", reposition);
    return {refresh, close};
  }
  return {button, details, explain, evidence, position, install};
})();
if (typeof module !== "undefined") module.exports = WeightHelp;
