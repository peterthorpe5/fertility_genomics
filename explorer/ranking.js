"use strict";
/** Shared presentation for the two independently scored tables. */
const Ranking = (() => {
  const safe = value => String(value).replaceAll("&","&amp;").replaceAll("<","&lt;")
    .replaceAll(">","&gt;").replaceAll('"',"&quot;").replaceAll("'","&#39;");
  const amount = x => x.toLocaleString("en-GB",{maximumFractionDigits:6});
  const record = entry => entry.row || entry.r;

  /** Preserve full-set ranks regardless of the sort and search order. */
  function describe({rows, sort, direction, label}) {
    if (!rows.length) return null;
    const leader = rows.reduce((best,item) => item.rank < best.rank ? item : best);
    const tied = rows.filter(item => item.score === leader.score).length;
    const standard = (sort === "rank" && direction === 1) || (sort === "score" && direction === -1);
    const reverse = (sort === "rank" || sort === "score") && !standard;
    let order = standard ? "Highest scores first" : reverse ? "Lowest scores first" :
      label + (direction === 1 ? " · ascending" : " · descending");
    if (rows.length === 1) order = "One match";
    else if (tied === rows.length && (standard || reverse)) order = "All scores tied";
    return {leader, order, tied, warn: !standard && rows.length > 1};
  }

  /** Make the score leader accessible even when the order is reversed. */
  function render({rows, sort, direction, label, selected, size, go, compare}) {
    const bar = document.getElementById("rankOrder");
    const state = describe({rows, sort, direction, label});
    bar.hidden = !state;
    if (!state) { bar.replaceChildren(); return; }
    const {leader, order, tied, warn} = state;
    bar.classList.toggle("otherOrder", warn);
    const context = rows.length < size ? "Ranks before filtering" : "Rank 1 is highest";
    const note = tied > 1 ? amount(tied) + " share the highest score" +
      (leader.row && !leader.row.transcript ? " · ties by gene symbol" : " · transcript score breaks ties first") : context;
    bar.innerHTML = `<div class="orderText"><b>${safe(order)}</b><span>${note}</span></div>
      <div class="orderActions"><button type="button" id="highest"
        title="Restore rank order and open the highest-ranked match. Keep filters and weights.">
        Show ${leader.rank === 1 ? "top hit" : "best match"} · ${safe(record(leader).symbol)} (#${amount(leader.rank)})</button>
      <button type="button" id="pairScores" ${rows.length < 2 ? "disabled" : ""}>Compare scores</button></div>`;
    document.getElementById("highest").onclick = () => go(leader);
    document.getElementById("pairScores").onclick = () => compare({leader, selected});
  }

  /** Compare contributions in applied points, including transcript multipliers. */
  function differences({first, second}) {
    if (!first || !second) throw new Error("Choose two records.");
    const pairs = Object.keys(first).map(key => [key, first[key], second[key]]);
    if (pairs.some(([,a,b]) => !Number.isFinite(a) || !Number.isFinite(b) || a < 0 || b < 0))
      throw new Error("Missing or invalid points.");
    return pairs.filter(([,a,b]) => a > 0 || b > 0)
      .sort((a,b) => Math.abs(b[1]-b[2]) - Math.abs(a[1]-a[2]));
  }

  /** A two-colour comparison covering any two displayed rows, without changing the model. */
  function open({rows, leader, selected, show, detail, notes, tieRule, name, save}) {
    if (rows.length < 2 || !selected) return;
    const ordered = [...rows].sort((a,b) => a.rank - b.rank);
    const options = ordered.map((item,i) => {
      const r = record(item);
      return `<option value="${i}">#${amount(item.rank)} · ${safe(r.symbol)}${r.tx ? " · "+safe(r.tx) : ""}</option>`;
    }).join("");
    const panel = [0,1].map(i => `<div class="pairItem col${i}">
      <label for="pick${i}"><i></i>${i ? "Compare with" : "Selected candidate"}</label>
      <select id="pick${i}">${options}</select><div id="readout${i}"></div></div>`).join("");
    show("Compare scores", `<div class="pairWrap"><div class="pairInputs">${panel}</div>
      <div id="pairDiff" role="status"></div><div class="pairTitle">
      <h3>Points by feature</h3><button id="savePair" type="button">Save comparison · TSV</button></div>
      <div id="pairChart"></div><p class="pairNote">${safe(notes)}</p></div>`);
    const fields = ["pick0","pick1"].map(id => document.getElementById(id));
    fields[0].value = String(ordered.indexOf(selected));
    fields[1].value = selected === leader ? "1" : "0";
    const chart = document.getElementById("pairChart");

    function draw(changed) {
      if (fields[0].value === fields[1].value) fields[1-changed].value = fields[changed].value === "0" ? "1" : "0";
      const entries = fields.map(field => ordered[Number(field.value)]);
      const meta = entries.map(item => detail(item));
      const names = entries.map(item => record(item).symbol);
      entries.forEach((item,i) => {
        const old = item.baseline ?? item.old;
        document.getElementById("readout"+i).innerHTML = `<b>${amount(item.score)} pts</b>
          <span>Study rank ${amount(old)} → ${amount(item.rank)}</span>
          <small>${safe(meta[i].profile)}</small>`;
      });
      const gap = entries[0].score - entries[1].score;
      document.getElementById("pairDiff").textContent = gap === 0 ? "Equal scores. "+tieRule :
        names[gap > 0 ? 0 : 1] + " leads by " + amount(Math.abs(gap)) + " points.";
      const terms = differences({first:meta[0].points, second:meta[1].points});
      const high = Math.max(.000001, ...terms.flatMap(([,a,b]) => [a,b]));
      chart.innerHTML = terms.map(([label,a,b]) => `<div class="pairRow">
        <span>${safe(label)}</span><div>${[a,b].map((v,i) =>
          `<div class="pairRail col${i}" title="${safe(names[i])} · ${amount(v)}">
            <div><i style="width:${100*v/high}%"></i></div>
            <b><span class="pairHidden">${safe(names[i])} </span>${amount(v)}</b></div>`
        ).join("")}</div></div>`).join("") || "<p>No variable features earn points for these two candidates.</p>";
      document.getElementById("savePair").onclick = () => {
        const header = ["Feature",...names];
        const content = [header, ["Identifier",...entries.map(e => record(e).tx || record(e).id)],
          ["Study rank", ...entries.map(e => e.baseline ?? e.old)],
          ["Current rank", ...entries.map(e => e.rank)], ["Score", ...entries.map(e => e.score)],
          ["Profile",...meta.map(m => m.profile)], ...terms,
          ["Fixed points",...meta.map(m => m.fixed ?? 0)]];
        const tsv = content.map(row => row.map(value => {
          const clean = String(value).replace(/[\t\r\n]+/g," ");
          return /^[=+\-@]/.test(clean) ? "'"+clean : clean;
        }).join("\t")).join("\n")+"\n";
        save({text:tsv, filename:name+"_score_comparison.tsv"});
      };
    }
    fields.forEach((field,i) => field.onchange=() => draw(i));
    draw(0);
  }
  return {describe, differences, render, open};
})();
if (typeof module !== "undefined") module.exports = Ranking;
