const reporterArchive = __REPORTERS__;

// Mulberry32. Identical input and seed reproduce the same score in this app.
function seededDraw(seed) {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6d2b79f5) >>> 0;
    let t = Math.imul(state ^ (state >>> 15), state | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function tallyReporter(groups, seed) {
  const draw = seededDraw(seed);
  let modal = 0, weighted = 0, expected = 0, total = 0;
  for (const g of groups) {
    const probability = g.favorable / g.total;
    total += g.n;
    expected += probability * g.n;
    if (g.modal === g.yellow) modal += g.n;
    for (let i = 0; i < g.n; i++) {
      if (draw() < probability) weighted++;
    }
  }
  return {modal, weighted, expected, total};
}

// CUSTOM select_best uses equal weights after min/max normalization.
// A constant metric yields NaN upstream and is omitted by pandas' row mean.
function rankRecordedPool(candidates) {
  const lowerIsBetter = [true, false, false, true];
  const ranges = lowerIsBetter.map((_, i) => {
    const values = candidates.map(c => c.metrics[i]);
    return [Math.min(...values), Math.max(...values)];
  });
  return candidates.map(c => {
    let sum = 0, used = 0;
    ranges.forEach(([lo, hi], i) => {
      if (hi === lo) return;
      const fraction = (c.metrics[i] - lo) / (hi - lo);
      sum += lowerIsBetter[i] ? 1 - fraction : fraction;
      used++;
    });
    return {...c, score: used ? sum / used : 0};
  }).sort((a,b) => b.score - a.score || a.id - b.id);
}

function benchTable(headers, rows) {
  const table = document.createElement("table");
  const head = table.createTHead().insertRow();
  for (const label of headers) {
    const th = el("th", label);
    th.scope = "col";
    head.append(th);
  }
  const body = table.createTBody();
  for (const row of rows) {
    const tr = body.insertRow();
    for (const cell of row) tr.insertCell().textContent = cell;
  }
  return table;
}

function runReporterComparison() {
  const result = $("bench-result");
  result.replaceChildren();
  const seed = $("bench-seed").valueAsNumber;
  const key = $("bench-reporter").value;
  if (!Object.hasOwn(reporterArchive, key)) {
    result.textContent = "Choose a listed reporter.";
    return;
  }
  if (!Number.isInteger(seed) || seed < 0 || seed > 4294967295) {
    result.textContent = "Enter a whole-number seed from 0 through 4294967295.";
    return;
  }
  const record = reporterArchive[key];
  const {modal, weighted, expected, total} = tallyReporter(record.groups, seed);
  const ranked = rankRecordedPool(record.candidates);
  const first = ranked[0];
  if (record.simple_reference.deterministic_aa.matches !== modal || first.id !== record.official_winner) {
    result.textContent = "Reference verification failed. No comparison is available.";
    return;
  }
  const fraction = n => n + " / " + total + " (" + (100*n/total).toFixed(1) + "%)";
  const methods = [
    ["Simple · most frequent", modal, "Live rule"],
    ["Simple · weighted draw", weighted, "Live rule"],
    ["CUSTOM · kidney", first.matches, "Saved run, live ranking"]
  ];
  const best = Math.max(...methods.map(m => m[1]));
  const names = methods.filter(m => m[1] === best).map(m => m[0]);
  result.append(el("p", record.accession + " · " + record.length + " amino acids · " + total +
    " positions with synonymous alternatives · seed " + seed));
  result.append(benchTable(["Method", "Yellow matches", "Execution"], methods.map(
    ([label, n, execution]) => [label, fraction(n), execution]
  )));
  result.append(el("p", "Closest to your table this run: " + names.join(" and ") + "."));
  const differences = record.groups.filter(g => g.modal !== g.yellow).map(g =>
    g.aa + " (" + g.n + " positions, reference " + g.modal + ", yellow " + g.yellow + ")"
  );
  result.append(el("p", "The most frequent rule differs from your table at " + differences.join(" and ") + "."));
  result.append(el("p", "Across repeated weighted draws, the expected match count is " +
    expected.toFixed(1) + " of " + total + ". Methionine, tryptophan and stop are excluded. Expression was not measured."));
  const details = document.createElement("details");
  details.append(el("summary","Inspect upstream runs and scores"));
  details.append(el("p", "Original simple-codon-optimizer, deterministic: " + fraction(modal) +
    ". Original Python weighted draw, seed 7103: " + fraction(record.simple_reference.stochastic_aa.matches) + "."));
  details.append(el("p", "CUSTOM selected candidate " + first.id + " using MFE, CAI, CPB and ENC. The yellow table was applied after selection."));
  details.append(benchTable(["Candidate","CUSTOM score","Yellow matches"], ranked.map(c =>
    [String(c.id), c.score.toFixed(4), fraction(c.matches)]
  )));
  result.append(details);
}
$("bench-run").addEventListener("click",runReporterComparison);
for (const id of ["bench-reporter", "bench-seed"]) {
  $(id).addEventListener("input", () => $("bench-result").replaceChildren());
}
