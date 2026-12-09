const fixedRecords = __FIXED_RECORDS__;
const localRunner = location.origin === "http://127.0.0.1:8934";
const pageSize = 10;
let ticket = 0;
let busy = false;
let openRows = [];
let pageNumber = 0;
let differencesOnly = false;
let withNative = false;
const vendorRows = new Map();

function verifiedRow(raw, protein) {
  const dna = nucleotideText(raw.cds, raw.name);
  const triplets = dna.match(/.../g) || [];
  if (dna.length !== triplets.length * 3) throw Error(raw.name + " has an incomplete codon.");
  const hasStop = translation[triplets.at(-1)] === "*";
  if (hasStop) triplets.pop();
  if (triplets.map(c => translation[c]).join("") !== protein) throw Error(raw.name + " does not encode this reporter.");
  const u5 = nucleotideText(raw.u5 || "", "5′ UTR");
  const u3 = nucleotideText(raw.u3 || "", "3′ UTR");
  const coverage = raw.full ? "Full transcript" : "CDS only";
  const hits = scan([["5′ UTR",u5],["CDS",dna],["3′ UTR",u3]]).hits;
  const eligible = [...protein].filter(a => a !== "M" && a !== "W").length;
  const matches = triplets.filter((c,i) => !["M","W"].includes(protein[i]) && c === data.codons[protein[i]]).length;
  return {...raw, triplets, matched:matches, eligible, coverage, hits, u5, interval:u5+dna+u3, stop:hasStop ? dna.slice(-3) : "omitted"};
}

function scrollTable(table) {
  const box = el("div","");
  box.className = "scroll-table";
  box.tabIndex = 0;
  box.append(table);
  return box;
}

function control(label, action) {
  const b = el("button",label);
  b.type = "button";
  b.onclick = action;
  return b;
}

function alignmentView(host, rows, protein) {
  host.replaceChildren();
  const variation = [...protein].map((_,i) => new Set(rows.map(r => r.triplets[i])).size > 1);
  const positions = [];
  for (let i = 0; i < protein.length; i++) if (!differencesOnly || variation[i]) positions.push(i);
  const pages = Math.max(1,Math.ceil(positions.length / pageSize));
  pageNumber = Math.min(pageNumber,pages-1);
  const chosen = positions.slice(pageNumber * pageSize,(pageNumber+1) * pageSize);
  const redraw = () => alignmentView(host,rows,protein);
  const diff = control(differencesOnly ? "Show all positions" : "Show disagreements only",() => { differencesOnly = !differencesOnly; pageNumber = 0; redraw(); });
  const prev = control("Previous",() => { pageNumber--; redraw(); });
  const next = control("Next",() => { pageNumber++; redraw(); });
  prev.disabled = pageNumber === 0;
  next.disabled = pageNumber === pages-1;
  const controls = el("div",""); controls.className = "row";
  controls.append(diff,prev,el("span","Page " + (pageNumber+1) + " of " + pages),next);
  host.append(el("p",variation.filter(Boolean).length + " of " + protein.length + " residue positions differ among the displayed rows."),controls);
  if (!chosen.length) return;
  const table = benchTable(["Residue",...chosen.map(i => (i+1) + " " + protein[i])],
    rows.map(r => [r.name,...chosen.map(i => r.triplets[i])]));
  table.className = "alignment";
  rows.forEach((r,j) => chosen.forEach((i,k) => {
    const cell = table.tBodies[0].rows[j].cells[k+1];
    if (r.triplets[i] === data.codons[protein[i]]) cell.classList.add("matched");
    const first = r.u5.length + 3*i + 1;
    const overlap = r.hits.filter(h => h.start <= first+2 && h.end >= first);
    const codon = r.triplets[i];
    cell.replaceChildren(...[...codon].map((base,b) => {
      const e = el("span",base);
      if (new Set(rows.map(other => other.triplets[i][b])).size > 1) e.classList.add("variable");
      if (overlap.some(h => h.start <= first+b && h.end >= first+b)) e.classList.add("site");
      return e;
    }));
    cell.title = (r.name + " / nt " + first + "–" + (first+2) + " / yellow " + data.codons[protein[i]] +
      (overlap.length ? " / " + overlap.map(h => h.enzyme).join(", ") : ""));
  }));
  host.append(scrollTable(table));
}

function showResults(key) {
  const protein = fixedRecords[key].protein;
  const rows = openRows.filter(r => withNative || r.name !== "Native CDS");
  const result = $("model-result");
  const methodRows = rows.map(r => [r.name,r.matched + "/" + r.eligible + " · " + (100*r.matched/r.eligible).toFixed(1) + "%",r.source,r.stop]);
  result.replaceChildren(scrollTable(benchTable(["Method","Yellow agreement","Result source","Stop"],methodRows)));
  const leaders = rows.filter(r => r.name !== "Native CDS");
  const high = Math.max(...leaders.map(r => r.matched));
  result.append(el("p","Closest to your yellow table: " + leaders.filter(r=>r.matched===high).map(r=>r.name).join(" and ") + ". Expression was not measured."));
  result.append(control(withNative ? "Hide native reference" : "Include native reference",() => { withNative = !withNative; pageNumber=0; showResults(key); }));
  result.append(el("h2","Codon alignment"),el("p","Residues are numbered from 1. Amber marks differing bases, underlining marks a yellow-table codon, and a purple lower border marks a recognition site in that row."));
  const host = el("div","");
  result.append(host);
  alignmentView(host,rows,protein);
  result.append(el("h2","DNA recognition motifs"));
  const hits = rows.flatMap(r => r.hits.map(h => [r.name,h.enzyme,h.start + "–" + h.end,h.strand,h.where,r.interval.slice(h.start-1,h.end)]));
  result.append(el("p",hits.length + " occurrences across displayed rows. Coordinates are 1-based on each supplied interval. CDS-only rows omit the UTRs and their junctions. A motif marks the DNA template recognition sequence, not a cut in the RNA."));
  if (hits.length) result.append(scrollTable(benchTable(["Method","Enzyme","DNA interval","Strand","Region","Recognition bases"],hits)));
  result.append(scrollTable(benchTable(["Method","Coverage","NotI","BspQI","BsaI"],rows.map(r=>[r.name,r.coverage,...Object.keys(motifs).map(enzyme=>r.hits.filter(h=>h.enzyme===enzyme).length)]))));
}

function resetModelView() {
  ticket++;
  pageNumber = 0;
  differencesOnly = false;
  openRows = [];
  $("model-result").replaceChildren();
  $("job-status").textContent = "";
}
function displayFixed(key, fresh) {
  const rec = fixedRecords[key];
  const raw = rec.rows.map(r => r.name === "CUSTOM / kidney" && fresh ?
    {...r, cds:fresh.cds, source:"Fresh run / seed " + fresh.seed + " / winner " + fresh.winner + " of " + fresh.pool} : r);
  openRows = raw.map(r => verifiedRow(r,rec.protein));
  if (vendorRows.has(key)) openRows.push(vendorRows.get(key));
  showResults(key);
}
async function runFixed() {
  if (busy) return;
  resetModelView();
  const current = ticket;
  const key = $("bench-reporter").value;
  if (!Object.hasOwn(fixedRecords,key)) return;
  if (!localRunner) {
    displayFixed(key,null);
    $("job-status").textContent = "Showing saved, translation-verified results.";
    return;
  }
  busy = true;
  $("run-fresh").disabled = true;
  $("bench-reporter").disabled = true;
  $("vendor-file").disabled = true;
  $("job-status").textContent = "CUSTOM is generating and scoring a fresh pool of eight candidates…";
  try {
    const response = await fetch("/run/" + key,{method:"POST",headers:{"X-Reporter-Run":"1"},cache:"no-store"});
    if (!response.ok) throw Error("Local runner returned HTTP " + response.status + ".");
    const fresh = await response.json();
    if (fresh.key !== key || fresh.pool !== 8) throw Error("Unexpected reporter result.");
    if (current !== ticket) return;
    displayFixed(key,fresh);
    $("job-status").textContent = "Fresh CUSTOM run completed in " + fresh.seconds + " s. Other methods use saved upstream results.";
  } catch (err) {
    $("job-status").textContent = "Fresh CUSTOM run failed. " + err.message;
  } finally {
    busy = false;
    $("run-fresh").disabled = false;
    $("bench-reporter").disabled = false;
    $("vendor-file").disabled = false;
  }
}
$("run-mode").textContent = localRunner ? "Local runner · CUSTOM runs on each click." : "Offline viewer · open the local runner for a fresh CUSTOM pool.";
if (!localRunner) {
  const a=el("a","Open local runner"); a.href="http://127.0.0.1:8934/"; $("run-mode").append(" ",a);
}
$("run-fresh").textContent = localRunner ? "Run comparison" : "View saved comparison";
$("run-fresh").onclick = runFixed;
$("bench-reporter").addEventListener("change",() => {
  resetModelView();
  $("vendor-file").value = "";
  $("vendor-status").textContent = vendorRows.has($("bench-reporter").value) ? "A verified TriLink record is loaded for this reporter." : "";
});

function importVendorFasta(text, protein, full) {
  const records = parseCandidateFile(text);
  if (records.length !== 1) throw Error("Choose one FASTA record.");
  const dna = nucleotideText(records[0].sequence.join(""),"TriLink export");
  const raw = {name:"TriLink / imported",source:"User-provided export · " + records[0].name,cds:dna,full};
  if (full) {
    const starts = [];
    for (let frame=0; frame<3; frame++) {
      const triplets = dna.slice(frame).match(/.../g) || [];
      const aa = triplets.map(c=>translation[c]).join("");
      for (let i=aa.indexOf(protein+"*"); i>=0; i=aa.indexOf(protein+"*",i+1)) starts.push(frame+3*i);
    }
    if (starts.length !== 1) throw Error("Expected one exact sense-strand reporter CDS followed by a stop.");
    const begin=starts[0], end=begin+(protein.length+1)*3;
    if (!begin || end>=dna.length) throw Error("Both flanks are required for a full transcript.");
    Object.assign(raw,{u5:dna.slice(0,begin),cds:dna.slice(begin,end),u3:dna.slice(end)});
  }
  return verifiedRow(raw,protein);
}
$("vendor-file").onchange=async () => {
  const input=$("vendor-file"), file=input.files[0];
  if (!file) return;
  const key=$("bench-reporter").value, full=$("vendor-type").value==="full";
  try {
    if (file.size>100000) throw Error("Choose a single reporter record under 100 kB.");
    const row=importVendorFasta(await file.text(),fixedRecords[key].protein,full);
    if ($("bench-reporter").value!==key) return;
    vendorRows.set(key,row);
    if (openRows.length) {
      openRows=openRows.filter(r=>r.name!==row.name).concat(row);
      showResults(key);
    } else displayFixed(key,null);
    $("vendor-status").textContent="Imported " + row.coverage + ". Translation verified." +
      (full ? " Observed 5′ flank: " + row.u5.length + " bases, begins " + row.u5.slice(0,2) + "." : "");
  } catch(e) { $("vendor-status").textContent="Import failed. " + e.message; }
  finally { input.value=""; }
};
