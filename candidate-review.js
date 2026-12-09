/* Read-only inspection of user-supplied candidate records, standard genetic code. */
const codonFamilies = {
  F: "TTT TTC", L: "TTA TTG CTT CTC CTA CTG", I: "ATT ATC ATA", M: "ATG",
  V: "GTT GTC GTA GTG", S: "TCT TCC TCA TCG AGT AGC", P: "CCT CCC CCA CCG",
  T: "ACT ACC ACA ACG", A: "GCT GCC GCA GCG", Y: "TAT TAC", "*": "TAA TAG TGA",
  H: "CAT CAC", Q: "CAA CAG", N: "AAT AAC", K: "AAA AAG", D: "GAT GAC",
  E: "GAA GAG", C: "TGT TGC", W: "TGG", R: "CGT CGC CGA CGG AGA AGG",
  G: "GGT GGC GGA GGG",
};
const translation = Object.fromEntries(Object.entries(codonFamilies).flatMap(
  ([aa, codons]) => codons.split(" ").map(codon => [codon, aa])
));

function nucleotideText(text, field) {
  const compact = text.toUpperCase().replace(/\s/g, "");
  if (/[^ACGTU]/.test(compact) || (compact.includes("T") && compact.includes("U"))) {
    throw Error(field + " must contain unambiguous DNA or RNA.");
  }
  return compact.replaceAll("U", "T");
}

function parseCandidateFile(text) {
  const records = [];
  const names = new Set();
  for (const rawLine of text.split(/\r?\n/)) {
    const line = rawLine.trim();
    if (!line) continue;
    if (line.startsWith(">")) {
      const name = line.slice(1).trim();
      if (!name || names.has(name)) throw Error("Give each FASTA record a distinct, nonempty header.");
      names.add(name);
      records.push({name, sequence: []});
    } else {
      if (!records.length) throw Error("Start each FASTA record with >method and version.");
      records.at(-1).sequence.push(line);
    }
  }
  if (!records.length) throw Error("Paste one or more existing candidate records.");
  return records;
}

function reviewRecord(record, protein, full, u5, u3) {
  let cds = nucleotideText(record.sequence.join(""), record.name);
  if (full) {
    if (!cds.startsWith(u5) || !cds.endsWith(u3) || cds.length <= u5.length + u3.length) {
      throw Error("The supplied boundaries do not match both expected UTRs around a nonempty CDS.");
    }
    cds = cds.slice(u5.length, cds.length - u3.length);
  }
  if (!cds.length || cds.length % 3) throw Error("The CDS must consist of complete triplets.");
  const codons = cds.match(/.../g);
  const last = codons.at(-1);
  const stop = translation[last] === "*" ? codons.pop() : null;
  const aa = codons.map(c => translation[c]).join("");
  if (aa.includes("*")) throw Error("Internal stop at residue " + (aa.indexOf("*") + 1) + ".");
  if (aa.length !== protein.length) throw Error("Translation length " + aa.length + "; expected " + protein.length + ".");
  const diff = codons.findIndex((c, i) => translation[c] !== protein[i]);
  if (diff >= 0) throw Error("Protein mismatch at residue " + (diff + 1) + ".");
  let matched = 0, count = 0;
  codons.forEach((c, i) => {
    const residue = protein[i];
    if (residue === "M" || residue === "W") return;
    count++;
    if (data.codons[residue] === c) matched++;
  });
  return {name: record.name, matched, count, stop};
}

function reviewCandidates() {
  const result = $("candidate-output");
  result.replaceChildren();
  try {
    const protein = $("expected-aa").value.toUpperCase().replace(/\s/g, "").replace(/\*$/, "");
    if (!/^[ACDEFGHIKLMNPQRSTVWY]+$/.test(protein)) throw Error("Enter a reference protein in the standard one-letter alphabet.");
    const u5 = nucleotideText($("expected-u5").value, "5′ UTR");
    const u3 = nucleotideText($("expected-u3").value, "3′ UTR");
    const full = $("record-type").value === "transcript";
    if (full && !(u5 && u3)) throw Error("For transcript records, enter both expected UTRs.");
    const records = parseCandidateFile($("candidate-fasta").value);
    const valid = [];
    for (const record of records) {
      const card = el("article", "");
      card.append(el("p", record.name));
      try {
        const row = reviewRecord(record, protein, full, u5, u3);
        valid.push(row);
        card.append(el("p", "Protein translation matches / " + protein.length + " residues"));
        card.append(el("p", "Yellow-table matches / " + row.matched + " of " + row.count + " positions with synonymous alternatives"));
        card.append(el("p", "Terminal stop / " + (row.stop ? row.stop + (row.stop === data.codons.Stop ? " (matches profile)" : " (alternate stop)") : "absent")));
        card.append(el("p", full ? "Both submitted UTRs match the transcript ends exactly." :
          "CDS-only record. Expected UTRs supplied: " + Number(Boolean(u5) + Boolean(u3)) + " of 2. Flanks are unverified."));
      } catch (err) {
        card.append(el("p", "Excluded / " + err.message));
      }
      result.append(card);
    }
    let summary = "Two protein-matching records are needed for a comparison.";
    if (valid.length >= 2 && valid[0].count === 0) {
      summary = "The protein has no positions with synonymous alternatives. The table cannot distinguish these candidates.";
    } else if (valid.length >= 2) {
      const high = Math.max(...valid.map(row => row.matched));
      const winners = valid.filter(row => row.matched === high);
      summary = (winners.length === 1 ? "Closest to your yellow table: " : "Tied for closest to your yellow table: ") +
        winners.map(row => row.name).join(", ") + " / " + high + " of " + valid[0].count +
        " eligible positions. Expression and stability require separate evidence.";
    }
    result.prepend(el("p", summary));
  } catch (err) {
    result.textContent = err.message;
  }
}
$("review-existing").onclick = reviewCandidates;
for (const id of ["expected-aa","expected-u5","expected-u3","record-type","candidate-fasta"]) {
  $(id).addEventListener("input", () => $("candidate-output").replaceChildren());
}
