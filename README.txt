Triloom Bio / Codon methods workbench

Open index.html from a local copy in Chrome, Edge or Firefox. The app is self-contained. It needs no installation, account, server or internet connection. The citations open only when clicked.

Choose Reporter benchmark for a one-click comparison on canonical GFP or firefly luciferase. The benchmark includes live fixed-reporter codon-usage rules and a ranking of recorded CUSTOM results. See REPORTERS.txt for the execution details.

Choose Compare existing outputs to analyze your own existing records. Paste the reference protein, specify CDS-only or full-transcript records, and paste existing exports in multi-FASTA format. Identify the source and revision in each header. For transcript records, supply both expected UTRs exactly as represented in each record. Use Template QC to inspect a specific existing DNA interval.

Each candidate is translated using the standard genetic code. Records with a protein mismatch or an invalid CDS are excluded. For a full transcript, both UTRs must match exactly. A CDS-only record cannot establish which flanks were used. The score counts agreement with the highlighted codon at residues that have synonymous alternatives. Methionine and tryptophan are excluded. Terminal stop identity is reported separately. Ties are retained. Missing stops are reported because exports may omit them. An agreement score measures fidelity to this particular reference. Expression, stability, and performance in the intended cells require separate evidence.

The method catalog and study evidence describe publications. ACCESS.txt describes the source and intake plan for user-provided method exports. REPORTERS.txt documents actual benchmark runs. The application makes no sequence submissions and does not write sequence inputs to local storage. Source files include the reference preference table. Keep candidate exports outside version control.

Development
Rebuild with python build.py using the standard library.
Run python test_reader.py with Playwright and Chrome installed.
