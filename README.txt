Triloom Bio / Codon methods workbench

Open http://127.0.0.1:8934/ on the computer running serve_reporters.py. Choose a reporter and click Run comparison. Each click starts a new eight-candidate CUSTOM run. The other models use recorded outputs from verified runs. Open index.html directly for the offline viewer and saved CUSTOM example. See REPORTERS.txt for the reference data.

Local runner installation (Python 3.11, Windows)
    py -3.11 -m venv .venv
    .venv\Scripts\python -m pip install -r requirements-reporter.txt
    .venv\Scripts\python -m pip install --no-deps custom-optimizer==0.0.1
    .venv\Scripts\python serve_reporters.py

ViennaRNA provides the RNA import expected by CUSTOM. The upstream distribution declares a different PyPI dependency called RNA, which is why CUSTOM is installed separately. The server accepts only two bodyless reporter operations from its loopback page. It has no user accounts or public deployment.

The alignment is synchronized by amino-acid position and checked by exact translation. Methionine, tryptophan and stops are excluded from yellow-table agreement. Highlighted bases show model disagreements and DNA recognition sites. A row marked CDS only carries no information about missing UTRs. Load a single TriLink CDS or mature-transcript FASTA using the file control to include an existing export. Reads are local to the tab.

Choose Compare existing outputs to analyze your own existing records. Paste the reference protein, specify CDS-only or full-transcript records, and paste existing exports in multi-FASTA format. Identify the source and revision in each header. For transcript records, supply both expected UTRs exactly as represented in each record. Use Template QC to inspect a specific existing DNA interval.

Each candidate is translated using the standard genetic code. Records with a protein mismatch or an invalid CDS are excluded. For a full transcript, both UTRs must match exactly. A CDS-only record cannot establish which flanks were used. The score counts agreement with the highlighted codon at residues that have synonymous alternatives. Methionine and tryptophan are excluded. Terminal stop identity is reported separately. Ties are retained. Missing stops are reported because exports may omit them. An agreement score measures fidelity to this particular reference. Expression, stability, and performance in the intended cells require separate evidence.

The method catalog and study evidence describe publications. ACCESS.txt describes the source and intake plan for user-provided method exports. REPORTERS.txt documents actual benchmark runs. The application makes no sequence submissions and does not write sequence inputs to local storage. Source files include the reference preference table. Keep candidate exports outside version control.

Development
Rebuild with python build.py using the standard library.
Run python test_reader.py with Playwright and Chrome installed.
