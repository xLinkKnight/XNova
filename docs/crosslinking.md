<!-- nav -->
[Guide](README.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · **Crosslinking** · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Crosslinking

Turns the crosslink search on and sets it up: the crosslinker and the residues it links, the stubs of an MS-cleavable linker, the linker's diagnostic ions, the crosslink FDR, multivalent species, and the search engine of non-cleavable linkers (CPU or GPU).

<p align="center">
  <a href="images/tab-crosslinking.png?raw=true"><img src="images/tab-crosslinking.png" alt="The Crosslinking tab in the dark theme, with DSSO on lysines and its stub masses and diagnostic ions"></a>
</p>

- **The crosslinker:** a preset (non-cleavable such as DSS, BS3, DSG, BS2G and PhoX; MS-cleavable such as DSSO, DSBU and cliXlink; zero-length and heterobifunctional such as EDC, DMTMM, SDA and TG2) or your own, which can be saved under a name and is kept on this computer.
- **A crosslink search runs the linear search first** on the same spectra (on by default), so one search gives the crosslinks and the usual peptide and protein results.
- **MS-cleavable linkers** are searched by their stub doublets, non-cleavable ones by the seed search or on the GPU (the last section): see [the crosslinkers](features.md#non-cleavable-and-ms-cleavable-crosslinkers-with-asymmetric-handling) and [the backends](features.md#cpu-reflect-and-gpu-backends).

In the example: DSSO on lysines (not on protein N-termini), and XNova's defaults for the rest. [CROSSLINKING.md](../CROSSLINKING.md) gives every crosslink option and output in detail.

## Every option

<!-- options:crosslinking -->
#### Crosslinking (XL-MS)

| Option | What it does |
|---|---|
| **Reagent** | Crosslinker used.<br>• DSS / BS3: 138.06808 Da, non-cleavable<br>• DSG / BS2G: 96.02113 Da, non-cleavable<br>• DSSO: 158.00376 Da, MS-cleavable (stubs 54.011 / 103.993 / 85.983)<br>• DSBU: 196.08479 Da, MS-cleavable (stubs 85.053 / 111.032)<br>• DSAU and DSPU: DSBU's urea with shorter arms (C2, C3): 140.02219 Da (stubs 57.021 / 83.001) and 168.05349 Da (stubs 71.037 / 97.016), MS-cleavable<br>• cliXlink: 267.05653 Da, MS-cleavable and asymmetric: the plain arm leaves DSSO-like stubs (54.011 / 103.993 / 85.983), the alkyne-tagged arm 163.063 / 213.046 / 195.035<br>• EDC / DMTMM: zero-length (-18.01056 Da, the water released when the amide forms); link an amine (K, protein N-term) to a carboxyl (D, E, protein C-term)<br>• PhoX (DSPP): 209.97181 Da, non-cleavable; its phosphonic acid enriches crosslinked peptides by IMAC<br>• TBDSPP (tBu-PhoX): PhoX with tert-butyl groups that let it into cells; the TFA step before IMAC removes them and leaves PhoX's 209.97181 Da<br>• SDA / sulfo-SDA: 82.04186 Da, non-cleavable; the NHS ester takes K, S, T, Y and protein N-termini (Site 1), the diazirine, once UV light makes it a carbene, any residue (Site 2)<br>• TG2 (transglutaminase 2): enzymatic, -17.02655 Da (the NH3 released when the isopeptide bond forms); links a lysine (Site 1) to a glutamine (Site 2)<br>MS-cleavable reagents use a fast doublet search that scales to whole proteomes. |
| **Reactive groups** | Same: both ends of the linker react with the same residues (homobifunctional NHS esters such as DSS, BS3, DSSO, DSBU).<br>Different: each end reacts with another group (heterobifunctional or zero-length reagents such as EDC and DMTMM, which join an amine to a carboxyl). Every link then joins a Site 1 group to a Site 2 group; K-K or D-E links are never reported. |
| **Reactive residues** | Amino acids the linker reacts with. NHS esters (DSS, BS3, DSSO, DSBU): K, or KSTY to include the weaker side reactions. |
| **Protein N-terminus** | Allow links to the protein N-terminal amine (NHS esters react with it). |
| **Favor K** | When a K (or the protein N-terminus) and an S, T or Y explain a spectrum equally well, put the link on the K. NHS esters react mostly with amines, and a spectrum without fragment ions between the two residues cannot tell them apart; off, the residue nearer the peptide's N-terminus is taken. Only ties change, never a score. On two HEK293T BS3 runs searched with KSTY, a fifth of the crosslinks had such a tie, and with this on 6 points more of pLink's (K-only) crosslinks were found at its sites.<br>Applies to linker ends that react with K and S, T or Y (KSTY); not to K-only residues, EDC or DMTMM, nor to SDA's carbene end. Saved with each crosslinker. On by default. |
| **Peptide C-terminal residue** | Allow a link on a peptide's last residue when it is not the protein C-terminus. Normally off: a crosslinked lysine blocks trypsin cleavage. |
| **Loop-links** | Also search links with both ends on the same peptide. Not searched for MS-cleavable reagents, nor in a two-database crosslink search (Files tab). |
| **Complete doublets** | Require a doublet (two stub peaks) of BOTH peptides. Stricter, fewer hits. Default: a doublet of one peptide (for DSSO: alkene + sulfenic acid, or alkene + thiol); the partner's mass follows from the precursor, and its stub peaks are counted (stub_peaks) but not required. Asymmetric linkers always need one stub peak of the partner's own arm. |
| **Precursor mass window** | Learn each run's precursor mass error from the confident matches of a first pass, and accept only matches within the central 99% of it. Random matches spread over the whole precursor tolerance, true ones do not, and an uncalibrated run is centred off zero. Matches outside keep their row with q = 1; the log gives each run's window. On by default. |
| **Retention time check** | After the FDR, learn each run's retention time of a crosslinked pair from the residues of its two peptides (from the pairs accepted at 1%; a curve allows for the longest pairs eluting earlier than their residues add up to), and give every pair its predicted retention time and its error (rt_predicted, rt_error in crosslinks.sage.tsv). A match more than 5 robust standard deviations off keeps its row with q = 1. On the ribosome and Cas9 libraries this took a quarter of the false crosslinks out of the lists at 1%, and 3 of 6,887 correct ones. It only removes matches, so it cannot make the FDR estimate optimistic. Needs 100 confident pairs; the log says what it did. On by default. |
| **Precursors** | The precursors each MS2 spectrum is searched at. It keeps its best match, and the precursor column of crosslinks.sage.tsv says which one that explains (0 = the instrument's).<br>• Found in the MS1 scans (the default): XNova also looks for isotope envelopes inside each isolation window (charges 2 to 8) and searches up to 3 more precursors, as pParse does for pLink. For heavy, highly charged crosslinks the instrument often takes another isotope peak or charge, or several ions are isolated together. On two HEK293T BS3 runs it found 25% more crosslinks at 1% FDR, and the crosslink search took 2.7 times as long. Thermo .raw and mzML files. Bruker .d files keep the instrument's precursor (on Pol II DSSO data the finder gave 13% more crosslink matches but 5% fewer unique crosslinks, for 45% more time and three times the memory); those Bruker gave no charge are searched at the charges their ion mobility allows.<br>• The instrument's: the one it picked while acquiring. The fastest.<br>• Listed by PepPre or Bullseye: the precursors another program found, run before XNova: PepPre (PepPreIsolated -f tsv, one <run>.precursor.tsv per file) or Crux Bullseye (bullseye.pid.ms2). Each list goes with the spectrum file its name starts with, or its folder is named after. On the same runs PepPre did a little better than XNova's own finder (0.8 points more of pLink's crosslinks at 1%) and searched twice as many precursors.<br>Details: CROSSLINKING.md, Precursors. |
| **Min peaks per chain** | Each of the two peptides needs at least this many matched fragments. Default 3. |
| **Min linked ions per chain** | Non-cleavable linkers: each peptide needs at least this many matched                 fragments that carry the linker (ions containing the link site; for loop-links, both sites). They are                 the direct evidence of the link: without them, a correct peptide carrying any modification of about                 the linker's mass, or a strong peptide paired with a barely matched partner, is reported as a                 crosslink. Default 2; 0 turns the check off. MS-cleavable linkers rely on their stub doublets instead. |
| **Linear search** | Before the crosslink search, also run an ordinary linear peptide search on the same spectra and database, giving the usual bottom-up results next to crosslinks.sage.tsv: results.sage.tsv (PSMs, with peptide, protein and protein-group FDR), peptides.sage.tsv and proteins.sage.tsv (peptides at 1% FDR and their protein groups); LFQ / TMT tables, pin file and HTML report follow the Scoring & output tab. It uses the crosslink search's database settings (e.g. minimum peptide mass 350 Da). Unlinked peptides, mono-links and the seeds of crosslinks all show up here. On by default; each spectrum file is read once for both searches. |
| **Proteins for crosslinks** | For whole-proteome FASTA files. The linear search runs on every spectrum file first; the crosslink search then searches only the proteins with a target peptide at 1% FDR (PSM and peptide level) in it, instead of the whole FASTA (a peptide shared by several proteins brings them all). Those proteins are written to LinearProteins.fasta with their FASTA headers, each once. Far fewer peptide pairs to try, so a proteome-scale crosslink search is faster and needs less memory; a crosslink of a protein with no linear peptide is missed, the crosslink FDR is over the smaller database, and each spectrum file is read twice. Needs the linear search. |
| **Spectra for crosslinks** | The linear search runs on every spectrum file first; the crosslink search then leaves out every MS2 spectrum whose best linear match is a target peptide at 1% FDR: a spectrum a linear peptide explains is taken not to be a crosslink. Fewer spectra to search, so the crosslink search is faster; how much depends on the share of spectra the linear search identifies. A crosslink spectrum that a linear peptide also explains (one of the linear search's 1% false matches, or a chimeric spectrum) is not searched for crosslinks. With or without 'Proteins for crosslinks'; each spectrum file is read twice. Needs the linear search. |
| **Multivalent crosslinks** | Also search species held together by two or more linkers, up to the number set here (2-4 linkers per species): several links between two peptides (a2b), chains and branches of three or more peptides (a1b1c, a1b,b1c,b1d), and copies of one peptide (a2a, a1a1b, as at a homodimer interface). Non-cleavable linkers: each peptide's ions carry whatever hangs off its link residues, and every peptide needs its own linker-carrying ions. MS-cleavable linkers (DSSO, DSBU, cliXlink): every linker breaks, each peptide keeps a stub on each link residue and must show its peptide + stubs peaks (doublets, triplets); pieces freed by a single broken linker (b1c + stub) tell the arrangement (topology_peaks). Written to crosslinks.sage.tsv as link_type 'multivalent' with their topology and species, with their own FDR. The search space grows steeply: only for small protein sets. |

#### Cleavable linker fragments

| Option | What it does |
|---|---|
| **Short stub** | Lighter remnant left on a peptide (Da). DSSO: alkene 54.01056; DSBU: butyl amine 85.05276; cliXlink arm 1: alkene 54.01056. |
| **Long stub** | Heavier remnant left on the other side of the cleaved bond (Da). DSSO: sulfenic acid 103.99320; DSBU: butyl isocyanate 111.03203; cliXlink arm 1: sulfenic acid 103.99320. |
| **Additional stubs** | Other observed stub forms, comma separated, used when scoring each peptide. DSSO / cliXlink arm 1: thiol 85.98264 (the sulfenic acid minus water). Leave empty for none. |
| **Doublet spacing** | long - short: the mass gap between the two peaks of every stub-peptide doublet on this arm. |
| **Mass balance** | A cleavage splits the linker into a short and a long stub, so short + long (for an asymmetric linker: each arm's short stub + the other arm's long stub) must equal the linker mass, or the search will not start. |
| **Defaults** | Restore the preset stub masses of the selected reagent. |

#### Diagnostic ions

| Option | What it does |
|---|---|
| **Use in scoring** | On: when a diagnostic ion is found in a match's spectrum, its bonus is added to that match's FDR score (the weaker peptide's score). Targets and decoys get it alike, so the FDR stays valid, and a match whose spectrum lacks the ions keeps its score.<br>Off: the ions are still found, written to the diagnostic_ions column and drawn in the annotated spectra, and no score changes.<br>The presets give a bonus only where it was measured to help (about 1% more crosslinks at the same false share): IM-NH3 of DSS, BS3, DSG and BS2G, and K+thiol-NH3 of DSSO and cliXlink. |

#### Non-cleavable search engine

| Option | What it does |
|---|---|
| **Backend** | How non-cleavable crosslinks are searched:<br>• cpu (default): seed search + partner lookup; validated, and the faster for whole proteomes (above about 250,000 peptides, some 600 proteins)<br>• reflect: chain reflection on the CPU; reference for the GPU, slow<br>• gpu: chain reflection on the graphics card, in batches of spectra; 10-40x faster than cpu for complexes and small databases (needs a sage.exe with GPU support, the default)<br>• auto: gpu for databases up to 250,000 peptides when a real GPU is available, otherwise cpu |
| **Seed candidates** | cpu backend: linear peptides per spectrum used as seeds to find partners. Default 30; also the number of pairs rescored exactly by reflect/gpu. |
| **Chain survivors** | reflect/gpu backends: peptides kept per spectrum after the per-chain filter. Default 20000; raise it if you suspect missed links, lower it for speed. |
<!-- /options:crosslinking -->

<!-- pager -->
← [Scoring & output](scoring.md) · [Guide](README.md) · [Progress](progress.md) →
<!-- /pager -->
