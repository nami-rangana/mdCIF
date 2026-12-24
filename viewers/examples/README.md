# Example MDShO files

34 ready-made MDShO files, for trying the ChimeraX and PyMOL plugins without making a file
yourself. Each file sums up one published molecular dynamics (MD) simulation from the
[MDDB](https://mdposit.mddbr.eu), the public archive of simulations, and is named after the
PDB ID of its protein: `2GB1.cif`, `1UBQ.cif`, and so on. Every file comes from a different
PDB entry.

Each file holds:

- **models**: one typical structure for each **state** the protein visited (2 or 3 states
  per file, all clearly different);
- **modes**: the three largest motions of each state, and of the whole simulation;
- **a map of all frames** on the three largest motions (the landscape of the plugins'
  analysis window);
- **provenance**: where the simulation comes from, who ran it, and how.

## Open one

Install the plugins first, as shown in the *Plugin Quick Guide* ([`../view.tex`](../view.tex)).
Then use **File > Open...** and pick a file in this folder, or type the commands below.
`/path/to/mdCIF` stands for the folder of your copy of the repository.

ChimeraX:

```
open /path/to/mdCIF/viewers/examples/2GB1.cif
mdsho modes
```

PyMOL:

```
load /path/to/mdCIF/viewers/examples/2GB1.cif, gb1
mdsho_modes gb1
```

Good first files:

- `2GB1.cif`: protein G B1 domain (GB1), the protein of the quick guides. Three states of
  similar size.
- `4JUY.cif`: two states of the same size, far apart.
- `3BH4.cif`, `1J7G.cif`: three states each.
- `1UBQ.cif`: ubiquitin.

## The files

States are listed largest first, as a share of the frames. Click an MDDB entry to see the
original simulation.

| File | Protein (source organism) | Part simulated | MDDB entry | Simulation | States (share of frames) | Size |
|---|---|---|---|---|---|---|
| [`1BD3.cif`](1BD3.cif) † | Uracil phosphoribosyltransferase (*Toxoplasma gondii*) | domain 1bd3A00, 224 res. | [MD-A007ZX](https://mdposit.mddbr.eu/#/id/MD-A007ZX/overview) | mdCATH, 320 K, 440 ns | 2: 72 / 28 % | 357 KB |
| [`1BJA.cif`](1BJA.cif) | Transcription regulatory protein MotA (phage T4) | domain 1bjaA00, 95 res. | [MD-A0086Y](https://mdposit.mddbr.eu/#/id/MD-A0086Y/overview) | mdCATH, 320 K, 450 ns | 2: 81 / 19 % | 160 KB |
| [`1BW3.cif`](1BW3.cif) | Barwin, a barley seed protein (*Hordeum vulgare*) | domain 1bw3A00, 125 res. | [MD-A00835](https://mdposit.mddbr.eu/#/id/MD-A00835/overview) | mdCATH, 320 K, 440 ns | 2: 55 / 45 % | 205 KB |
| [`1CQ3.cif`](1CQ3.cif) | Viral chemokine inhibitor (cowpox virus) | domain 1cq3A00, 224 res. | [MD-A008FS](https://mdposit.mddbr.eu/#/id/MD-A008FS/overview) | mdCATH, 320 K, 430 ns | 2: 74 / 26 % | 346 KB |
| [`1CQY.cif`](1CQY.cif) | Beta-amylase, starch-binding domain (*Bacillus cereus*) | whole PDB chain, 99 res. | [MD-A0007O](https://mdposit.mddbr.eu/#/id/MD-A0007O/overview) | MoDEL, 300 K, 500 ns | 2: 59 / 41 % | 298 KB |
| [`1CQZ.cif`](1CQZ.cif) | Epoxide hydrolase (mouse) | domain 1cqzB02, 80 res. | [MD-A008FT](https://mdposit.mddbr.eu/#/id/MD-A008FT/overview) | mdCATH, 320 K, 450 ns | 2: 81 / 19 % | 167 KB |
| [`1EX0.cif`](1EX0.cif) † | Coagulation factor XIII A chain (human) | domain 1ex0A03, 114 res. | [MD-A008NF](https://mdposit.mddbr.eu/#/id/MD-A008NF/overview) | mdCATH, 320 K, 450 ns | 2: 87 / 13 % | 192 KB |
| [`1HYO.cif`](1HYO.cif) | Fumarylacetoacetate hydrolase (mouse) | domain 1hyoA01, 113 res. | [MD-A009DJ](https://mdposit.mddbr.eu/#/id/MD-A009DJ/overview) | mdCATH, 320 K, 450 ns | 2: 83 / 17 % | 204 KB |
| [`1I9D.cif`](1I9D.cif) | Arsenate reductase (*Escherichia coli*) | domain 1i9dA00, 138 res. | [MD-A009E3](https://mdposit.mddbr.eu/#/id/MD-A009E3/overview) | mdCATH, 320 K, 440 ns | 2: 81 / 19 % | 226 KB |
| [`1ID3.cif`](1ID3.cif) | Histone H4, from a nucleosome (yeast) | domain 1id3B00, 79 res. | [MD-A009EE](https://mdposit.mddbr.eu/#/id/MD-A009EE/overview) | mdCATH, 320 K, 440 ns | 2: 93 / 7 % | 143 KB |
| [`1J7G.cif`](1J7G.cif) | D-tyrosyl-tRNA(Tyr) deacylase (*Haemophilus influenzae*) | domain 1j7gA00, 144 res. | [MD-A009FZ](https://mdposit.mddbr.eu/#/id/MD-A009FZ/overview) | mdCATH, 320 K, 450 ns | 3: 45 / 44 / 11 % | 323 KB |
| [`1SEF.cif`](1SEF.cif) | Conserved hypothetical protein (*Enterococcus faecalis*) | domain 1sefA02, 119 res. | [MD-A009VG](https://mdposit.mddbr.eu/#/id/MD-A009VG/overview) | mdCATH, 320 K, 440 ns | 2: 87 / 13 % | 208 KB |
| [`1SFK.cif`](1SFK.cif) | Core protein (Kunjin virus) | domain 1sfkA00, 73 res. | [MD-A009VJ](https://mdposit.mddbr.eu/#/id/MD-A009VJ/overview) | mdCATH, 320 K, 450 ns | 2: 62 / 38 % | 131 KB |
| [`1UBQ.cif`](1UBQ.cif) | Ubiquitin (human) | whole PDB chain, 76 res. | [MD-A00142](https://mdposit.mddbr.eu/#/id/MD-A00142/overview) | MoDEL, 300 K, 1 µs | 2: 80 / 20 % | 263 KB |
| [`2BHZ.cif`](2BHZ.cif) | Maltooligosyltrehalose trehalohydrolase (*Deinococcus radiodurans*) | domain 2bhzA04, 72 res. | [MD-A00B2Q](https://mdposit.mddbr.eu/#/id/MD-A00B2Q/overview) | mdCATH, 320 K, 450 ns | 2: 85 / 15 % | 157 KB |
| [`2FKI.cif`](2FKI.cif) | Protein YjbR (*Escherichia coli*) | domain 2fkiA00, 118 res. | [MD-A00B9Z](https://mdposit.mddbr.eu/#/id/MD-A00B9Z/overview) | mdCATH, 320 K, 500 ns | 2: 69 / 31 % | 201 KB |
| [`2GA1.cif`](2GA1.cif) | Protein of unknown function DUF433 (*Anabaena variabilis*) | domain 2ga1A02, 71 res. | [MD-A00C2T](https://mdposit.mddbr.eu/#/id/MD-A00C2T/overview) | mdCATH, 320 K, 500 ns | 2: 91 / 9 % | 132 KB |
| [`2GB1.cif`](2GB1.cif) | Protein G, B1 domain (GB1) (*Streptococcus*) | whole PDB chain, 56 res. | [MD-A000GI](https://mdposit.mddbr.eu/#/id/MD-A000GI/overview) | MoDEL, 300 K, 1 µs | 3: 42 / 32 / 26 % | 267 KB |
| [`2I74.cif`](2I74.cif) | Peptide:N-glycanase (PNGase) (mouse) | domain 2i74A00, 180 res. | [MD-A00AAV](https://mdposit.mddbr.eu/#/id/MD-A00AAV/overview), MD 6 | mdCATH, 348 K, 500 ns | 2: 55 / 45 % | 300 KB |
| [`2LKN.cif`](2LKN.cif) | AH receptor-interacting protein (human) | domain 2lknA00, 165 res. | [MD-A00AG5](https://mdposit.mddbr.eu/#/id/MD-A00AG5/overview) | mdCATH, 320 K, 500 ns | 2: 60 / 40 % | 269 KB |
| [`2PJP.cif`](2PJP.cif) | Selenocysteine-specific elongation factor SelB (*Escherichia coli*) | domain 2pjpA02, 61 res. | [MD-A00AMO](https://mdposit.mddbr.eu/#/id/MD-A00AMO/overview) | mdCATH, 320 K, 500 ns | 2: 74 / 26 % | 121 KB |
| [`2RBL.cif`](2RBL.cif) | Tenascin (human) | domain 2rblA02, 61 res. | [MD-A00AOZ](https://mdposit.mddbr.eu/#/id/MD-A00AOZ/overview) | mdCATH, 320 K, 500 ns | 2: 59 / 41 % | 120 KB |
| [`3A35.cif`](3A35.cif) | Lumazine protein (*Photobacterium kishitanii*) | domain 3a35A02, 92 res. | [MD-A00AZM](https://mdposit.mddbr.eu/#/id/MD-A00AZM/overview) | mdCATH, 320 K, 500 ns | 2: 78 / 22 % | 165 KB |
| [`3BH4.cif`](3BH4.cif) | Alpha-amylase (*Bacillus amyloliquefaciens*) | domain 3bh4A03, 87 res. | [MD-A00BBP](https://mdposit.mddbr.eu/#/id/MD-A00BBP/overview) | mdCATH, 320 K, 500 ns | 3: 52 / 26 / 22 % | 227 KB |
| [`3QE5.cif`](3QE5.cif) | Cell-surface adhesin PAc (*Streptococcus mutans*) | domain 3qe5A01, 149 res. | [MD-A00BRI](https://mdposit.mddbr.eu/#/id/MD-A00BRI/overview) | mdCATH, 320 K, 500 ns | 2: 74 / 26 % | 268 KB |
| [`3VPD.cif`](3VPD.cif) | Ribosomal protein S6 modification protein (*Thermus thermophilus*) | domain 3vpdA03, 109 res. | [MD-A00BX2](https://mdposit.mddbr.eu/#/id/MD-A00BX2/overview) | mdCATH, 320 K, 500 ns | 2: 89 / 11 % | 197 KB |
| [`3W0L.cif`](3W0L.cif) | Glucokinase regulatory protein (*Xenopus laevis*) | domain 3w0lB03, 134 res. | [MD-A00BXN](https://mdposit.mddbr.eu/#/id/MD-A00BXN/overview) | mdCATH, 320 K, 500 ns | 3: 77 / 15 / 8 % | 335 KB |
| [`4C0A.cif`](4C0A.cif) † | IQ motif and SEC7 domain-containing protein 1 (human) | domain 4c0aA02, 118 res. | [MD-A0084E](https://mdposit.mddbr.eu/#/id/MD-A0084E/overview) | mdCATH, 320 K, 500 ns | 3: 55 / 32 / 13 % | 284 KB |
| [`4DNX.cif`](4DNX.cif) | Sulfate adenylyltransferase (*Allochromatium vinosum*) | domain 4dnxA01, 193 res. | [MD-A008GC](https://mdposit.mddbr.eu/#/id/MD-A008GC/overview) | mdCATH, 320 K, 500 ns | 2: 70 / 30 % | 315 KB |
| [`4JMF.cif`](4JMF.cif) | Probable chaperone (*Pseudomonas aeruginosa*) | domain 4jmfB00, 116 res. | [MD-A008TA](https://mdposit.mddbr.eu/#/id/MD-A008TA/overview) | mdCATH, 320 K, 500 ns | 2: 84 / 16 % | 198 KB |
| [`4JUY.cif`](4JUY.cif) | E3 ubiquitin-protein ligase RNF31 (human) | domain 4juyB00, 188 res. | [MD-A008TN](https://mdposit.mddbr.eu/#/id/MD-A008TN/overview) | mdCATH, 320 K, 500 ns | 2: 53 / 47 % | 317 KB |
| [`4O30.cif`](4O30.cif) | Histone-lysine N-methyltransferase ATXR6 (castor bean) | domain 4o30B00, 216 res. | [MD-A008VJ](https://mdposit.mddbr.eu/#/id/MD-A008VJ/overview) | mdCATH, 320 K, 500 ns | 3: 85 / 9 / 6 % | 501 KB |
| [`4P02.cif`](4P02.cif) | Cellulose synthase subunit A (*Rhodobacter sphaeroides*) | domain 4p02A02, 242 res. | [MD-A00A80](https://mdposit.mddbr.eu/#/id/MD-A00A80/overview) | mdCATH, 320 K, 500 ns | 2: 69 / 31 % | 421 KB |
| [`5G6V.cif`](5G6V.cif) | Cyclin-dependent kinase 16 (human) | domain 5g6vA01, 83 res. | [MD-A009AF](https://mdposit.mddbr.eu/#/id/MD-A009AF/overview) | mdCATH, 320 K, 500 ns | 2: 60 / 40 % | 162 KB |

† Not superposed on its PDB entry (see [Good to know](#good-to-know)).

**Simulations.** mdCATH: single protein domains in water, ACEMD, CHARMM22\* force field,
TIP3P water, one frame per ns (430–500 frames). MoDEL: whole PDB chains in water, Amber 8,
Amber parm99 force field, TIP3P water, about 10,000 frames spread over the run. All are plain MD
(no enhanced sampling). Each file's own record of its run: `mdsho info 2GB1.cif`.

## How they were made

The same five steps for every file. The commands are those of the *Create Quick Guide*
([`../../examples/create/create.tex`](../../examples/create/create.tex)): Section 2 for the
download, Section 4 for HELM.

1. **Choose a simulation** in the MDDB (see [How the proteins were chosen](#how-the-proteins-were-chosen)).
2. **Download it.** `mdsho fetch` downloads the protein's heavy atoms (no hydrogens, no water)
   and at most 10,000 frames spread over the whole run, and writes the provenance file from
   the MDDB record.
3. **Group the frames into states with HELM** (the clustering method of
   [MDANCE](https://github.com/mqcomplab/MDANCE)):
   1. The frames are superposed, and their Cα atoms (one per residue) are compared.
   2. **NANI** (a k-means method of MDANCE) sorts the frames into many small groups: one for
      every 10 frames, at most 60 (50 groups for a 500-frame run).
   3. **HELM** merges the two most similar groups, again and again, until one group is left.
      At every step it scores the grouping with two indices: Davies–Bouldin (DBI, lower is
      better) and Calinski–Harabasz (CHI, higher is better).
   4. **The number of states** is a number that MDANCE suggests from both scores, between 2
      and 8, with every state holding at least 3% of the frames. (For 1ID3 only the DBI
      suggested it, for 1UBQ only the CHI.)
   5. Every frame gets the number of its state: the labels file.
4. **Write the file.** `mdsho build` with the labels. For each state it keeps the most typical
   frame (the medoid) as a model, superposed on the PDB entry (except the three files marked
   †), and computes the state's three largest modes (plain PCA on the Cα atoms).
5. **Check the file.** `mdsho validate`: all 34 files answer
   `valid (PDBx + IHM + MDShO dictionaries, 77 data rules, mode checks)`.

NANI and HELM ran with MDANCE 0.5.0, through the same functions and settings as its scripts
`nani/assign_labels.py`, `helm/run_helm.py` and `helm/assign_labels.py`, in one batch script
for all 34 files.
