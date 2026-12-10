# What this rebuild changes

This package is the code set for the manuscript, rebuilt from the version uploaded to GitHub on 8 December 2026. The GitHub repository could not be re-read while this package was made (it is private, and the machine used for the rebuild had no GitHub session), so the comparison below is against the 8 December upload, not against the repository's current state.

## For the GitHub upload

This copy is laid out for the public repository. It differs from the working package in five ways, and none of them touches the analysis:

1. One flat folder, `Mpro-evolution-analysis`, with no subfolder. The four programs that sat in `extra/` are now beside the rest, and the note that explained them is Section 6 of the README.
2. Every program is a `.py` file, so the `.py.txt` copy step is gone from the README and from the command line in five headers (29, 30, 31 step 14c, 32, 33).
3. `6M2Q.pdb` is not included: it is a public RCSB download. The README gives the URL and says which programs fetch it themselves and which need it in the folder.
4. Program 44 sets the panel C y-axis label to "Posterior of Cys (orange) or Ala (blue)", which is what the submitted Figure 5 carries. The bars are unchanged.
5. The check values, the program numbering and the analysis code are as described below.

## Changed

1. **README rewritten.** It now gives the manuscript title, a table of which program produces which figure, table and section, the inputs each step needs and where they come from, the run order, and the software versions of Supplementary Methods S8. It also states the one thing the old README left out: the programs were stored as `.py.txt` and needed a `.py` copy before Python would run them (in this repository copy they are already `.py`; see above).
2. **Program 41, check values.** The printed reference ranges were three manuscript versions old. They are now the ranges reported in Section 3.4 (10-residue blocks 0.546 to 0.550 with ESM features and 0.521 to 0.526 without; 40-residue blocks 0.535 to 0.540 with). The figure is unaffected: these values are only printed next to the recomputed ranges, and the recomputed values are unchanged.
3. **Program 42, outputs.** Its header now lists `FigureS2`, which it has always written and which neither the old header nor the old README mentioned.
4. **Program 33, inputs.** Its header now says where `aln.fasta` and `r4_wbt.ufboot` come from: program 47 writes both, from the step 6 files of program 12. Without this the Figure S5 chain could not be followed.
5. **Program 44, inputs.** The README entry now says that Figure 5A needs `step6_iq.treefile` and `step6_rooted.fasta` from program 12, and that panel C needs `step6d_robustness_summary.csv` from program 47. The old README entry did not.
6. **Program 39, header.** It said "figure programs 40 to 44". Program 40 no longer exists (program 49 replaced it) and the module is now used by 41 to 45 and 49 to 51.
7. **`aln.clustal` added.** A copy of `ALIGNMENT.clustal` under the name programs 43 and 45 read, so neither needs a manual copy step.
8. **`requirements.txt` added**, with the versions of Supplementary Methods S8 plus `requests`, `remotezip` and `Pillow`, which the download and image steps import and which S8 does not list.
9. **Wording addressed to the author removed** from eight headers (programs 12, 29, 30, 31, 32, 33, 43 and 53 said "send me", "tell me" or "the file you gave"). The check values are unchanged.
10. **Program 31 (graphical abstract) given a check line**, since the manuscript's data and code availability statement says every program header carries one. That program now sits in `extra/` in the working package, and beside the other programs in this repository copy.
11. **Four programs moved to `extra/`** (merged into the single folder in this repository copy): 26 and 27 (the earlier presentation figures, which use a different figure numbering), 31 (graphical abstract, not a manuscript figure) and 36 (a seed check of program 19, superseded by the five seeds of program 41). None of them is used by the manuscript. Nothing was deleted.

12. **Program 41, CSV header.** `figure2_numbers.csv` was written with a positional header (0, 1, 2, 3, 4, 5). It now has column names (panel, measure, item, rho, lo, hi). The values are unchanged.

## Unchanged, deliberately

- **Program numbering.** The numbers run 01 to 53 with gaps (34, 37, 40 were retired earlier). They are kept because they are the identifiers in the headers, in the check values and in earlier runs. The mapping to the manuscript's seven Methods subsections and ten Results subsections is in the README instead.
- **`.py.txt` file names.** They were the author's working convention for sending the files as messages. In this repository copy the files are `.py` (see "For the GitHub upload" above).
- **All analysis code.** No calculation was touched. The only code change in the whole set is the printed reference values of program 41 (item 2), which do not enter any figure or number.
- **All check values** except those in item 2. Each was compared with the manuscript and the supplement and they agree.

## Still open, for the author to decide

- The repository must be public at submission: the manuscript's data and code availability statement points to it.
- A licence file is not included. Choosing one is the author's decision.
