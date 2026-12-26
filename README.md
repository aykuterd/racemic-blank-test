# A racemic blank test for chiral kinetics on a machine-learned formose reaction network: an audit of ReactionAtlas

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25340963.svg)](https://doi.org/10.5281/zenodo.25340963)

Code, derived tables and manuscript for the preprint of the same title
(Cem Aykut Erdoğdu, 2026). The manuscript is in `makale_A/makale_A.md` and
`makale_A/makale_A.pdf`. The revised manuscript, which adds treatments E and EM, is in
`makale_A/makale_A_v2.md` / `.pdf`, with its Supporting Information in `makale_A/makale_A_v2_SI.md` / `.pdf`.

The analysis audits the mirror symmetry of the ReactionAtlas formose network
(Gugler, Eissler, Kahouli and Müller, arXiv:2606.30778) and runs a racemic
blank test with its microkinetic model under four data treatments:
O (data as they are), S1 (energies of existing mirror pairs symmetrised),
M (missing mirror reactions added) and S2 (both). The revised manuscript adds two
treatments that share energies between mirror images instead of copying rate records:
E (energies shared) and EM (energies shared and missing mirror reactions added).

Script comments and console output are in Turkish; the manuscript is in English.

## Input data (not included)

- ReactionAtlas public dump, `reaction-atlas-public-20260714.sql.gz`,
  Zenodo doi:10.5281/zenodo.21358136 (CC BY 4.0, about 27 GB).
- ReactionAtlas code, https://github.com/mx-e/reaction-atlas, commit `d8e0ea2`
  (needed for the kinetic kernels and for MD-ET).

## Steps

```
pip install -r requirements.txt

python ayna/ayikla.py <dump.sql.gz> <tsv>             # stream 4 tables to TSV
python ayna/ayna_denetimi.py                          # compound-level mirror audit
python ayna/reaksiyon_denetimi.py <tsv>               # reaction mirror classes, barrier differences
python ayna/geometri.py <dump.sql.gz> <tsv>           # transition-state geometry matching
python ayna/geometri.py <dump.sql.gz> <tsv> akiral    # chiral TSs of achiral reactions
<md-et python> ayna/ml_ayna_sinamasi.py <tsv>/ts_geometri.pkl 500   # MD-ET reflection/rotation test

KINETIK_CIKTI=<out> python ayna/kinetik.py <tsv> <reaction-atlas> O S1 S2
KINETIK_CIKTI=<out>/M python ayna/kinetik.py <tsv> <reaction-atlas> M
KINETIK_CIKTI=<out>/E python ayna/kinetik.py <tsv> <reaction-atlas> E    # shared energies; same for EM
bash ayna/duyarlilik_enerji.sh                        # E and EM at 400 and 600 K (set V inside)
python ayna/enerji_denetimi.py                        # audits of E and EM (arguments: see file header)
python ayna/rasemat_toplami.py                        # changes in racemate sums (see file header)
python ayna/v2_analiz.py <tsv> <reaction-atlas> <out> # numbers of the revised manuscript
python ayna/elle_denge.py <tsv> <reaction-atlas>      # manual equilibria against the shared energies
KINETIK_ELLESIZ=1 KINETIK_CIKTI=<out>/EM_ellesiz python ayna/kinetik.py <tsv> <reaction-atlas> EM   # EM without the manual equilibria
python ayna/ellesiz_karsilastir.py <tsv> <reaction-atlas> <out>   # compares the two EM runs
python ayna/ortak_kume.py <data>                      # O vs S1 on common pairs (<data> holds tsv/, ra/, kinetik_cikti/)
python ayna/artan_ciftler.py <tsv> <reaction-atlas> <out>
python ayna/hakem_analizleri.py <tsv> <reaction-atlas> <out>     # barrier sources, equilibrium ee, ee clusters
python ayna/vektor_alani.py <tsv> <reaction-atlas>                # direct audit of the kinetic vector field (Table 1)
python ayna/ortak_envanter.py <tsv> <reaction-atlas> <out>       # treatments on a common species list
python ayna/revizyon_analizleri.py <tsv> <reaction-atlas> <out>  # cutoff sensitivity, InChI check, detailed balance, sugars
bash ayna/duyarlilik_yuk.sh                                    # 0.1 mM and random racemic start (set V inside)
python ayna/duyarlilik_ozet.py <tsv> <reaction-atlas> <out>      # summary of all sensitivity runs
python ayna/kesin_denetim.py <tsv> <reaction-atlas>              # exact coefficient test and builder parity
python ayna/esik_duyarliligi.py <tsv> <reaction-atlas> <out>     # concentration-threshold sensitivity
python makale_A/sekiller.py <tsv> <out>               # figures and numbers
python makale_A/pdf_yap.py                            # manuscript PDF (uses Google Chrome headless)
```

Each kinetic run integrates to 10^8 s and takes 45 to 80 minutes on a laptop.

## Included results

- `ayna/sonuclar/`: per-compound, per-reaction and per-transition-state tables.
- `results/kinetik/`: ee time series and summaries for O, S1, S2 (`kinetik_*.npz`,
  `kinetik_ee.csv`), M (`M/`), E (`E/`), EM (`EM/`) and EM
  without the manual equilibria (`EM_ellesiz/`), so the figures can be redrawn without rerunning the kinetics.
- `results/duyarlilik/`: ee summaries of the sensitivity runs.
- `makale_A/sekiller/`: Figures 1 to 4 (PNG and PDF; `v2_*` belong to the revised manuscript), `makale_A/sayilar.txt`: numbers quoted in the text.

## License

Code: MIT (see `LICENSE`). Manuscript text, figures and derived tables: CC BY 4.0.
The derived tables are computed from ReactionAtlas data (CC BY 4.0, Gugler et al.).
