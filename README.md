# A racemic blank test for chiral kinetics on a machine-learned formose reaction network: an audit of ReactionAtlas

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25340963.svg)](https://doi.org/10.5281/zenodo.25340963)

Code, derived tables and manuscripts (Cem Aykut Erdoğdu, 2026).

- `makale_A/makale_A.md` / `.pdf`: first version, posted as a preprint.
- `makale_A/makale_A_v2.md` / `.pdf`: revised manuscript on auditing and repairing mirror symmetry and
  detailed balance, with its Supporting Information in `makale_A/makale_A_v2_SI.md` / `.pdf`.

The analysis audits the mirror symmetry of the ReactionAtlas formose network
(Gugler, Eissler, Kahouli and Müller, arXiv:2606.30778), repairs it, and runs a racemic
blank test with its microkinetic model.

| Treatment | Rates of mirror-related reactions | Missing mirror reactions added |
|---|---|---|
| O | as distributed | no |
| S1 | lower-barrier rate record copied to both | no |
| E | rebuilt from energies shared by mirror images | no |
| M | as distributed | yes |
| S2 | as S1 | yes |
| EM | as E | yes |

Variants of EM (`ayna/hakem_hesaplari.sh`): `EMyol` counts the two enantiomeric paths of a self-mirror
reaction with a chiral transition state; `EMkirp` caps each rate constant separately, as S2 does; `EMsil01`,
`EMsil10` and `EMgur` are damaged on purpose (1% or 10% of the mirror pairs lose one member; 0.5 kcal/mol
independent noise on the energy of every chiral species) to test the audits. The `korunum_*` runs leave out the
reactions that do not conserve charge or atoms as written.

Script comments and console output are in Turkish; the manuscript is in English.

## Input data (not included)

- ReactionAtlas public dump, `reaction-atlas-public-20260714.sql.gz`,
  Zenodo doi:10.5281/zenodo.21358136 (CC BY 4.0, about 27 GB).
- ReactionAtlas code, https://github.com/mx-e/reaction-atlas, commit `d8e0ea2`
  (needed for the kinetic kernels and for MD-ET).

## Steps

`<tsv>` is the folder of extracted tables, `<reaction-atlas>` the cloned code and `<out>` the folder of
kinetic results. The shell scripts expect all three under one folder, given by the environment
variable `V` (`$V/tsv`, `$V/ra`, `$V/kinetik_cikti`), with a Python environment in `$V/venv`.

```
pip install -r requirements.txt

python ayna/ayikla.py <dump.sql.gz> <tsv>             # stream 4 tables to TSV
python ayna/ayna_denetimi.py                          # compound-level mirror audit
python ayna/reaksiyon_denetimi.py <tsv>               # reaction mirror classes, barrier differences
python ayna/geometri.py <dump.sql.gz> <tsv>           # transition-state geometry matching
python ayna/geometri.py <dump.sql.gz> <tsv> akiral    # chiral TSs of achiral reactions
python ayna/atom_eslesme_siniri.py <tsv> 3000         # is the atom-map limit ever reached?
<md-et python> ayna/ml_ayna_sinamasi.py <tsv>/ts_geometri.pkl 500   # MD-ET reflection/rotation test

KINETIK_CIKTI=<out> python ayna/kinetik.py <tsv> <reaction-atlas> O S1 S2
KINETIK_CIKTI=<out>/M python ayna/kinetik.py <tsv> <reaction-atlas> M
KINETIK_CIKTI=<out>/E python ayna/kinetik.py <tsv> <reaction-atlas> E    # shared energies; same for EM
V=<data> bash ayna/duyarlilik_enerji.sh                     # E and EM at 400 and 600 K 
V=<data> bash ayna/duyarlilik.sh                      # 400 and 600 K, tolerances, mean barrier
V=<data> bash ayna/duyarlilik_tohum.sh                # runs started from the seed species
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
V=<data> bash ayna/duyarlilik_yuk.sh                           # 0.1 mM and random racemic start
python ayna/duyarlilik_ozet.py <tsv> <reaction-atlas> <out>      # summary of all sensitivity runs
python ayna/kesin_denetim.py <tsv> <reaction-atlas>              # exact coefficient test and builder parity
python ayna/esik_duyarliligi.py <tsv> <reaction-atlas> <out>     # concentration-threshold sensitivity
python ayna/yerli_ciftler.py <tsv> <reaction-atlas> <out>        # all runs, pairs with both enantiomers in O
python ayna/durum_denetimi.py <tsv> <reaction-atlas>             # audits of the EM variants before integration
V=<data> bash ayna/hakem_hesaplari.sh                            # EM variants and conservation runs
python ayna/hakem_karsilastir.py <tsv> <reaction-atlas> <out>    # compares them with the main runs
python makale_A/sekiller.py <tsv> <out>               # figures and numbers
python makale_A/pdf_yap.py                            # manuscript PDF (uses Google Chrome headless)
```

Each kinetic run integrates to 10^8 s and takes about 45 minutes to 2.5 hours on a laptop.

## Included results

- `ayna/sonuclar/`: per-compound, per-reaction and per-transition-state tables.
- `results/kinetik/`: ee time series and summaries for O, S1, S2 (`kinetik_*.npz`,
  `kinetik_ee.csv`), M (`M/`), E (`E/`), EM (`EM/`) and EM
  without the manual equilibria (`EM_ellesiz/`), so the figures can be redrawn without rerunning the kinetics.
- `results/kinetik/hakem/`: the variants (path counting, directional cap, conservation filter, deliberate damage), one folder per run.
- `ayna/sonuclar/durum_denetimi.txt`, `hakem_karsilastir.txt`, `yerli_ciftler.txt`: audits and comparisons of the variants, and the results on native pairs.
- `results/duyarlilik/`: ee summaries of the sensitivity runs.
- `makale_A/sekiller/`: Figures 1 to 4 (PNG and PDF; `v2_*` belong to the revised manuscript), `makale_A/sayilar.txt`: numbers quoted in the text.

## License

Code: MIT (see `LICENSE`). Manuscript text, figures and derived tables: CC BY 4.0.
The derived tables are computed from ReactionAtlas data (CC BY 4.0, Gugler et al.).
