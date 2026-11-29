# Research archive

The original scripts behind the tables of the paper, with their saved output (`*.txt`). They were written for exploration, not as a polished package; the clean, documented versions of the core tools are in `src/ddregimes` and `replication/`.

Run them from this folder, for example `python3 r47/m1.py`.

| Folder | Content | Paper |
|---|---|---|
| r40 | exact population moments for Student-t shocks (`exact.py`), fat-tail table, window rules, tug of war | Tables 2, 4; Figures 2, 3 |
| r41 | many regimes, four-regime symmetric root, first-order bias | Section 3.7, Table 7 (second block) |
| r42 | numerical check of the fat-tail rate (Student-t and Lomax) | Proposition 3 |
| r43 | Rigobon-Sack published moments (t3), calibrated simulation and null benchmarks (c1), threshold sensitivity (t7, t8) | Section 6.1 |
| r45 | re-estimation on daily data (needs the Ehrmann-Fratzscher-Rigobon file: `bash r45/run.sh p1.py /path/to/ECBData.csv`) | Section 6.2 |
| r46 | shared volatility, calibrated daily design, placebo power | Section 5.6, Table 8 |
| r47 | monthly emerging-market panel (`m1.py`) and monthly-size simulations (`m2.py`) | Section 6.3, Section 5.7, Table 9 |
| r49 | within-regime illustration, no-heteroskedasticity Monte Carlo of version 1.0 (`mc.txt` holds the version 1.0 Table 3, computed with fewer replications; version 1.1 uses `replication/t2`), equal loadings | earlier versions of Tables 1, 3 |
| r55 | donut window: simulations, large-sample check, horse race with Markov-switching ML and ICA, bootstrap coverage, re-estimation of the daily US data and of the emerging market panel, permutation test (run from this folder, e.g. `python3 r55/app_em.py`; `r55/app_rs.py` needs the daily data file as argument; `app_em.py` and `app_em_perm.py` also use the modules in cases, r11, r12 and r47; `survey.md` records the literature query and classification; replication counts are given in each script and output file) | Section 7, Tables 15-18 |
| cases, r11, r12 | data loader and helper modules used by r47 and r55 | |
| data | World Bank GEM series (CC BY 4.0), US CPI and Brent price files used by the loader | |

Fixed random seeds are set inside each script. Tables 1, 3 and 6, the first block of Table 7 and Section 5.5 are produced by the scripts in `replication/`; Appendix C of the paper lists the source of every result.
