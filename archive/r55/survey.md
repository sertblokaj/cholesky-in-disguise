# Survey of applied use of data-chosen regimes (r55, 27 November 2026)

## Query

OpenAlex full-text search, works published since 2004:

("identification through heteroskedasticity" OR "identification via heteroskedasticity" OR "identification through heteroscedasticity" OR "Rigobon and Sack") AND ("rolling variance" OR "rolling window" OR "rolling standard deviation" OR "moving window" OR "standard deviation above") AND (regime OR regimes)

Result: 117 works. Most cite Rigobon and Sack without applying their regime rule. The 18 works whose titles and abstracts suggested an application were screened by reading the full text where it could be fetched. Seven could be read, two of them (Grisse 2020; Hudepohl, van Lamoen and de Vette) only as an abstract or summary. The other 11 returned bot-check pages or client errors (EconStor, ScienceDirect, SSRN, Wiley, PMC) and were not retrieved by other means. This is a targeted review, not a census.

## Classification of the works that could be read

| Work | Heteroskedasticity identification | Regime definition | Window |
|---|---|---|---|
| Furlanetto (2011, IJCB) | yes, Rigobon-Sack | data-chosen: four regimes from residual volatility | 30-day rolling variance; high if above mean + 1 s.d. (0.5 s.d. for Norway, Sweden, UK); centering not stated |
| Rahman (2025, J. Economics and Finance) | yes, following Rigobon (2003) and Wright (2012) | data-chosen: rolling-variance rule of Rigobon-Sack type | 4-week rolling variance of residuals; high if above mean + 1 s.d.; centering not stated |
| Angelini, Bacchiocchi, Caggiano and Fanelli (JAE, 2018 online / 2019) | yes, regime-varying SVAR | break dates read from rolling variance plots, then Chow tests | 10- and 15-year rolling plots, descriptive only |
| Mili et al. (2025, J. Economic Studies) | yes, extends Rigobon (2003) | Bai-Perron and Chow break tests | none |
| Bua and Trecroci (2018) | yes | latent Markov-switching states, ML | none |
| Grisse (2020, SNB WP 2020-02) | no (abstract only) | - | - |
| Hudepohl, van Lamoen and de Vette (DNB WP 660) | no (summary only) | - | - |

Not readable: Guidolin, Massagli and Pedio (SSRN 3458310); Hachula and Rieth (2017); Forti Grazzini and Rieth (2017); Ravn (2012); Soenen and Vander Vennet; Herwartz and Morales-Arias (2010); Fratzscher, Schneider and Van Robays (SSRN 2277448); Boer, Menkhoff and Rieth (2022, JAE); Demir (2014); Siklos (2007); Rahman and Serletis (2023).

None of the readable works states whether the rolling window is centered, trailing or lagged.
