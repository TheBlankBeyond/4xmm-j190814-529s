# Recurrent 529 s X-ray modulation from 4XMM J190814.1+070027[^xmm]

The Blank Beyond · Preliminary archival research note · Version 1.2

## Abstract

We report recurrent X-ray modulation near 529 s from the Galactic-plane source 4XMM J190814.1+070027 in archival XMM-Newton, Suzaku, and XRISM observations spanning 2003–2024. A joint fit to three XRISM Xtend visits gives a period of 529.169 s (profile-likelihood interval 529.160–529.178 s for the adopted pulse model). The XMM-Newton pulse profile favors 529 s as the waveform fundamental. The iron K spectrum and energy dependence of the modulation favor a magnetic accreting white dwarf, potentially an intermediate polar. An accreting neutron star remains viable.

## Observations and timing

The adopted ICRS position is (287.05896°, +7.00765°). The source is also catalogued as XMMU J190814.1+070028 and 5XMM J190814.2+070027. We selected 0.5–10 keV events within radii of 22″ for EPIC, 90″ for XIS, and 60″ for Xtend. We applied spacecraft-orbit barycentric corrections to event times and detector-specific good-time intervals. We estimated periods using a two-harmonic likelihood that accounts for uneven exposure in pulse phase. Exposure-corrected epoch folding recovered comparable periods from the same events.

| Observation | Events in source aperture | Period (s) | Profile interval (s) |
| --- | ---: | ---: | ---: |
| XMM-Newton EPIC 0830450101 (2018) | 5,446 | 529.298 | 529.239–529.358 |
| Suzaku XIS0/3 508001010 (2013) | 792 | 529.053 | 528.980–529.127 |
| XRISM Xtend 300013010 / 020 / 030 (2024) | 5,975 | 529.169 | 529.160–529.178 |

The intervals are defined by Δ(−2 ln L) = 1 for the period and are conditional on the event selection and pulse model. A three-harmonic EPIC fit gives 529.199 s, and a harder-band XIS selection gives 529.177 s. A separate implementation gives 529.31 ± 0.10 s for 2018 EPIC and 529.172 ± 0.015 s for a constant-period fit across epochs dominated by Xtend. These data support a common ephemeris across the 13-day Xtend sequence. The observations establish recurrence over 21 years without a phase connection across that baseline or a reliable measurement of period evolution.

We also recover the modulation in the historical XMM-Newton observations 0085200301 and 0085200401. We find no convincing recovery in XMM-Newton 0085200501 or Suzaku 505008010. The three EPIC cameras share one observing window. Suzaku and XRISM provide independent observations tested at a period selected from earlier data. The prespecified XRISM test yielded supporting evidence.

In each of two sets of 1,000 simulations, we resampled arrival times within the good-time intervals while preserving event counts in blocks of approximately 2.1 or 8.5 ks. Over the selected period window of 528.49–529.99 s, the observed maximum was matched or exceeded in 0 trials for XMM-Newton, 1 or 2 trials for Suzaku depending on block size, and 0 trials for XRISM. These finite counts describe a targeted test under the adopted null. The blind-survey false-alarm probability is undetermined. Pulsed-power maps and background comparisons support association with the catalogued source. The XIS chip edge limits the precision of the Suzaku localization and flux inference.

The 2018 EPIC pulse shape favors a fundamental near 529 s over a 264.6 s fundamental. The second harmonic dominates some other observations. Rotation and a spin–orbit beat remain possible explanations of the 529 s modulation. The feature at 554.7 s is consistent with leakage from the observing window. The 3.6 h feature in 2018 EPIC missed a prespecified significance threshold and was not corroborated by Xtend. A fourth Xtend exposure (201061010) placed the target near a chip edge in the calibration-source region and was uninformative for the 3.6 h test. The orbital period remains undetermined.

![Trial-period scans and folded X-ray profiles for EPIC, XIS and Xtend.](figures/fig1_timing_profiles.png)

**Figure 1. Timing and pulse profiles.** The left panels show the summed two-harmonic Fourier statistic Z²₂ for the source aperture (solid) and background ring (dashed). The right panels show counts folded at 529.17 s and divided by the expectation from the observing windows. The profiles include background and use a separate phase zero for each observatory.

![Pulsed-power maps for EPIC, XIS and Xtend, with the EPIC iron-band count spectrum.](figures/fig2_localization_and_iron_counts.png)

**Figure 2. Source association and iron-band emission.** The upper panels and lower-left panel map pulsed power in overlapping apertures at a fixed trial period. Crosses mark the catalogue position and circles mark the map maxima. The lower-right panel shows the net EPIC counts compared with a local continuum and a line-emission model using approximate energy redistribution.

## Spectroscopy and physical interpretation

We fitted detector-response-folded models to the 2018 EPIC spectra, nine EPIC spectra from 2003–2004, and a combined 466 ks Xtend spectrum from 2024. Fits with a partially covered power-law continuum give emission features near 6.40, 6.70, and 6.97 keV with consistent fluxes across the three data sets. Under this model, the equivalent widths in energy order are approximately (173, 102, 122) eV in 2018 EPIC and (173, 79, 80) eV in Xtend. The conditional 90% uncertainties are roughly 30–70%. Assuming collisional ionization equilibrium, the ratio of the 6.97 and 6.70 keV lines implies kT ≈ 10.5 keV (90% interval 8.3–13.5 keV), consistent with an isothermal fit to the continuum. An independent source-and-background count-space fit corroborates the iron-band excess.

Partial covering improves the fits across the tested model families. For 2018 EPIC, a thermal plasma with two partial coverers and a cut-off power law with strong partial covering give comparable fits after accounting for the number of parameters. Evidence for the two ionized iron lines is weaker under the cut-off continuum. The 0.5–10 keV continuum therefore does not distinguish the two accretor classes. Differences between the EPIC and Xtend continua could reflect calibration at large off-axis angles or intrinsic variability. We use Xtend for line-flux comparisons and interpret the continuum models primarily from EPIC.

![Background-subtracted EPIC-pn and Xtend spectra near the iron K complex.](figures/fig3_calibrated_FeK_xmm_xrism.png)

**Figure 3. Iron K spectra and response-folded models.** The 2018 EPIC-pn and 2024 Xtend spectra are compared with a partially covered power law plus three emission lines, the same model with the lines removed, and an alternative cut-off continuum where shown.

The modulation is stronger at lower energies in the reference EPIC and Xtend selections. The 2018 EPIC profile has a dip spanning approximately one-quarter of a cycle. It is prominent below 4.5 keV and is not apparent above 7 keV. Extra absorption and an intrinsic spectral change describe the dip comparably well. The two nearby UKIDSS sources are 1.1″ and 1.9″ from the 2018 X-ray position, comparable to the 1.7″ difference between XMM-Newton catalogue positions. Either association remains provisional.

The combined timing and spectral properties favor a magnetic accreting white dwarf, potentially an intermediate polar, as the leading physical interpretation (see Mukai 2017). However, an accreting neutron star remains a viable alternative. The compact-object class, binary membership, and physical origin of the 529 s clock remain open.

## Catalogue context

Our examination of the literature and catalogues identified no explicit prior report of this periodicity in the sources examined.

Tranin et al. (2022) assigned the source a cataclysmic-variable probability of 0.20 in their automated X-ray classification. In 5XMM-DR15 the highest-scoring class is Star, and the Galactic CV score is 0.371.

The highest Fourier peak in the public 2018 EPIC-pn pipeline time series occurs at 530.1 s in both the 2019 and 2024 processings. Our recomputation gives an approximate 4% false-alarm probability over the 46,836 frequencies under the adopted Fourier null. The peak falls below the 3.5σ threshold used for comparison. The catalogue variability flag is unset. The peak comes from the same XMM-Newton observation as the timing analysis above.

## Data availability and acknowledgments

The [reproduction guide](REPRODUCTION.md) identifies the observations, analysis code, calibration, and supporting data. This study uses archival data from ESA’s XMM-Newton observatory (Jansen et al. 2001), the JAXA/NASA Suzaku mission (Mitsuda et al. 2007), and the JAXA-led XRISM mission in collaboration with NASA and with ESA participation (Tashiro et al. 2020). Data were accessed through the ESA XMM-Newton Science Archive and NASA HEASARC.

AI-assisted computational tools were used in the archival investigation, development of analysis code, and computational verification of the results.

## References

- Jansen et al. 2001, *A&A*, 365, L1. [XMM-Newton observatory](https://doi.org/10.1051/0004-6361:20000036)
- Mitsuda et al. 2007, *PASJ*, 59, S1. [Suzaku observatory](https://doi.org/10.1093/pasj/59.sp1.S1)
- Tashiro et al. 2020, *SPIE*, 11444, 1144422. [XRISM mission overview](https://doi.org/10.1117/12.2565812)
- Mukai 2017, *PASP*, 129, 062001. [Accreting white dwarf spectra](https://doi.org/10.1088/1538-3873/aa6736)
- Tranin et al. 2022, *A&A*, 657, A138. [Automated X-ray classifications](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/657/A138)
- ESA and NASA HEASARC. [5XMM-DR15](https://heasarc.gsfc.nasa.gov/W3Browse/xmm-newton/xmmssc.html)

## Archive credits

This research has made use of data and/or software provided by the High Energy Astrophysics Science Archive Research Center (HEASARC), which is a service of the Astrophysics Science Division at NASA/GSFC.

This research has made use of data obtained from the Suzaku satellite, a collaborative mission between the space agencies of Japan (JAXA) and the USA (NASA). Suzaku XIS sequences: 505008010 and 508001010; original data: ISAS/JAXA.

XMM-Newton data credits: ESA and Ken’ichi Torii (0085200301, 0085200401, 0085200501); ESA and Hiroya Yamaguchi (0830450101).

XRISM is led by ISAS/JAXA in collaboration with NASA and with ESA participation. Original data: ISAS/JAXA and NASA/GSFC. Observation credits: XRISM Collaboration (300013010, 300013020, 300013030) and Yuken Ohshiro (201061010).

Version 1.2 provides administrative, attribution, and reproducibility-packaging corrections. The scientific findings are unchanged.

[^xmm]: Based on observations obtained with XMM-Newton, an ESA science mission with instruments and contributions directly funded by ESA Member States and NASA.
