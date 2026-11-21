# Reproducing data in "Hidden Markov Models Incorporating Fuzzy Measures and Integrals for Protein Sequence Identification and Alignment" with a random number generator

**Summary**

- In Figures 10 and 11, 499 and 681 of the plotted green "Non-kinase" dots (1,180 in all) have a height equal to a draw of MATLAB's legacy `rand('state',0)` stream: `1.0 - 5 u` in Figure 10 and `1.6 - 4 u` in Figure 11, to within 0.0012 Z-score/length (about 0.02 pt on the page). `python replay.py` reproduces all 1,180.
- A dot's protein length is its draw number minus a constant (1629 in Figure 10, 3882 in Figure 11): one dot for each integer length from 50 to 800 whose value is inside the plot. A dot is drawn exactly when its generated height lies inside the plot: no exception among the 751 lengths of either figure.
- The captions call the dots "Normalized Z-score obtained for kinase and non-kinase sequences" and the text says "A total of 1,141 non-kinase sequences extracted from SWISS-PROT database (20) were included in the test dataset." Nothing in the article says they were generated.
- The other 115 green dots of each figure, the 72 Other-kinase and 54 Training-kinase dots, and the globin plots (Figures 6 and 7) are not reproduced.

## Paper

Bidargaddi NP, Chetty M, Kamruzzaman J. "Hidden Markov Models Incorporating Fuzzy Measures and Integrals for Protein Sequence Identification and Alignment". *Genomics, Proteomics & Bioinformatics* 2008; 6(2): 98-110.
DOI: [10.1016/S1672-0229(08)60025-X](https://doi.org/10.1016/S1672-0229(08)60025-X) · Europe PMC: [PMC5054101](https://europepmc.org/article/PMC/PMC5054101)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Page 11 (printed page 108) of the article PDF carries Figures 6, 7, 10 and 11, scatter plots of "Z-score/length" against "protein length" made of vector markers. Figures 10 and 11 are the kinase family, scored by the classical profile HMM (HMMER) and by the paper's fuzzy profile HMM:

- Fig. 10: "Normalized Z-score obtained for kinase and non-kinase sequences from the classical profile HMM (HMMER) against protein chain length." Fig. 11 repeats this for the fuzzy profile HMM. Legend: Other-kinase (red diamonds), Non-kinase (green dots), Training-kinase (blue dots).
- Evaluation on kinases: "The kinase dataset used in this study consists of 126 sequences with 72 representative sequences. A total of 1,141 non-kinase sequences extracted from SWISS-PROT database (20) were included in the test dataset. The kinase sequences range in length from 100 to 800 amino acids".
- Z-score plot: "A standard deviation is estimated for each length and Z-score is calculated for each score by estimating its distance from the curve in terms of standard deviation."
- There is no data availability statement, no supplementary file and no Methods section. The only "random" sentence is "The globin dataset was divided into 12 random folds." (Evaluation on globins), which concerns cross-validation folds. The article never mentions MATLAB or simulation.

The plotted points are not printed numbers. `extract_figure_points.py` reads each marker's centre from the PDF's vector graphics and converts it to data units with the axis ticks (`Genomics-...-zscore-dots.csv`, `axes.csv`).

## Finding

```matlab
rand('state', 0);                       % MATLAB 5/6 generator; a fresh session until R2006b
u = rand(4683, 1);                      % u(k + 1) is draw number k
L = (50:800)';                          % protein length of the plotted dot

z10 = 1.0 - 5.0 * u(L + 1629 + 1);      % Figure 10: draws 1679-2429
z11 = 1.6 - 4.0 * u(L + 3882 + 1);      % Figure 11: draws 3932-4682

shown10 = z10 >= -2.5;                  % bottom of the Figure 10 plot
shown11 = z11 >= -2.0;                  % bottom of the Figure 11 plot
fprintf('%d dots inside Figure 10, %d inside Figure 11\n', sum(shown10), sum(shown11));
```

- The program must run in MATLAB: its output there is `499 dots inside Figure 10, 681 inside Figure 11`. GNU Octave runs it but its `rand('state',0)` is a different generator. The draws are therefore shipped in `matlab_v5_seed0_rand.txt`, exported from MATLAB (R2026b) with `rand('state',0); rand(4683,1)`; the first draws are 0.9501, 0.2311, 0.6068, what a fresh MATLAB 5 or 6 session printed for `rand`. MATLAB's legacy generator is not reimplemented, so there is no `replay.m`.
- Distributions: Figure 10 heights are uniform on [-4, 1] and Figure 11 heights uniform on [-2.4, 1.6]. The plots show only -2.5 to 5 and -2 to 6, so the lower part is cut off; the dots there are not drawn.
- Stream positions: lengths 50-800 use draws 1679-2429 (Figure 10) and 3932-4682 (Figure 11); the two ranges are 2253 draws apart. Figure 10 has no dot at lengths 50 and 800: their generated values, -2.81 and -2.84, fall below the plot.
- The values are unrounded draws; no derived column is involved.
- The paper does not say the values were simulated.
- **Tolerance.** A PDF dot position has no printed digits (coordinates are stored to 0.001 pt, the tick marks fit a line to 0.018 pt), so `replay.py` accepts a difference of at most 0.0015 Z-score/length (0.03 pt) instead of a printed rounding step. The largest difference is 0.0012; all are in `compare.csv`. The next-best start position reproduces 4 and 5 dots (`checks.py`, item 4). The automatically generated kit in `rngdetect_replay_kit/` (see "Generator details") tests the same dots against a tolerance of about 1e-8 in page units, meant for printed digits, so it reports "0 of N" or "1 of N" for them; its blocks are windows into the two draw ranges above, and `replay.py` here is the reproduction.

`python replay.py` (NumPy only) ends with:

```
1180 of 1180 claimed Non-kinase dots of Figures 10 and 11 within 0.0015 Z-score/length of the rand('state',0) draws (largest difference 0.0012)
```

## Published vs generated values

Published = height of the dot in the PDF, converted with the axis ticks; generated = `1.0 - 5 u` or `1.6 - 4 u` of the draw numbered as shown. First and last reproduced dots of each figure; all 1,180 are in `compare.csv`.

<table>
<tr><th rowspan="2">Figure</th><th rowspan="2">protein length</th><th rowspan="2">draw number</th><th colspan="2">Z-score/length</th></tr>
<tr><th>published (read from the PDF)</th><th>generated</th></tr>
<tr><td>Figure 10</td><td>51</td><td>1680</td><td>-1.0865</td><td>-1.0875</td></tr>
<tr><td>Figure 10</td><td>54</td><td>1683</td><td>0.9540</td><td>0.9541</td></tr>
<tr><td>Figure 10</td><td>55</td><td>1684</td><td>-2.2238</td><td>-2.2236</td></tr>
<tr><td>Figure 10</td><td>56</td><td>1685</td><td>0.4376</td><td>0.4382</td></tr>
<tr><td colspan="5">rows omitted here: see compare.csv</td></tr>
<tr><td>Figure 10</td><td>797</td><td>2426</td><td>-1.1291</td><td>-1.1296</td></tr>
<tr><td>Figure 10</td><td>798</td><td>2427</td><td>-1.9879</td><td>-1.9878</td></tr>
<tr><td>Figure 10</td><td>799</td><td>2428</td><td>-1.1007</td><td>-1.1002</td></tr>
<tr><td>Figure 11</td><td>50</td><td>3932</td><td>-0.1499</td><td>-0.1498</td></tr>
<tr><td>Figure 11</td><td>51</td><td>3933</td><td>0.3498</td><td>0.3502</td></tr>
<tr><td>Figure 11</td><td>53</td><td>3935</td><td>-1.1795</td><td>-1.1803</td></tr>
<tr><td>Figure 11</td><td>54</td><td>3936</td><td>-1.4274</td><td>-1.4272</td></tr>
<tr><td colspan="5">rows omitted here: see compare.csv</td></tr>
<tr><td>Figure 11</td><td>798</td><td>4680</td><td>-0.6779</td><td>-0.6775</td></tr>
<tr><td>Figure 11</td><td>799</td><td>4681</td><td>-1.1624</td><td>-1.1624</td></tr>
<tr><td>Figure 11</td><td>800</td><td>4682</td><td>-1.3743</td><td>-1.3747</td></tr>
</table>


## Figure overlays

Red ring: published point the generator reproduces; black `+`: the generated value; grey ring: not reproduced. The close-ups show lengths 400-470 with Z-score/length between -1 and 0.

![Figure 10: 499 of 614 points reproduced](overlays/figure_10_overlay.png)

Figure 10 of Bidargaddi et al. 2008 (CC BY-NC-SA 3.0), with markers added.

![Figure 10 close-up: crosses at the centres of the dots](overlays/figure_10_zoom_lengths_400-470.png)

Figure 10 of Bidargaddi et al. 2008 (CC BY-NC-SA 3.0), with markers added.

![Figure 11: 681 of 796 points reproduced](overlays/figure_11_overlay.png)

Figure 11 of Bidargaddi et al. 2008 (CC BY-NC-SA 3.0), with markers added.

![Figure 11 close-up: crosses at the centres of the dots](overlays/figure_11_zoom_lengths_400-470.png)

Figure 11 of Bidargaddi et al. 2008 (CC BY-NC-SA 3.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Which dots exist.** For lengths 50-800 the generated value lies inside the plot for 499 lengths in Figure 10 and 681 in Figure 11, and a reproduced dot exists for exactly those lengths: no length with an inside value lacks a dot, and no dot sits at a length whose value is outside.
2. **Not a coincidence of the start position.** Of 3,883 start positions tried per figure, the true one reproduces 499 and 681 dots; the next best reproduces 4 and 5.
3. **Round constants.** An unconstrained least-squares fit of the reproduced dots gives `1.0002 - 4.9999 u` and `1.6002 - 4.0000 u`; the offsets are within the tolerance above.
4. **The remaining green dots are one block.** The 115 green dots per figure that are not reproduced are exactly the first 115 green markers in the PDF's drawing order (objects 17583-17697 and 19167-19281); every green marker drawn after them is reproduced. They carry the same protein lengths, in the same order, in Figure 10 and in Figure 11, 103 of them between lengths 85 and 155 and 12 between 393 and 849.
5. **Counts of the kinase dots.** There are 72 Other-kinase and 54 Training-kinase dots in each figure (126 in all), matching "126 sequences with 72 representative sequences".
6. **Dot totals.** The reproduced lengths cover 751 positions per figure; with the 115 other green dots that is 866 per figure, against "1,141 non-kinase sequences" in the text. Dots below the plot edge are not drawn (item 1), so the drawn totals are 614 and 796.

## Not explained

- The 115 green dots per figure that are not reproduced (above). They look like ordinary scored sequences (shared lengths in both figures, repeated lengths, a cluster near length 135), but this is not checked against SWISS-PROT.
- All Other-kinase and Training-kinase dots, and the globin plots (Figures 6 and 7, 4,153 and 4,086 green dots): `rngdetect screen` (CPU, ordered, sorted and trend matchers, every generator and seed of the main index) on the x and y columns of these dots in drawing order (`screen/other_columns.csv`, 135 sequences of 8 or more values) reported 0 hits (`screen/out/`). The screen's index holds the first 16,000 draws of each stream, and the globin plots are not checked against any other stream.
- Draws 0-1678 and 2430-3931 (and 4683 onward) are not accounted for. The offsets 1629 and 3882 differ by 2253 = 3 x 751, the number of lengths 50-800.
- Why the dots are one per integer length: the paper gives no explanation. A program that drew the heights directly (`rand` per length) would produce this pattern, but the repository does not show how the dots reached the figures.
- Whether the Z-scores for these dots were ever computed from sequences.

## Open checks

- An earlier version of the work (a thesis or conference paper by the same authors) has not been searched for.
- The authors' scripts or data for Figures 10 and 11 are not available to check against.
- MATLAB's legacy generator was not reimplemented; the draw file is MATLAB's own output (R2026b).

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF figure screen, 2026-11-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC5054101.1/PMC5054101.1.pdf [page 11], y 'p11-fam1' | `matlab_v5:uniform`, seed 0, value = `626.2343367704767 + 76.70636381076082 * draw` | — | 4036–4077 | 0 of 40 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC5054101.1/PMC5054101.1.pdf [page 11], y 'p11-fam1' | `matlab_v5:uniform`, seed 0, value = `626.234247900759 + 76.70150368484127 * draw` | — | 4320–4352 | 0 of 31 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC5054101.1/PMC5054101.1.pdf [page 11], y 'p11-fam1' | `matlab_v5:uniform`, seed 0, value = `626.2353506900716 + 76.69950798336683 * draw` | — | 4532–4563 | 0 of 31 |
| F1B4 | https://pmc-oa-opendata.s3.amazonaws.com/PMC5054101.1/PMC5054101.1.pdf [page 11], y 'p11-fam1' | `matlab_v5:uniform`, seed 0, value = `626.2372162751849 + 76.69283165020578 * draw` | — | 4259–4279 | 0 of 19 |
| F1B5 | https://pmc-oa-opendata.s3.amazonaws.com/PMC5054101.1/PMC5054101.1.pdf [page 11], y 'p11-fam1' | `matlab_v5:uniform`, seed 0, value = `626.2416537983731 + 76.69487028144931 * draw` | — | 4113–4131 | 0 of 19 |
| F1B6 | https://pmc-oa-opendata.s3.amazonaws.com/PMC5054101.1/PMC5054101.1.pdf [page 11], y 'p11-fam1' | `matlab_v5:uniform`, seed 0, value = `626.2315536599409 + 76.70969568812245 * draw` | — | 4235–4248 | 0 of 12 |
| F1B7 | https://pmc-oa-opendata.s3.amazonaws.com/PMC5054101.1/PMC5054101.1.pdf [page 11], y 'p11-fam1' | `matlab_v5:uniform`, seed 0, value = `626.2242358653616 + 76.72180090548744 * draw` | — | 4448–4459 | 0 of 12 |
| F1B8 | https://pmc-oa-opendata.s3.amazonaws.com/PMC5054101.1/PMC5054101.1.pdf [page 11], y 'p11-fam10' | `matlab_v5:uniform`, seed 0, value = `622.8486463409272 + 100.48249306290067 * draw` | — | 1791–1800 | 0 of 10 |
| F1B9 | https://pmc-oa-opendata.s3.amazonaws.com/PMC5054101.1/PMC5054101.1.pdf [page 11], y 'p11-fam10' | `matlab_v5:uniform`, seed 0, value = `622.8533760024197 + 100.47549476184348 * draw` | — | 1853–1862 | 1 of 10 |
| F1B10 | https://pmc-oa-opendata.s3.amazonaws.com/PMC5054101.1/PMC5054101.1.pdf [page 11], y 'p11-fam10' | `matlab_v5:uniform`, seed 0, value = `622.8596217382315 + 100.46766536011069 * draw` | — | 2367–2375 | 0 of 8 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Genomics-Proteomics-and-Bioinformatics-2008-PMC5054101-10.1016--s1672-0229(08)60025-x-zscore-dots.csv` | every dot of Figures 10 and 11 read from the PDF (position in pt, protein length, Z-score/length) |
| `axes.csv` | tick marks used for the conversion and the data values at the plot edges |
| `matlab_v5_seed0_rand.txt` | 4683 draws of MATLAB `rand('state',0)` |
| `replay.py` | regenerates the dots with NumPy, writes `compare.csv` and `not_reproduced.csv` |
| `compare.csv` | published, generated and difference for the 1,180 reproduced dots |
| `not_reproduced.csv` | the 230 green dots not reproduced |
| `checks.py` | the supporting observations |
| `extract_figure_points.py` | reads dots and ticks from `sources/10.1016--s1672-0229(08)60025-x.pdf` |
| `make_overlays.py`, `overlays/` | overlay figures |
| `screen/` | the `rngdetect screen` input and output for the unclaimed columns |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python extract_figure_points.py   # needs sources/10.1016--s1672-0229(08)60025-x.pdf
python make_overlays.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated.** None in the article.
