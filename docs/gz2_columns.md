# Galaxy Zoo 2 columns: what they are and how to use them

Source: Hart et al. (2016) debiased vote fractions,
`https://gz2hart.s3.amazonaws.com/gz2_hart16.fits.gz`, with the column notes in
`gz2_hart16.txt`. Provenance and checksums are in `data/README.md`.

**Verified against the file, not assumed.** Every statement below was checked
by opening the FITS table: **239,695 rows × 231 columns**.

## 1. Shape of the table

231 columns = **9 metadata** + **37 answers × 6 suffixes**.

Metadata: `dr7objid`, `ra`, `dec`, `rastring`, `decstring`, `sample`,
`gz2_class`, `total_classifications`, `total_votes`.

**There is no `dr8objid`.** The only SDSS identifier is `dr7objid`, so the join
to DR17 photometry runs through `zoo2MainSpecz`, which carries both
`dr8objid` and `dr7objid`. This project joins SDSS to Hart16 locally on
`dr7objid`.

Every answer carries six variants, not the four the earlier plan assumed:

| suffix | meaning |
|---|---|
| `_count` | raw number of votes for this response |
| `_weight` | consistency-weighted number of votes |
| `_fraction` | raw fraction of votes for this response among all responses to its task |
| `_weighted_fraction` | consistency-weighted fraction |
| `_debiased` | fraction after the Hart et al. (2016) redshift-bias correction |
| `_flag` | 1 if the galaxy is in the "clean" sample for this response, else 0 |

**This project uses `_debiased`** as the probability, keeps `_fraction` as the
raw comparison, and uses `_count` summed over a task's answers to form that
task's vote total. `_weight` and `_weighted_fraction` are not used; they are an
alternative weighting scheme and mixing conventions would be worse than
choosing one.

`sample` takes three values: `original` (209,294), `extra` (21,844),
`stripe82` (8,557). The notes state all three are **normal-depth** imaging, so
Stripe 82 coadds are not involved, but Stripe 82 still covers a different part
of the sky and is a candidate cut at sample selection.

## 2. The answers this project uses

Exact column stems, verified present:

| Task | Question | Answer stem used | Short name |
|---|---|---|---|
| T01 | smooth / featured / star | `t01_smooth_or_features_a02_features_or_disk` | `p_features` |
| T02 | edge-on? | `t02_edgeon_a05_no` | `p_not_edgeon` |
| T03 | bar? | `t03_bar_a06_bar` | `p_bar` |
| T04 | spiral pattern? | `t04_spiral_a08_spiral` | `p_spiral` |
| T05 | bulge prominence | `..._a10_no_bulge`, `..._a12_obvious`, `..._a13_dominant` | `p_no_bulge`, `p_bulge_obvious`, `p_bulge_dominant` |
| T06 | anything odd? | `t06_odd_a14_yes` | `p_odd` |
| T08 | which odd feature | `..._a19_ring`, `..._a21_disturbed`, `..._a22_irregular`, `..._a24_merger` | `p_*_given_odd` |
| T10 | arm winding | `t10_arms_winding_a28_tight`, `..._a30_loose` | `p_arms_tight`, `p_arms_loose` |
| T11 | arm number | `t11_arms_number_a31_1`, `..._a32_2` | `p_arms_1`, `p_arms_2` |

Full answer lists per task are in `scripts/build_master_catalog.py`, which is
also where the vote totals `n_votes_t01` … `n_votes_t11` are built.

## 3. Conditionality — the thing that will bite

Galaxy Zoo 2 is a **decision tree**. A volunteer is only asked a question if
their earlier answers led there. So a vote fraction for a later question is a
**conditional** probability, and for a galaxy that never reached that question
it is not a small number — it is meaningless.

Dependencies, from Willett et al. (2013) Table 3:

| Task | asked only if |
|---|---|
| T01 smooth/featured | always |
| T02 edge-on | T01 = features/disk |
| T03 bar | T01 = features/disk, T02 = not edge-on |
| T04 spiral | T01 = features/disk, T02 = not edge-on |
| T05 bulge | T01 = features/disk, T02 = not edge-on |
| T06 anything odd | always |
| T08 odd feature | T06 = yes |
| T10 arm winding | T01, T02, **T04 = spiral** |
| T11 arm number | T01, T02, **T04 = spiral** |

### What this looks like in the data

Measured on the 54,219-galaxy master catalogue:

- **`p_bar` is exactly 0.0 for 22,232 galaxies (41.0%)**, and **96.7% of those
  have fewer than 20 votes on T03** — median 3 votes. They were never really
  asked about a bar.
- Apply the proper gate (`p_features ≥ 0.430`, `n_votes_t02 ≥ 20`,
  `p_not_edgeon ≥ 0.715`, `n_votes_t03 ≥ 20`) and the picture changes
  completely: **N = 16,081**, only **4.4%** are exactly zero, and the median
  `p_bar` rises from 0.120 to **0.304**.

Using `p_bar` without gating would therefore dilute any bar signal with tens of
thousands of galaxies that carry a zero for a question nobody answered. That is
not a subtle bias; it is most of the sample.

## 4. Marginal probabilities

To ask "how likely is this galaxy a merger?" without conditioning, multiply
down the tree. For T08, which hangs off T06:

```
p_merger_marg = p_odd × p_merger_given_odd
```

and likewise for `p_disturbed_marg`, `p_irregular_marg`, `p_ring_marg`. All
four are in the master catalogue. The conditional versions are kept too,
because which one is appropriate depends on the question being asked.

**Two documented hazards for any merger analysis**, both from Willett et al.
(2013) and both verified in `docs/literature.md`:

1. T08 merger vote fractions rise as angular separation falls **for projected
   pairs at unrelated redshifts as well as for physical pairs**, so projected
   pairs get classified as mergers.
2. T08 suffers response **crosstalk**: only one odd feature can be chosen, so a
   merging galaxy with a dust lane usually gets recorded as "merger" and the
   other information is lost.

## 5. How few votes is too few

Willett et al. (2013) Table 3 gives thresholds for both a 10-vote and a 20-vote
requirement. This project uses **N ≥ 20** with the corresponding thresholds
(`p_features ≥ 0.430`, `p_not_edgeon ≥ 0.715`, `p_spiral ≥ 0.619` for the arm
questions, `≥ 0.420` on T06 for the odd-feature task).

The cost is real and worth seeing. Measured on Hart16 alone:

| step | N | % of parent |
|---|---|---|
| all rows | 239,695 | 100.00 |
| T01 N ≥ 20 | 239,679 | 99.99 |
| + `p_features ≥ 0.430` | 150,694 | 62.87 |
| + T02 N ≥ 20 | 62,154 | 25.93 |
| + `p_not_edgeon ≥ 0.715` | 51,070 | 21.31 |
| + T03 N ≥ 20 | 47,756 | 19.92 |

The **T02 N ≥ 20 cut is the expensive one**: it removes 59% of the featured
galaxies, because the median T02 vote count among them is only 16. Since the
project needs 500 galaxies, 47,756 is ample and the N ≥ 20 column is kept. But
the cut is not neutral — it preferentially keeps galaxies that attracted more
classifications, which correlates with apparent size and brightness, and that
selection should be remembered when interpreting any trend with those
quantities.

## 6. Data quality

- **No sentinel values.** Every `_fraction` and `_debiased` column lies in
  [0, 1]; there is no −9999 or −1 anywhere in the GZ2 table.
- **A few NaNs in `_debiased`**, absent from `_fraction`: 0.12% for T02
  not-edge-on, 0.12% for T06 odd, 0.01% for T11 two-arms, 0.00% for T01, T03,
  T04 and T08. In the master catalogue this leaves 5 NaNs in `p_odd`,
  `p_not_edgeon` and therefore in `p_merger_marg`. They are propagated as NaN,
  never filled.
- Vote counts are healthy for the unconditional tasks: median 43 on T01 and 41
  on T06, with essentially every galaxy above 20.
