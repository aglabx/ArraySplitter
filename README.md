# ArraySplitter: De Novo Decomposition of Satellite DNA Arrays

Decomposes satellite DNA arrays into monomers within telomere-to-telomere (T2T) assemblies. Ideal for analyzing centromeric and pericentromeric regions on monomeric level.

**Status:** Production ready. Successfully handles arrays from kilobase to megabase scale.

**Key Features:**
- De novo monomer identification without prior knowledge
- Autocorrelation-based period detection for robust periodicity analysis
- Automatic orientation to canonical form (A>T, C>G)
- Deterministic output sorted by genomic coordinates
- Multi-threaded processing

**Performance:** CHM13v2.0 assembly (~1300 alpha satellite arrays) processes in ~3.5 minutes (16 threads)

## Installation

```bash
pip install arraysplitter
```

Or build from source:
```bash
cd src/rust/arraysplitter
cargo build --release
```

## Quick Start

```bash
# Basic decomposition
arraysplitter -i arrays.fa -o output_prefix -t 16

# With predefined cut sequences
arraysplitter -i arrays.fa -o output_prefix -c ATG,CGCG -t 16

# Show version
arraysplitter --version
```

## Understanding Key Metrics

### `orientation` — Strand Direction
- **`fwd`** = sequence kept as-is (canonical form: more A's than T's)
- **`rev`** = sequence was reverse-complemented to canonical form

Why it matters: Satellite arrays on opposite strands appear as different sequences. Canonical orientation ensures consistent comparison across the genome.

### `ed_tmpl` — Edit Distance to Template (Consensus)
Measures how different each monomer is from the **consensus sequence** of all monomers in the array.

- **Low ed_tmpl (0-5)** = monomer is very similar to consensus → typical/canonical monomer
- **High ed_tmpl (>20)** = monomer is divergent → possibly a variant, mutation hotspot, or misalignment

Use case: Filter out divergent monomers, identify conserved vs variable positions.

### `ed_prev` / `ed_next` — Edit Distance to Neighbors
Measures how different each monomer is from its **adjacent monomers** (previous and next).

- **Low ed_prev/ed_next** = adjacent monomers are similar → homogeneous region
- **High ed_prev/ed_next** = sudden change → possible HOR boundary, structural variant, or sequence transition

Use case: Detect HOR structure boundaries, identify recombination breakpoints.

### `autocorr` — Autocorrelation Score
Measures periodicity strength (0.0 to 1.0):

- **High autocorr (>0.7)** = strong, regular periodicity → well-conserved tandem repeat
- **Medium autocorr (0.5-0.7)** = detectable but irregular periodicity
- **Low autocorr (<0.5)** = weak or no periodicity → degenerate or non-repetitive

### `cv` — Coefficient of Variation
Standard deviation of monomer lengths divided by mean length:

- **Low cv (<0.1)** = uniform monomer sizes → canonical repeat structure
- **High cv (>0.2)** = variable sizes → insertions/deletions, heterogeneous array

### `ed_per_bp` — Normalized Edit Distance
Edit distance divided by sequence length. Allows comparison across different monomer sizes:

- **0.00-0.02** = highly conserved
- **0.02-0.05** = moderately divergent
- **>0.05** = significantly divergent

## Output Files

All output is **deterministically sorted by chromosome and genomic position** (chr1 → chr22 → chrX → chrY → chrM).

| File | Description |
|------|-------------|
| `.decomposed.fasta` | Monomers with orientation info in headers |
| `.hors.tsv` | HOR-level decomposition (18 columns; includes level + parent_idx for intermediate HOR rows) |
| `.monomers.tsv` | Base-level monomers from recursive decomposition (18 columns; includes parent_level) |
| `.summary.tsv` | One-row-per-array summary with HOR and monomer statistics (30 columns) |
| `.templates.fasta` | Family templates built in the first pass (default mode; not written with `--templates` or `--no-phase-sync`) |
| `.lengths` | Fragment lengths for each array |

### Summary TSV Columns (`.summary.tsv`)

One row per array combining HOR-level and monomer-level statistics. Useful for overview analysis.

| Column | Description |
|--------|-------------|
| `array_id` | Array identifier (chr_start_end_len_period_type) |
| `array_length` | Total array length in bp |
| `orientation` | `fwd` or `rev` (reverse complemented to canonical) |
| `method` | Detection method used (`autocorr`, `classic`) |
| **HOR-level stats** | |
| `hor_period` | Detected HOR period in bp |
| `hor_autocorr` | Autocorrelation at HOR period |
| `hor_n_monomers` | Number of HOR-level monomers |
| `hor_mean_ed_tmpl` | Mean edit distance to HOR consensus |
| `hor_mean_ed_prev` | Mean edit distance between adjacent HORs |
| `hor_cv` | Coefficient of variation for HOR lengths |
| `hor_consensus` | Consensus sequence at HOR level |
| `hor_iupac` | IUPAC ambiguity codes (bases ≥20% frequency) |
| `hor_quality` | Per-position support (digit 0-9, 9=90-100%) |
| **Monomer-level stats** | |
| `mono_period` | Median base monomer period |
| `mono_autocorr` | Mean autocorrelation at monomer level |
| `mono_n_monomers` | Total number of base monomers |
| `mono_mean_ed_tmpl` | Mean edit distance to monomer consensus |
| `mono_mean_ed_prev` | Mean edit distance between adjacent monomers |
| `mono_cv` | Mean coefficient of variation |
| `mono_consensus` | Consensus sequence at monomer level |
| `mono_iupac` | IUPAC ambiguity codes |
| `mono_quality` | Per-position support |
| `cut_sequence` | Anchor k-mer used for splitting |
| `period_classes` | Base monomer size classes: `period:count,...` sorted by count desc (e.g., `171:85` = homogeneous, `171:85,2420:3` = heterogeneous) |
| `status` | `ok`, or `no_period` when no period was found (the whole array is one piece) |
| **Family phase** | (see [Family phase across arrays](#family-phase-across-arrays-reads)) |
| `family_id` | Template the array was cut at; `-` with `--no-phase-sync` or when no template matched |
| `phase_source` | `own_anchor` (`--no-phase-sync`), `template`, `template_hor` (HOR units snapped to the template), `template_no_cut`, `no_template_match` (no template matched: own anchor used), `no_template_of_period` (only templates of another length matched: own anchor used), `short_period` (leaf period below `--phase-min-period`: own anchor used) |
| `template_score` | Fraction of the array's 11-mers found in its best template (k-mer expert) or alignment identity of its consensus to the template (MSA expert); `-` with `--no-phase-sync` |
| `phase_expert` | Router decision: `kmer`, `kmer_inverted`, `msa`, `kmer_to_msa`, `descent`, `mixed`, `short_to_long`, `short_period`, `no_period`; `-` with `--no-phase-sync` |
| `homogeneity` | Fraction of the array's 11-mers found in its own medoid monomer (router input); `-` when not computed |
| `structure` | What the structure model found, comma-separated: `inversion` (complete monomers on both strands), `inserts:N` (non-monomer stretches of ≥ half a monomer), `composite` (≥ 40% of the array in inserts: units of monomer blocks and other sequence), `self_trained` (the array's own monomer consensus was learned), `mixed` (a long repeat inside a short-period array), `tandem` (none of these); `-` when the array was not cut by the structure model |

### HORs TSV Columns (`.hors.tsv`)

Contains the primary decomposition into HOR (Higher Order Repeat) monomers. Multiple rows per array.

**Row types** (in order, per array):
1. `pred_array` - Array-level prediction/header row (level = 1)
2. `flank` - Terminal fragments <70% of period (level = 1)
3. `monomer` - Top-level HOR units (level = 1, sorted by idx)
4. `sub_hor` - Intermediate HOR nodes from recursive autocorrelation (level >= 2; only present when recursion finds further periodicity at autocorr ≥ 0.5)
5. `array` - Summary statistics row (level = 1)
6. `consensus` - Consensus sequence row (level = 1)

| Column | Description |
|--------|-------------|
| `array_id` | Array identifier (chr_start_end_len_period_type) |
| `type` | `pred_array`, `monomer`, `flank`, `sub_hor`, `array`, `consensus` |
| `idx` | Index within `(level, array_id)`; for level=1 rows this is the monomer position; for `sub_hor` rows the per-array counter at that level |
| `length` | Sequence length in bp |
| `source` | Detection method: `anchor`, `split_2x`, `split_3x`, `left_flank`, `right_flank`, `recursive_anchor`, `recursive_split` |
| `ed_tmpl` | Edit distance to consensus template |
| `ed_prev` | Edit distance to previous monomer |
| `ed_next` | Edit distance to next monomer |
| `period` | Detected repeat period in bp |
| `autocorr` | Autocorrelation value at detected period |
| `n_expected` | Expected count of monomers (array_len / period); for `sub_hor` rows this is the number of children |
| `ed_per_bp` | Normalized edit distance (ed / length) |
| `cv` | Coefficient of variation for lengths |
| `cut_sequence` | Anchor sequence used for splitting |
| `orientation` | `fwd` or `rev` (reverse complemented) |
| `sequence` | Actual DNA sequence (or `-` for pred_array/array rows) |
| `level` | 1 for top-level HOR units; 2, 3, ... for sub_hor rows by recursion depth |
| `parent_idx` | For `sub_hor` rows: idx within `level - 1` of the parent HOR. `-1` at level 1 (no parent above the array) |

### Monomers TSV Columns (`.monomers.tsv`)

Contains base-level monomers after recursive HOR decomposition. **Unified format** matching `.hors.tsv` plus `parent_idx`.

Each HOR is recursively decomposed until:
- No further periodicity detected (autocorrelation ≤ 0.5)
- Minimum length (5bp) reached

**Row types** (in order):
1. `pred_array` - Array-level summary row
2. `base_monomer` - Base-level monomers from recursive decomposition
3. `monomer` - Non-decomposable monomers (e.g., telomeres)

| Column | Description |
|--------|-------------|
| `array_id` | Array identifier |
| `type` | `pred_array`, `base_monomer`, `monomer` |
| `idx` | Global index within array (0-based) |
| `length` | Sequence length in bp |
| `source` | `recursive_anchor`, `recursive_split`, `base`, `recursive_flank` |
| `ed_tmpl` | Edit distance to submonomer consensus |
| `ed_prev` | Edit distance to previous base monomer |
| `ed_next` | Edit distance to next base monomer |
| `period` | Detected period at this level (0 if base) |
| `autocorr` | Autocorrelation value |
| `n_expected` | Always 1 for individual monomers |
| `ed_per_bp` | Normalized edit distance |
| `cv` | Coefficient of variation within parent group |
| `cut_sequence` | Inherited anchor sequence |
| `orientation` | Inherited from array (`fwd`/`rev`) |
| `parent_idx` | idx (within `parent_level`) of the deepest enclosing row in `.hors.tsv`. For leaves under a top-level HOR this is the top hor_idx; for leaves under a `sub_hor` this is that sub_hor's idx |
| `sequence` | Actual DNA sequence |
| `parent_level` | Level of the deepest enclosing HOR row: 1 if the leaf hangs directly off a top-level HOR; 2+ if it hangs off an intermediate `sub_hor` at that level. Walking `parent_idx` up `.hors.tsv` from this row until `level = 1` recovers the full ancestry chain |

### Example: α-satellite HOR Decomposition

For a typical α-satellite HOR (512bp → 3×171bp monomers):

**`.hors.tsv`** - 10 HOR monomers (~512bp each):
```
array_id                type        idx  length  period  ...
chr1_centromere         pred_array  10   5120    512     ...
chr1_centromere         monomer     0    512     512     ...
chr1_centromere         monomer     1    512     512     ...
...
chr1_centromere         array       10   5120    512     ...
chr1_centromere         consensus   10   512     512     ... [consensus seq]
```

**`.monomers.tsv`** - 30 base monomers (~171bp each):
```
array_id                type          idx  length  parent_idx  ...
chr1_centromere         pred_array    30   5120    -           ...
chr1_centromere         base_monomer  0    171     0           ...
chr1_centromere         base_monomer  1    171     0           ...
chr1_centromere         base_monomer  2    170     0           ...
chr1_centromere         base_monomer  3    171     1           ...
...
```

**`.summary.tsv`** - Single row with both levels:
```
array_id         length  hor_period  hor_n_monomers  mono_period  mono_n_monomers  period_classes  ...
chr1_centromere  5120    512         10              171          30               171:30          ...
```

## Algorithm

ArraySplitter employs an autocorrelation-based algorithm for detecting repeat periods and decomposing satellite DNA arrays.

### 1. Canonical Orientation

Arrays are oriented to canonical form:
- Primary rule: A > T (more A's than T's)
- Secondary rule: C > G (if A=T)
- Non-canonical arrays are reverse complemented
- With family phase (default), arrays matched to a template are oriented to the template strand instead

### 2. Period Detection via Autocorrelation

The algorithm computes sequence autocorrelation to detect periodicity:

```
autocorr(offset) = matches / comparisons
```

Where `matches` counts identical nucleotides at positions `i` and `i + offset`.

**Key innovations:**
- **Random expectation correction:** Subtracts expected random match rate based on nucleotide composition
- **Refined period search:** Harmonic folding peak detection to distinguish fundamental period vs harmonics
- **Confidence scoring:** Autocorrelation excess over random indicates detection confidence

### 3. Anchor Selection

For the detected period, finds optimal anchor (cut sequence) using:

1. **K-mer enumeration:** Evaluate candidate k-mers with k ∈ [3, min(11, period − 1)] from the sequence
2. **Position analysis:** For each k-mer, record all occurrence positions
3. **Scoring metrics:**
   - **Uniqueness:** Fraction of occurrences exactly `period` apart
   - **Regularity:** How evenly spaced the occurrences are
4. **Combined score:** `uniqueness × regularity`
5. **Deterministic selection:** K-mers sorted lexicographically for reproducible tie-breaking

### 4. Array Decomposition

Using the selected anchor:
1. Split array at all anchor occurrences
2. First fragment → left flank (if < 70% of period)
3. Middle fragments → monomers
4. Last fragment → right flank (if < 70% of period)
5. Apply heuristics for multiplet splitting (doublets, triplets, etc.)

### 5. Output Generation

Results are:
- Sorted by chromosome (natural order: 1, 2, ..., 22, X, Y, M)
- Within chromosome, sorted by start position
- Fully deterministic across runs

## Family phase across arrays (reads)

Without templates every array picks its own anchor k-mer: the best uniqueness × regularity score, ties broken
alphabetically. Two reads of the same locus can therefore be cut at different positions of the monomer (on a
simulated 3 × 178-bp HOR, 12 reads of one locus gave leaf boundaries at 20 different offsets; see
`src/rust/arraysplitter/tests/phase_sync.rs`). Where adjacent monomers differ (HORs), pieces cut at different phases are different sequences, and rotating them
afterwards does not help: rotation commutes with cutting only when neighbours are identical, so it produces
chimeras of two neighbours.

A **template** fixes the phase for a family: one monomer sequence whose position 0 is the cut point. Since v1.10.0
this is the default; since v1.11.0 a **router** sends each array to the expert that suits it.

```bash
# Default: build templates from the input itself (first pass), route, cut
arraysplitter -i reads.fa -o out                   # writes out.templates.fasta

# Templates you already have (plain A/C/G/T, one monomer per record)
arraysplitter -i reads.fa -o out --templates cen178.fa

# v1.9.x behaviour: every array at its own anchor, recursive sub_hor levels
arraysplitter -i reads.fa -o out --no-phase-sync
```

### Router and experts

| Array (router decision, `phase_expert`) | Expert |
|---|---|
| no period of its own (`no_period`) | none: one piece, as before |
| own leaf is made of repeats of a known family's monomer (`descent`) | structure model with that family's monomer |
| own leaf period < `--phase-min-period` (50 bp; telomeric, microsatellites) (`short_period`) | own anchor, no family |
| short-period array that holds a long family repeat (`mixed`; `short_to_long` when the repeat is ≥ 80% of it) | structure model; the rest cut by the own short period |
| long and homogeneous (`kmer`) | k-mer expert: 11-mer votes on one template monomer |
| long and homogeneous, ≥ 5% of template 11-mers on the other strand (`kmer_inverted`) | structure model (both strands) |
| long and heterogeneous (`msa`) | structure model with the family consensus |

*Homogeneity* (`homogeneity` column) is the fraction of the array's 11-mers found in its own medoid monomer. An array
is heterogeneous when it is below `--router-homogeneity` (0.15) or when the v1.9 router cut it with the
constellation. Calibration: the 113-bp cat HOR fields have median 0.04 (75% below 0.10); zebra finch arrays and
*A. thaliana* CEN178 reads have median 0.61 (1.3% and 3.5% below 0.15). A homogeneous array that matches no
template by 11-mers is handed to the MSA expert (`kmer_to_msa`). `--phase-model kmer|msa` forces one expert for
every long array.

*Descent* is checked first: when the array's own decomposition stopped at a HOR (a few copies of diverged
monomers, so neither recursion nor the constellation splits it), a family monomer from other arrays can cut it.
A family template qualifies when the own leaf period is k ≥ 2 template lengths (one unit within 4%), the family is
supported (≥ 5 leaves of its seed array, or user-given), and a sample window aligns to it with ≥ 60% aligned at
identity ≥ 0.60 and a cost ≥ 0.08 edits per base below the same window shuffled. The shortest qualifying template
wins. (The shuffled-null gain alone does not separate true from false descent: a 56-bp piece of the CEN178 monomer
gains 0.09 on *A. thaliana* reads; the whole-multiple and support conditions reject it.)

### Structure model: checked assumptions (default; `--no-structure` restores the v1.11 experts)

The plain tandem model assumes that an array is one repeat, on one strand, of copies close to one consensus,
with nothing else in between. Real arrays break each of these: inverted blocks, heterogeneous HORs whose monomers
belong to a subfamily far from any other array's consensus, inserts of other sequence, units made of monomer
blocks plus other sequence, and short-period arrays that also hold a long repeat. The structure model drops these
assumptions and the router checks them, so each array goes to the model that fits it.

The model (`periodic.rs`, `structure.rs`) is one path through monomer cycles on **both strands** (each strand has
its own node "template position 0"; passing between the nodes, an inversion at a monomer boundary, costs 6 edits,
less than opening a spacer), with a **spacer** (background) state at 0.45 edits per base. A complete *turn* runs
from one crossing of position 0 to the next; on the reverse strand that is the same template boundary.
- **Self-training (hard EM).** Complete turns start at position 0, so they are phased samples of the array's own
  monomers. Their consensus (reverse turns complemented) is added as a variant and the array is aligned again while
  the cost drops (2 rounds, learned on at most 60 kb). A learned consensus outside 0.8–1.25× the template length
  is dropped: the column majority of turns that do not share coordinates collapses to a few columns, and a short
  cycle aligns to anything.
- **Significance, not thresholds on identity.** A shuffled array gives no complete turn at the spacer price (0 of
  18 cat113 arrays), so many complete turns mean the family's repeat, however diverged. Lowering the spacer price
  instead would lose real monomers: at 0.42, 19% of the nhmmer-called cat monomers fall to the spacer.

The router's checks:
- **Descent** (own leaf made of a family's monomers): a supported family (≥ 5 leaves, or user-given) of length
  22 ≤ L ≤ own period / 1.8 whose self-trained two-strand alignment of a sample (three own periods, ≤ 20 kb) has
  complete turns over ≥ 25% of it, at least half of them chained (one ends where the next starts), and (almost)
  none in the sample shuffled. The own period need not be a multiple of L, so units of k monomers plus other
  sequence qualify. The chained-turn rule rejects a fragment of the unit: a 269-bp piece of the 498-bp
  *A. thaliana* 5S rDNA unit gives one turn per unit, each followed by spacer. The shortest qualifying family wins.
- **Inversion in a homogeneous array**: ≥ 5% (and ≥ 20) of the template 11-mer hits on the other strand.
- **Long repeat in a short-period array**: a long family sharing ≥ 1% of the array's 11-mers gives ≥ 4 chained
  complete turns on a sample (the array up to 60 kb, else three 20-kb windows) and none on it shuffled.

Leaves of the structure model: complete turns (`template`, or `template_rc` on the reverse strand; sequences stay
in array orientation), `spacer` pieces (non-monomer sequence), and in a mixed array `own_in_spacer` pieces (the
spacer cut by the array's own short period). `mono_period` is the median complete turn.

### k-mer expert (homogeneous arrays)

1. The family and strand are chosen by shared 11-mers (`--template-min-score`, default 0.05), among templates
   within 0.8–1.25× of the array's own leaf period (the median leaf length of its own decomposition). A 532-bp
   trimer template shares more 11-mers with HOR reads than the 178-bp monomer template, but cutting 178-bp monomers
   on its lattice would make HOR units the leaves; an array that matches only templates of another length keeps its
   own anchor and is marked `no_template_of_period`. A matched array is oriented to the template strand (this
   replaces the A > T rule for matched arrays).
2. Every 11-mer shared with the template votes for the template position 0 of its monomer. Vote peaks are taken
   strongest first; a peak next to an accepted cut (within 1.5 template lengths) must be one template length from
   it (±15%), and a peak with no accepted cut that close starts a new stretch. The lattice phase is local, so an
   insertion or deletion in one monomer does not lose the cuts on the far side of it.

### MSA expert (heterogeneous arrays)

Monomers of a heterogeneous HOR can differ by up to ~45%, with indels, so exact 11-mers place few cuts.
1. The array's unit is the star-MSA consensus of its own leaves (aligned with gaps to their medoid, column majority,
   one more round against the consensus). It is closer to every variant than the variants are to each other.
2. The family is the template of compatible length whose circular alignment to that consensus (both strands) has
   the highest identity, at least 0.62. Random 113-bp units reach 0.566; copies diverged 45% (substitutions and
   indels) 0.584 at the 1st percentile.
3. The phase of the array is a map of its positions onto the circle of template coordinates; the optimal map is the
   **wrap-around alignment** of the whole array to the infinite periodic template (`periodic.rs`, O(n·L)): one
   monotone path around the template, a cut wherever it crosses template position 0, one cut per monomer however
   diverged. A spacer state (0.45 edits per base, between random sequence and a diverged monomer) takes
   non-template sequence; such stretches become `spacer` leaves. Arrays above 60 kb are aligned in overlapping
   chunks (the phase is absolute, so the chunks agree).
4. Experimental, off by default (`--family-variants N`): a family can be a **mixture of phased variants**, one cycle
   per variant sharing template position 0, so each turn takes its closest variant (`wrap_align_mix`; a single
   variant is the plain template). Variants are the monomer types of heterogeneous arrays, written to
   `templates.fasta` as `<family>/v<k>` records. A cascade aligns to the main template first and to the mixture
   only when more than 20% falls to the spacer. Measured: on the cat benchmark the mixture for every heterogeneous
   array added 2 pat fields, but cost 0.6 points on *A. thaliana* and up to 10× time, because the variants come
   from other arrays; the cascade kept the time down but not the gain.

### Both experts

3. The pieces before the first cut and after the last cut are flanks (`template_left_flank` /
   `template_right_flank`). When the array's own period is a HOR (≥ 1.5 template lengths), its HOR boundaries are
   moved to the nearest cut (within 1.5 monomers), so HOR units also start at template position 0
   (`phase_source = template_hor`). Which monomer opens the HOR is the same in every read of a locus: with
   m = HOR period / template length, the residue (mod m) of monomers that are on average most similar to the
   template marks the HOR start, and every HOR boundary moves to the nearest monomer of that residue. Whole monomers
   between an array end and the first (last) HOR boundary form a `template_hor_partial` piece, so leaves never have
   a flank parent and children tile their parent.
4. Leaves (`.monomers.tsv`) are the template units: every leaf runs from one position 0 to the next. A unit
   ≥ 1.5 template lengths (a cut could not be placed) is split at the array's own leaf boundaries inside it
   (`own_in_gap`: monomer resolution kept, without a shared phase) or, with none, kept whole as `template_gap`.
   `mono_period` is the median leaf length (not the template length).

Things to know:
- The template defines the leaf unit, so template-cut arrays have no recursive `sub_hor` rows.
- `cut_sequence` is the template's first 11 bp for every array of the family; `.decomposed.fasta` headers gain
  `family=`, `phase=` and `expert=`.
- Arrays that match no template are cut at their own anchor and marked `no_template_match`; the run log reports
  how many, and how many arrays each expert took (`Phase experts:`).
- The first pass builds families from the homogeneous arrays' medoid monomers (11-mer grouping; a candidate scoring
  < 0.25 to every family founds a new one), then adds the heterogeneous arrays' consensuses (alignment grouping: a
  consensus joins a family at identity 0.75). Every new family takes its strand and position 0 from its closest
  family of compatible length (0.8–1.25×) first, so related families share one coordinate system and a 138-bp
  deletion variant cannot shift the cut of full 178-bp monomers. Position 0 of the first family is its seed array's
  own cut, so it is arbitrary but shared. To compare runs or datasets, cut them all with the same `--templates`
  file; rerunning with the written file reproduces the default output byte for byte.
- The first pass keeps each array's own decomposition, so the second pass does not recompute it.
- If no array yields a usable unit, the run continues with own anchors, every array is marked `no_template_match`
  and the log says so.

### Validation

Domestic cat 113-bp heterogeneous HOR fields (`scripts/benchmark/cat113/`, nhmmer monomer calls as reference,
D = 32000; Table 5 columns at D = 5000 / 32000; `scripts/benchmark/cat113/exceptions_report.py` collects the
fields without a 113-bp unit):

| | v1.9.1 (= `--no-phase-sync`) | `--no-structure` | v1.11.0 default (structure model) |
|---|---|---|---|
| fields with a 108–116-bp unit, pat / mat | 29, 30 / 38, 39 | 35, 35 / 48, 48 | **41, 41 / 51, 51** (all) |
| fields with a nested HOR (≥ 300 bp over 108–116 bp), pat / mat | 7, 10 / 5, 8 | 9, 12 / 11, 14 | 15, 18 / 13, 16 |
| 108–116-bp units as % of nhmmer calls (D = 32000), pat / mat | 119.1 / 104.6 | 100.6 / 91.2 | 130.1 / 153.6 |
| boundaries within 5 bp of nhmmer, one offset per field, pat / mat | 53.8% / 55.5% | 83.4% / 83.7% | 70.0% / 60.3% |
| the same with **one offset for all fields** (shared phase), pat / mat | 26.6% / 21.0% | 77.7% / 79.2% | 65.4% / 57.7% |
| one offset for all fields, sign per field **and nhmmer strand**, pat / mat | – | 77.7% / 79.2% | 72.4% / 65.4% |
| the same on the 83 fields both cut at 108–116 bp | – | 78.3% (36,993 boundaries) | **79.8%** (41,525) |
| distinct per-field phase offsets, pat / mat | 23 of 30 / 29 of 39 | 4 of 35 / 4 of 48 | 4 of 41 / 4 of 51 (16–21 bp) |
| monomers not placed in the field | 22 / 67 | 0 / 0 | 0 / 0 |

How to read the structure-model column. The unit counts exceed nhmmer because the E3 fields are HORs of ~12
strongly diverged monomers per 1409-bp unit, of which nhmmer calls 2.4–4.4; the self-trained model cuts all of them
(a shuffled E3 gives no complete turn). Those cuts have no nhmmer boundary nearby, and neither do the 7-bp pieces of
the A1 field's GT-rich stretch, so the all-field shares drop. Monomers on both strands in one field (inversions,
`template_rc`) are cut at the same template position, which nhmmer reports from opposite ends; the strand-aware row
corrects for that. On the fields both modes cut at 108–116 bp it is 79.8% vs 78.3%, with 12% more matched
boundaries; 2 of 83 fields lose more than 10 points (pat B2, mat E2 2110 bp).

The five fields that `--no-structure` leaves without a 113-bp unit, and what the structure model found
(`structure` column):
- **A1** (pat, mat): 10 monomers after 2.4 kb of GT-rich low-complexity sequence; the own period is that stretch's
  11 bp. Now `mixed`: the family cuts the monomers, the own short period the rest.
- **A2** (pat): a 213-bp insert; two pieces of 211 and 213 bp moved the median to 117. Now 115.
- **B1** (pat): an inversion (15 monomers on −, then 29 on +), so the − block was a flank. Now
  `inversion,inserts:5`.
- **E3** (pat ×2, mat): a HOR of ~12 diverged monomers (subfamily) per 1409 bp; the family consensus from other
  fields reached a third of them. Self-trained: 3–11% spacer instead of 33–59%, mono_period 114–116.
- **F1** (mat): units of 3941 bp: 4 monomers on −, 9 on +, then ~2 kb of other sequence; the own leaf was a 496-bp
  block. Now `inversion,inserts:189,composite` at 112 bp (53% spacer, the non-monomer part of each unit).

*A. thaliana*, 58,639 CEN178 reads (c0 = 81×). Share of monomer occurrences in forms seen ≥ 41×: v1.9.1 62.7%;
`--no-structure` 76.2%; structure model 75.8%, with 26k more leaves and 5k more occurrences in frequent forms.
By router group (same reads, exact strand-canonical forms): 731 reads with an inverted block (`kmer_inverted`)
went from 54k to 97k leaves (+19k in frequent forms; the inverted halves were flanks); 77 short-period reads that
hold CEN178 (`mixed`) lost 8.8k frequent occurrences, mostly 7-bp pieces of their short repeat, and the remaining
short-period reads lost 3.8k because those forms became rarer; the 54,275 k-mer reads are unchanged (+2k).
Descent: 370 reads (290 with `--no-structure`). Zebra finch panel: 305 k-mer, 6 descent, 7 msa / kmer_to_msa,
100 short-period arrays on their own anchor, 9 arrays of the 191-bp satellite whose own decomposition reported a
spurious < 50-bp period now cut at 191 bp (`short_to_long`), 2 `mixed`; `--templates` with the written file
reproduces the run. Time vs `--no-structure`: 1.4× (zebra finch 71 vs 50 s at 4 threads; *A. thaliana* 5:46 vs
4:06 at 32 threads, on a loaded host). `--no-structure` output is byte-identical to the previous v1.11 router on
the cat benchmark, and `--no-phase-sync` to v1.9.1 (apart from the new summary column).

## Methods

### `autocorr` (Default)

Uses autocorrelation for period detection. Best for:
- Regular tandem repeats
- Alpha satellite arrays
- HOR (Higher Order Repeat) structures

### `classic`

Uses frequency suffix tree approach. Better for:
- Irregular or degenerate repeats
- Very short arrays
- Arrays with high mutation rates

### `both`

Tries autocorrelation first, falls back to classic if autocorr fails.

## Command Line Options

```
arraysplitter --help

Options:
  -i, --input <FILE>       Input FASTA file
  -o, --output <PREFIX>    Output prefix
  -t, --threads <N>        Number of threads [default: all cores]
  -c, --cuts <SEQ,SEQ>     Predefined cut sequences (comma-separated)
  -d, --depth <N>          Max depth for cut search [default: 100]
  --method <METHOD>        Detection method: autocorr, classic, both [default: autocorr]
  --max-ed-len <N>         Max monomer length for edit distance [default: 10000]
  --max-period <N>         Max candidate period for autocorrelation scan in bp [default: 5000].
                           Larger values (e.g. 32000) surface very long HOR-level structure
                           that the default cap hides. Cost is O(L × max_period); on the zebra
                           finch panel raising to 32000 was ~33% slower wall-time and exposed
                           a different hor_period in 14 of 429 arrays. autocorr method only.
  --templates <FASTA>      Family templates: cut every matching array at template position 0
  --no-phase-sync          Own anchor per array, recursive sub_hor levels (v1.9.x behaviour)
  --phase-sync             Default; accepted for old command lines
  --template-min-score <F> Minimum 11-mer fraction to assign an array to a template [default: 0.05]
  --phase-model <M>        router (default), kmer or msa (force one expert)
  --phase-min-period <N>   Shorter leaf periods keep their own anchor [default: 50]
  --router-homogeneity <F> Below this homogeneity an array goes to the MSA expert [default: 0.15]
  --no-structure           v1.11 experts: one strand, family template only, descent only to a whole multiple
  --verify-nested-support  Require recursive sub-periods to pass whole-array autocorrelation support
  --stats                  Print detailed statistics
  --top-outliers <N>       Number of outliers to show [default: 10]
  -V, --version            Print version
```

## Releases

- **v1.13.0** accelerates both passes and cuts peak memory more than twofold while preserving 100% byte-identical
  outputs on both regression manifests (`zfinch_own_anchor.manifest.tsv` and `zfinch_iter2.manifest.tsv`):
  - **Three-slope bit-parallel semi-global Myers (`align.rs`):** extends Myers' 64-bit column recurrence to negative
    top-boundary carries ($\delta_0 \in \{-1, 0, +1\}$ via `X = PM | VN | [δ0 == -1]` and `HN' = (HN << 1) | [δ0 == -1]`),
    computing exact circular placement identity (`fit_cost` / `place_identity`) in $O(\lceil m/64 \rceil n)$ word operations
    with zero heap allocation for monomers $\le 256$ bp and zero traceback allocation during HOR start-phase scoring.
  - **Bit-plane autocorrelation, prefix-sieve anchor discovery, and seeded multiplet splitting (`autocorrelation.rs`, `anchor_by_period.rs`, `multiplet_split.rs`):**
    packs ACGT sequences into two 64-bit bit-planes (`64` lag comparisons per `popcnt`), replaces 11 slice-hashing passes
    with 2-bit rolling codes gated by a 10-mer prefix monotonicity sieve, and seeds bounded SIMD edit distance at the
    expected boundary and exact 8-mer prefix hits.
  - **Strip-checkpointed periodic Viterbi DP and L2 11-mer bitset (`periodic.rs`, `phase_template.rs`):** replaces dense
    $(n + 1) \times S$ (`200–340 MB`/thread) traceback tables with 256-row checkpoints (`<= 1.5 MB` reusable strip, skipping
    spacer stretches directly) and separated SIMD vertical/diagonal proposals, and indexes family 11-mers in a 512-KB exact
    bitset scanned on both strands simultaneously in one rolling pass.
  - **LPT parallel dispatch and constant-memory binary spool (`main.rs`):** schedules arrays longest-first across worker
    threads (~390% CPU on 4 threads) and streams formatted records through an indexed temporary spool (`80 bytes`/array in
    RAM), eliminating multi-gigabyte in-memory TSV sorting. On the 60.01-Mb zebra finch panel (`-t 4`), wall time drops
    from `23.6 s` to `12.5 s` (`--no-phase-sync`, `168 MB` RSS) and from `45.3 s` to `27.1 s` (default `--phase-sync`,
    `228 MB` RSS vs `480 MB` in v1.12.0).
- **v1.12.0** makes the k-mer phase lattice two-stranded (`phase_cuts_two_strands`, `layout_from_template_two_strands`):
  forward and reverse-complement monomers share one dihedral boundary lattice at template position 0 (`template_rc`,
  `structure = inversion`), recovering micro-inversions below the 5% whole-array threshold without phase drift.
  In the self-trained periodic structure model, learned monomer consensuses with circular identity ≥ 0.62 to the
  family template are circularly re-anchored to template position 0 before the next Viterbi round, preventing
  indel-induced phase drift on alignable fields while keeping deep-subfamily bootstrap (`< 0.62`) intact.
  Fixes parent-level indexing when the constellation decomposes level-2+ recursive leaves (`deepest_hor_level + 1`
  instead of `leaf.level`, resolving the 19 non-tiling HG002 units) and adds `--verify-nested-support` to require
  whole-array autocorrelation support inside recursive descent.
- **v1.11.0** routes every array to an expert: short-period repeats keep their own anchor, homogeneous arrays are
  phased by the k-mer expert, and heterogeneous HORs (e.g. the cat 113-bp fields, monomers up to ~45% apart) by a
  new MSA expert: wrap-around alignment of the whole array to a star-MSA family consensus, with a spacer state
  and descent to a family monomer when the own decomposition stopped at a HOR. On the cat benchmark the fields
  share one phase (boundaries within 5 bp of nhmmer with one offset for all fields: 78–79%, v1.9.1: 21–27%) and
  35 / 48 of 41 / 51 fields reach the 113-bp monomer (v1.9.1: 30 / 39). Also: partial HOR pieces (`template_hor_partial`), gap units filled with own boundaries (`own_in_gap`),
  `mono_period` as the median leaf length, new `.summary.tsv` columns `phase_expert` and `homogeneity`.
  The **structure model** (default; `--no-structure` for the router above) checks the plain tandem assumptions and
  routes around them: both strands in one periodic alignment (inversions), the array's own monomer consensus
  learned from its turns (subfamily HORs), spacer for inserts and composite units, descent by turn significance
  rather than whole multiples, and long repeats inside short-period arrays. All 41 / 51 cat fields reach the
  113-bp monomer; new `.summary.tsv` column `structure`.
- **v1.10.0** makes family phase the default. On 58,639 *A. thaliana* CEN178 reads every CEN178 family is cut at
  one phase, within 1 bp for 178- vs 179-bp variants (the four phases reported for the first draft are gone), and 76.6% of monomer occurrences fall in forms
  seen at least ½·c0 = 41 times (v1.9.1 own anchors: 62.7%). The default run takes 1.27× the `--no-phase-sync`
  time on the zebra finch panel.
  Family phase: a first pass builds family templates from the input, and every array
  (read) of a family is oriented to one strand and cut at one shared position of the monomer, so pieces of the same
  locus are comparable across reads. `--templates` supplies the templates instead; `--no-phase-sync` restores the
  v1.9.x cuts byte for byte (plus three new `.summary.tsv` columns: `family_id`, `phase_source`,
  `template_score`). Phased arrays have no `sub_hor` rows. The benchmark scripts and the paper notebook pass
  `--no-phase-sync` to binaries that support it, so they keep reproducing the published tables.
- **v1.9.1** keeps the piece before the first constellation cut as a flank child (v1.9.0 dropped it, so a few HOR
  copies were not tiled by their monomers), and adds `scripts/benchmark/check_tiling.py`, one-to-one boundary matching
  in the sweep-set scorer, and the corrected cat benchmark scripts (Table 5 / Figure 2 from one table, boundary check
  against `nhmmer`).
- **v1.9.0** adds a per-level regime router: at every level of the descent, arrays whose units are
  homogeneous keep the v1.8.2 single-anchor cut, and arrays whose monomers are too diverged for one exact
  anchor are cut with a circularly phased 7-mer constellation (`src/rust/arraysplitter/src/constellation.rs`).
  Benchmark: `scripts/benchmark/cat113/` (domestic cat 113-bp HORs).
- **v1.8.2** (commit `433722a`) is the single-anchor release and the baseline in that benchmark.

## Citation

If you use ArraySplitter in your research, please cite:
[Publication pending]

## Contact

For questions or support: ad3002@gmail.com
