//! Autocorrelation-based period detection for satellite DNA arrays
//!
//! Computes the fraction of matching nucleotides at offset d to detect periodicity.
//! The best period is the offset with the maximum excess over random expectation.

/// True for an unambiguous DNA base (A/C/G/T, either case).
#[inline]
pub fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')
}

/// Check whether all bytes in the slice are unambiguous ACGT.
#[inline]
pub fn is_all_acgt(seq: &[u8]) -> bool {
    seq.iter().all(|&b| is_acgt(b))
}

/// Count matching bytes between two slices using 32-byte chunks (auto-vectorized by LLVM).
#[inline]
pub fn count_matches(s1: &[u8], s2: &[u8]) -> usize {
    let mut matches = 0;
    let c1 = s1.chunks_exact(32);
    let c2 = s2.chunks_exact(32);
    let r1 = c1.remainder();
    let r2 = c2.remainder();

    for (a, b) in c1.zip(c2) {
        let mut m = 0;
        for i in 0..32 {
            if a[i] == b[i] {
                m += 1;
            }
        }
        matches += m;
    }
    for (&a, &b) in r1.iter().zip(r2) {
        if a == b {
            matches += 1;
        }
    }
    matches
}

/// Compute autocorrelation at a specific offset d.
/// Returns the fraction of *unambiguous* position pairs where seq[i] == seq[i+d].
///
/// Only positions where BOTH `seq[i]` and `seq[i+d]` are unambiguous A/C/G/T are
/// counted; ambiguous bases (N, IUPAC degeneracy codes) are excluded from both the
/// match count and the divisor. This keeps the numerator/denominator consistent with
/// `random_expectation()` (which is computed over A/C/G/T only) — otherwise a run of
/// N's would inflate the autocorrelation (N == N counted as a match) and manufacture
/// spurious periodicity.
pub fn autocorrelation(seq: &[u8], d: usize) -> f64 {
    if d == 0 || d >= seq.len() {
        return 0.0;
    }

    let n = seq.len() - d;
    if n == 0 {
        return 0.0;
    }

    let s1 = &seq[..n];
    let s2 = &seq[d..];

    // Fast path: if the sequence has no ambiguous bases (the case for >99.9% of
    // satellite DNA), all positions are valid and matches are counted in 32-byte SIMD chunks.
    if let Some(packed) = PackedAcgt::try_new(seq) {
        return packed.count_matches_at_lag(d) as f64 / n as f64;
    }
    if is_all_acgt(seq) {
        let matches = count_matches(s1, s2);
        return matches as f64 / n as f64;
    }

    // Fallback: exclude ambiguous bases from both numerator and denominator
    let mut matches = 0usize;
    let mut valid = 0usize;
    for (&a, &b) in s1.iter().zip(s2.iter()) {
        if is_acgt(a) && is_acgt(b) {
            valid += 1;
            if a == b {
                matches += 1;
            }
        }
    }

    if valid == 0 {
        return 0.0;
    }
    matches as f64 / valid as f64
}

/// Compute random expectation from nucleotide composition.
/// This is sum(freq_i^2) for each nucleotide, which is the expected
/// autocorrelation for a random sequence with the same composition.
pub fn random_expectation(seq: &[u8]) -> f64 {
    if seq.is_empty() {
        return 0.25; // uniform distribution
    }

    let mut counts = [0usize; 4]; // A, C, G, T
    for &b in seq {
        match b {
            b'A' | b'a' => counts[0] += 1,
            b'C' | b'c' => counts[1] += 1,
            b'G' | b'g' => counts[2] += 1,
            b'T' | b't' => counts[3] += 1,
            _ => {}
        }
    }

    let total = counts.iter().sum::<usize>() as f64;
    if total == 0.0 {
        return 0.25;
    }

    counts
        .iter()
        .map(|&c| {
            let f = c as f64 / total;
            f * f
        })
        .sum()
}

/// Compute autocorrelation at offset d using subsampling for large sequences.
/// For sequences > SAMPLE_THRESHOLD, samples N_SAMPLE positions instead of all.
fn autocorrelation_sampled(seq: &[u8], d: usize, sample_positions: Option<&[usize]>, all_acgt: bool) -> f64 {
    if d == 0 || d >= seq.len() {
        return 0.0;
    }

    match sample_positions {
        Some(positions) => {
            // Use precomputed sample positions; count only unambiguous pairs
            // (same rule as the full `autocorrelation`).
            let mut matches = 0usize;
            let mut valid = 0usize;
            if all_acgt {
                for &p in positions {
                    if p + d < seq.len() {
                        valid += 1;
                        if seq[p] == seq[p + d] {
                            matches += 1;
                        }
                    }
                }
            } else {
                for &p in positions {
                    if p + d < seq.len() && is_acgt(seq[p]) && is_acgt(seq[p + d]) {
                        valid += 1;
                        if seq[p] == seq[p + d] {
                            matches += 1;
                        }
                    }
                }
            }
            if valid == 0 {
                return 0.0;
            }
            matches as f64 / valid as f64
        }
        None => {
            if all_acgt {
                let n = seq.len() - d;
                let matches = count_matches(&seq[..n], &seq[d..]);
                matches as f64 / n as f64
            } else {
                autocorrelation(seq, d)
            }
        }
    }
}

/// Generate deterministic sample positions for subsampling using stratified
/// jittered sampling (SplitMix64) to prevent aliasing with repeat periods.
fn generate_sample_positions(seq_len: usize, n_samples: usize) -> Vec<usize> {
    if seq_len <= n_samples {
        return (0..seq_len).collect();
    }
    // Fixed seed ensures 100% deterministic reproducibility across runs and platforms
    let mut state: u64 = 0x9e3779b97f4a7c15;
    let mut positions = Vec::with_capacity(n_samples);
    for i in 0..n_samples {
        state = state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        let rand_val = z ^ (z >> 31);

        let bin_start = i * seq_len / n_samples;
        let bin_end = (i + 1) * seq_len / n_samples;
        let bin_len = bin_end - bin_start;
        let offset = if bin_len > 0 { (rand_val as usize) % bin_len } else { 0 };
        positions.push(bin_start + offset);
    }
    positions
}

/// Bit-packed 2-bit plane representation of an unambiguous ACGT sequence:
/// 64 bases per `(hi[w], lo[w])` pair, allowing exact lag-`d` match counting
/// at 64 bases per `(!(h1 ^ h2) & !(l1 ^ l2)).count_ones()` instruction.
pub struct PackedAcgt {
    len: usize,
    hi: Vec<u64>,
    lo: Vec<u64>,
}

impl PackedAcgt {
    /// Pack `seq` if all bytes are unambiguous ACGT (case-insensitive via `(b >> 1) & 3`,
    /// wait: notice `'a'` and `'A'` have identical `(b >> 1) & 3`, whereas `count_matches`
    /// checks byte equality `a == b`; all normalised sequences are uppercase, so require
    /// pure uppercase ACGT here to stay 100% identical to byte equality on mixed-case tests).
    pub fn try_new(seq: &[u8]) -> Option<Self> {
        if !seq.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
            return None;
        }
        let words = seq.len() / 64 + 2;
        let mut hi = vec![0u64; words];
        let mut lo = vec![0u64; words];
        for (i, &b) in seq.iter().enumerate() {
            let code = ((b >> 1) & 3) as u64;
            let w = i >> 6;
            let r = i & 63;
            lo[w] |= (code & 1) << r;
            hi[w] |= ((code >> 1) & 1) << r;
        }
        Some(Self { len: seq.len(), hi, lo })
    }

    #[inline]
    pub fn count_matches_at_lag(&self, d: usize) -> usize {
        if d == 0 || d >= self.len {
            return 0;
        }
        let n = self.len - d;
        let full_words = n >> 6;
        let rem_bits = n & 63;
        let w_off = d >> 6;
        let b_off = d & 63;
        let mut matches = 0usize;

        if b_off == 0 {
            for w in 0..full_words {
                let eq = !(self.hi[w] ^ self.hi[w + w_off]) & !(self.lo[w] ^ self.lo[w + w_off]);
                matches += eq.count_ones() as usize;
            }
            if rem_bits > 0 {
                let w = full_words;
                let mask = (1u64 << rem_bits) - 1;
                let eq = !(self.hi[w] ^ self.hi[w + w_off]) & !(self.lo[w] ^ self.lo[w + w_off]);
                matches += (eq & mask).count_ones() as usize;
            }
        } else {
            let inv = 64 - b_off;
            for w in 0..full_words {
                let h2 = (self.hi[w + w_off] >> b_off) | (self.hi[w + w_off + 1] << inv);
                let l2 = (self.lo[w + w_off] >> b_off) | (self.lo[w + w_off + 1] << inv);
                let eq = !(self.hi[w] ^ h2) & !(self.lo[w] ^ l2);
                matches += eq.count_ones() as usize;
            }
            if rem_bits > 0 {
                let w = full_words;
                let mask = (1u64 << rem_bits) - 1;
                let h2 = (self.hi[w + w_off] >> b_off) | (self.hi[w + w_off + 1] << inv);
                let l2 = (self.lo[w + w_off] >> b_off) | (self.lo[w + w_off + 1] << inv);
                let eq = !(self.hi[w] ^ h2) & !(self.lo[w] ^ l2);
                matches += (eq & mask).count_ones() as usize;
            }
        }
        matches
    }
}

/// Find the best period in a given range [min_d, max_d].
/// Returns (period, autocorr_value, excess_over_random) or None if no periodicity detected.
///
/// `excess_floor` is the minimum excess-over-random the peak must exceed for the
/// candidate to be accepted. The CLI default is 0.05; the `--excess-floor` flag
/// passes other values through.
///
/// For sequences > 50KB, uses position subsampling (10000 positions) to keep
/// computation time constant regardless of sequence length.
pub fn find_period(seq: &[u8], min_d: usize, max_d: usize, excess_floor: f64) -> Option<(usize, f64, f64)> {
    if seq.len() < min_d + 1 {
        return None;
    }

    let random_exp = random_expectation(seq);
    let effective_max = max_d.min(seq.len() / 2); // need at least 2 copies

    if min_d > effective_max {
        return None;
    }

    let all_acgt = is_all_acgt(seq);

    // For large sequences, use subsampling
    const SAMPLE_THRESHOLD: usize = 50_000;
    const N_SAMPLES: usize = 10_000;

    let mut best_period = 0;
    let mut best_autocorr = 0.0f64;
    let mut best_excess = 0.0f64;

    if seq.len() > SAMPLE_THRESHOLD {
        let positions = generate_sample_positions(seq.len(), N_SAMPLES);
        if all_acgt {
            // Pre-extract sampled bases into a contiguous 10 KB L1-resident array
            // and hoist the monotone `p + d < seq.len()` cutoff out of the inner loop.
            let sample_bases: Vec<u8> = positions.iter().map(|&p| seq[p]).collect();
            let mut valid_len = positions.len();
            for d in min_d..=effective_max {
                let limit = seq.len() - d;
                while valid_len > 0 && positions[valid_len - 1] >= limit {
                    valid_len -= 1;
                }
                if valid_len == 0 {
                    continue;
                }
                let mut matches = 0usize;
                for k in 0..valid_len {
                    // Safety: positions[k] < seq.len() - d, so positions[k] + d < seq.len().
                    if sample_bases[k] == unsafe { *seq.get_unchecked(positions[k] + d) } {
                        matches += 1;
                    }
                }
                let ac = matches as f64 / valid_len as f64;
                let excess = ac - random_exp;
                if excess > best_excess {
                    best_excess = excess;
                    best_autocorr = ac;
                    best_period = d;
                }
            }
        } else {
            for d in min_d..=effective_max {
                let ac = autocorrelation_sampled(seq, d, Some(&positions), false);
                let excess = ac - random_exp;
                if excess > best_excess {
                    best_excess = excess;
                    best_autocorr = ac;
                    best_period = d;
                }
            }
        }
    } else if let Some(packed) = PackedAcgt::try_new(seq) {
        for d in min_d..=effective_max {
            let n = seq.len() - d;
            let ac = packed.count_matches_at_lag(d) as f64 / n as f64;
            let excess = ac - random_exp;
            if excess > best_excess {
                best_excess = excess;
                best_autocorr = ac;
                best_period = d;
            }
        }
    } else {
        for d in min_d..=effective_max {
            let ac = autocorrelation_sampled(seq, d, None, all_acgt);
            let excess = ac - random_exp;
            if excess > best_excess {
                best_excess = excess;
                best_autocorr = ac;
                best_period = d;
            }
        }
    }

    // Validate: peak excess must clear the configured floor.
    if best_excess < excess_floor {
        return None;
    }

    Some((best_period, best_autocorr, best_excess))
}

/// Find the best period with harmonic/sub-period refinement.
/// After finding the raw peak, checks all small divisors of the period
/// to find the fundamental (shortest period with similar autocorrelation).
/// This handles cases like TTAGGG (period 6) where the raw scan might
/// find d=30 (5×6) if min_d > 6.
///
/// The same `excess_floor` that gates `find_period` also gates the sub-period
/// acceptance below — a divisor only becomes the fundamental if its excess
/// still clears the floor.
pub fn find_period_refined(seq: &[u8], min_d: usize, max_d: usize, excess_floor: f64) -> Option<(usize, f64, f64)> {
    let result = find_period(seq, min_d, max_d, excess_floor)?;
    let (period, autocorr, excess) = result;

    let random_exp = random_expectation(seq);

    // Check all divisors of period from smallest to largest
    // If a sub-period has similar autocorrelation, it's the fundamental
    let mut best_sub = period;
    let mut best_sub_ac = autocorr;
    let mut best_sub_excess = excess;

    // Check divisors: 2, 3, 4, 5, ... up to sqrt(period)
    // For each divisor d, check both d and period/d
    let mut divisors: Vec<usize> = Vec::new();
    let mut i = 2;
    while i * i <= period {
        if period % i == 0 {
            divisors.push(i);
            if i != period / i {
                divisors.push(period / i);
            }
        }
        i += 1;
    }
    divisors.sort();

    for sub_p in divisors {
        if sub_p < min_d {
            continue;
        }
        if sub_p >= best_sub {
            break; // Already found a smaller fundamental
        }

        let sub_ac = autocorrelation(seq, sub_p);
        let sub_excess = sub_ac - random_exp;

        // If sub-period has ≥80% of the full period's excess, it's the fundamental
        if sub_excess >= excess * 0.8 && sub_excess >= excess_floor {
            best_sub = sub_p;
            best_sub_ac = sub_ac;
            best_sub_excess = sub_excess;
            break; // Take the smallest valid sub-period
        }
    }

    Some((best_sub, best_sub_ac, best_sub_excess))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_autocorrelation_perfect_repeat() {
        // "ACGT" repeated → period 4 should have autocorrelation = 1.0
        let seq = b"ACGTACGTACGTACGT";
        let ac = autocorrelation(seq, 4);
        assert!((ac - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_autocorrelation_no_repeat() {
        // Random-ish sequence, autocorrelation at arbitrary offset should be ~0.25
        let seq = b"ACGTTAGCAGTCGATCAGTCAGTCGATCGATCGATCAGTCAGTCAGTCAGT";
        let ac = autocorrelation(seq, 7);
        assert!(ac < 0.5); // Should not be strongly periodic at offset 7
    }

    #[test]
    fn test_autocorrelation_excludes_ambiguous() {
        // A run of N's must NOT be counted as matches (would manufacture periodicity).
        let all_n = b"NNNNNNNNNNNNNNNN";
        assert_eq!(autocorrelation(all_n, 4), 0.0, "all-N sequence must give 0, not 1.0");

        // "ACGT"x4 then an N block: the N positions are excluded, so the period-4
        // autocorrelation over the real region stays 1.0 (neither inflated nor diluted).
        let mixed = b"ACGTACGTACGTACGTNNNNNNNN";
        let ac = autocorrelation(mixed, 4);
        assert!((ac - 1.0).abs() < 1e-10, "period-4 autocorr should be 1.0, got {}", ac);
    }

    #[test]
    fn test_random_expectation_uniform() {
        let seq = b"ACGTACGTACGTACGT";
        let re = random_expectation(seq);
        // Uniform composition: each nucleotide = 0.25, sum(0.25^2) = 0.25
        assert!((re - 0.25).abs() < 1e-10);
    }

    #[test]
    fn test_random_expectation_biased() {
        let seq = b"AAAAAAAAAA"; // All A
        let re = random_expectation(seq);
        // Only A: freq_A = 1.0, sum = 1.0
        assert!((re - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_find_period_simple() {
        // 10 copies of "ACGT" → period should be 4
        let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let result = find_period(seq, 2, 20, 0.05);
        assert!(result.is_some());
        let (period, autocorr, excess) = result.unwrap();
        assert_eq!(period, 4);
        assert!((autocorr - 1.0).abs() < 1e-10);
        assert!(excess > 0.5); // Well above random
    }

    #[test]
    fn test_find_period_longer() {
        // "ACGTTAGC" repeated → period 8
        let unit = b"ACGTTAGC";
        let mut seq = Vec::new();
        for _ in 0..20 {
            seq.extend_from_slice(unit);
        }
        let result = find_period(&seq, 2, 50, 0.05);
        assert!(result.is_some());
        let (period, _, _) = result.unwrap();
        assert_eq!(period, 8);
    }

    #[test]
    fn test_find_period_no_periodicity() {
        // A truly non-periodic sequence: use a linear congruential generator
        // Need a long sequence (5000bp) so that spurious peaks are below threshold
        // Standard error of autocorrelation ≈ 1/sqrt(n-d), so for n=5000, SE ≈ 0.014
        let mut seq = Vec::with_capacity(5000);
        let mut state: u64 = 12345;
        for _ in 0..5000 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let nucleotide = match (state >> 33) % 4 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            };
            seq.push(nucleotide);
        }
        // Search for periods in range [50, 500] — should find nothing significant
        let result = find_period(&seq, 50, 500, 0.05);
        assert!(result.is_none());
    }

    #[test]
    fn test_find_period_with_mutations() {
        // "ACGTTAGC" repeated with mutations at varying positions within each copy
        // This ensures mutations don't create a super-period
        let unit = b"ACGTTAGC";
        let mut seq = Vec::new();
        for _ in 0..30 {
            seq.extend_from_slice(unit);
        }
        // Mutate one position per copy at different offsets within the monomer
        // This disrupts the period slightly but keeps it dominant
        let offsets = [0, 2, 5, 1, 4, 7, 3, 6, 2, 0, 5, 1, 7, 3, 4,
                       6, 0, 2, 5, 7, 1, 3, 4, 6, 0, 2, 5, 7, 1, 3];
        for (copy_idx, &offset) in offsets.iter().enumerate() {
            let pos = copy_idx * 8 + offset;
            if pos < seq.len() {
                seq[pos] = match seq[pos] {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'A',
                    _ => b'C',
                };
            }
        }

        let result = find_period(&seq, 2, 50, 0.05);
        assert!(result.is_some());
        let (period, _autocorr, excess) = result.unwrap();
        // Period should be 8 (or a harmonic like 16, 24 in rare cases)
        assert!(period % 8 == 0, "Expected period to be multiple of 8, got {}", period);
        assert!(excess > 0.05); // Should be detectable
    }

    #[test]
    fn test_find_period_refined_telomere() {
        // TTAGGG repeated 100 times → period should be 6, not 30 or 12
        let unit = b"TTAGGG";
        let mut seq = Vec::new();
        for _ in 0..100 {
            seq.extend_from_slice(unit);
        }
        let result = find_period_refined(&seq, 5, 200, 0.05);
        assert!(result.is_some());
        let (period, autocorr, _) = result.unwrap();
        assert_eq!(period, 6, "Telomere period should be 6, got {}", period);
        assert!((autocorr - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_find_period_refined_aatgg() {
        // AATGG repeated → period should be 5, not 30
        let unit = b"AATGG";
        let mut seq = Vec::new();
        for _ in 0..100 {
            seq.extend_from_slice(unit);
        }
        let result = find_period_refined(&seq, 5, 200, 0.05);
        assert!(result.is_some());
        let (period, _, _) = result.unwrap();
        assert_eq!(period, 5, "AATGG period should be 5, got {}", period);
    }

    #[test]
    fn test_find_period_refined_no_false_subperiod() {
        // "ACGTTAGC" (period 8) should NOT be reduced to period 4 or 2
        let unit = b"ACGTTAGC";
        let mut seq = Vec::new();
        for _ in 0..50 {
            seq.extend_from_slice(unit);
        }
        let result = find_period_refined(&seq, 5, 200, 0.05);
        assert!(result.is_some());
        let (period, _, _) = result.unwrap();
        assert_eq!(period, 8, "ACGTTAGC period should be 8, got {}", period);
    }

    #[test]
    fn test_autocorrelation_zero_offset() {
        let seq = b"ACGT";
        assert_eq!(autocorrelation(seq, 0), 0.0);
    }

    #[test]
    fn test_autocorrelation_too_large_offset() {
        let seq = b"ACGT";
        assert_eq!(autocorrelation(seq, 10), 0.0);
    }

    #[test]
    fn test_packed_acgt_matches_scalar_across_word_boundaries() {
        let mut seed: u64 = 0x517C_C1B7_2722_0A95;
        let mut next_base = || -> u8 {
            seed = seed.wrapping_mul(2862933555777941757).wrapping_add(3037000493);
            b"ACGT"[((seed >> 62) & 3) as usize]
        };
        for len in [2usize, 63, 64, 65, 127, 128, 129, 300] {
            let seq: Vec<u8> = (0..len).map(|_| next_base()).collect();
            let packed = PackedAcgt::try_new(&seq).expect("pure uppercase ACGT must pack");
            for d in [1usize, 2, 7, 63, 64, 65, 127, 128, 129, len - 1] {
                if d >= len {
                    continue;
                }
                let expected = (0..len - d).filter(|&i| seq[i] == seq[i + d]).count();
                assert_eq!(packed.count_matches_at_lag(d), expected, "len={}, d={}", len, d);
            }
        }
        assert!(PackedAcgt::try_new(b"ACGTacgt").is_none());
        assert!(PackedAcgt::try_new(b"ACGTNACGT").is_none());
    }
}
