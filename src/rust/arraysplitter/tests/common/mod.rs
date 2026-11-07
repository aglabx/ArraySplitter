//! Shared simulation for the phase-sync tests: one HOR array of three 178-bp
//! monomer variants and random reads from it (substitutions only, so read
//! coordinates map back to the array exactly).
#![allow(dead_code)]

use arraysplitter_rs::get_revcomp;

pub const MONO: usize = 178;
pub const N_HOR: usize = 40;

/// SplitMix64: deterministic, dependency-free RNG for the simulation.
pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    pub fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4)]
    }
    pub fn mutate(&mut self, seq: &mut [u8], rate_per_mille: usize) {
        for b in seq.iter_mut() {
            if self.below(1000) < rate_per_mille {
                let mut nb = self.base();
                while nb == *b {
                    nb = self.base();
                }
                *b = nb;
            }
        }
    }
}

/// The source array (forward strand) and monomer variant A.
pub fn simulate_array() -> (Vec<u8>, Vec<u8>) {
    let mut rng = Rng(178);
    let a: Vec<u8> = (0..MONO).map(|_| rng.base()).collect();
    let mut b = a.clone();
    rng.mutate(&mut b, 80);
    let mut c = a.clone();
    rng.mutate(&mut c, 80);
    let mut array = Vec::with_capacity(3 * MONO * N_HOR);
    for _ in 0..N_HOR {
        for m in [&a, &b, &c] {
            let mut copy = m.clone();
            rng.mutate(&mut copy, 10);
            array.extend_from_slice(&copy);
        }
    }
    (array, a)
}

pub struct Read {
    pub offset: usize,
    pub reverse: bool,
    pub seq: String,
}

pub fn simulate_reads(array: &[u8], n: usize) -> Vec<Read> {
    let mut rng = Rng(2026);
    let read_len = 8000;
    (0..n)
        .map(|i| {
            let offset = rng.below(array.len() - read_len);
            let mut window = array[offset..offset + read_len].to_vec();
            rng.mutate(&mut window, 10);
            let fwd = String::from_utf8(window).unwrap();
            let reverse = i % 2 == 1;
            let seq = if reverse { get_revcomp(&fwd) } else { fwd };
            Read { offset, reverse, seq }
        })
        .collect()
}


/// The three monomer variants of `simulate_array` (same RNG stream).
pub fn simulate_variants() -> [Vec<u8>; 3] {
    let mut rng = Rng(178);
    let a: Vec<u8> = (0..MONO).map(|_| rng.base()).collect();
    let mut b = a.clone();
    rng.mutate(&mut b, 80);
    let mut c = a.clone();
    rng.mutate(&mut c, 80);
    [a, b, c]
}

/// Reads with substitutions, insertions and deletions (rates per mille).
pub fn simulate_noisy_reads(array: &[u8], n: usize, sub: usize, ins: usize, del: usize) -> Vec<Read> {
    let mut rng = Rng(4242);
    let read_len = 8000;
    (0..n)
        .map(|i| {
            let offset = rng.below(array.len() - read_len);
            let mut out = Vec::with_capacity(read_len + 100);
            for &b in &array[offset..offset + read_len] {
                let r = rng.below(1000);
                if r < del {
                    continue;
                }
                if r < del + ins {
                    out.push(rng.base());
                }
                if rng.below(1000) < sub {
                    let mut nb = rng.base();
                    while nb == b {
                        nb = rng.base();
                    }
                    out.push(nb);
                } else {
                    out.push(b);
                }
            }
            let fwd = String::from_utf8(out).unwrap();
            let reverse = i % 2 == 1;
            let seq = if reverse { get_revcomp(&fwd) } else { fwd };
            Read { offset, reverse, seq }
        })
        .collect()
}
