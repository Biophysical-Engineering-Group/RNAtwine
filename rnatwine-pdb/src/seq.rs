//! Sequence resolution, including the pair-consistent random fallback.
//!
//! Python: `io/pdb.py::read_sequence` and `random_sequence`, plus the
//! five-source preference order inlined in `export_pdb`.

use std::collections::BTreeMap;

use rnatwine_core::model::build::RelaxationCase;
use rnatwine_core::model::kissing_loop as klm;

/// Watson-Crick complement used when a random draw at one position fixes its
/// partner. Python: `WC_COMPLEMENT`.
#[must_use]
pub fn wc_complement(b: char) -> Option<char> {
    match b {
        'A' => Some('U'),
        'U' => Some('A'),
        'G' => Some('C'),
        'C' => Some('G'),
        _ => None,
    }
}

/// The base forced at a non-canonical same-base pair. Python:
/// `NONCANONICAL_SAME_BASE`.
///
/// The A:A symmetric bulge that flanks every kissing loop in this design family
/// has both members adenine, so complementing it would write A:U and destroy the
/// motif's identity. MEASURED upstream: 4 such nucleotides on Origami_base, 20
/// on 6HBC_revised, 108 on Rect_plus11.
pub const NONCANONICAL_SAME_BASE: char = 'A';

/// What [`random_sequence`] did, so the provenance is auditable.
#[derive(Debug, Clone, PartialEq)]
pub struct RandomSequenceReport {
    /// Nucleotides.
    pub n_nt: usize,
    /// Pairs whose partner was set by complementing a draw.
    pub n_pairs_drawn: usize,
    /// Unpaired positions drawn freely.
    pub n_unpaired: usize,
    /// Positions forced to A by the bulge annotation.
    pub n_noncanonical_forced: usize,
    /// Declared pairs that still read non-complementary — should be zero.
    pub n_mismatched_pairs: usize,
    /// The GC fraction requested.
    pub gc_fraction: f64,
    /// The seed.
    pub seed: u64,
}

/// numpy's PCG64 XSL-RR 128/64, seeded the way `default_rng(seed)` seeds it.
///
/// # Why this is here at all
///
/// `random_sequence` draws from `numpy.random.default_rng(seed).choice(...)`, and
/// a design with N/K placeholders gets its whole base assignment from that
/// stream. If the Rust exporter drew from a different generator the two
/// implementations would place *different molecules* and no coordinate
/// comparison would mean anything — the parity test would be comparing a random
/// structure to another random structure.
///
/// So the stream is reproduced. Verified against numpy 2.4.6 by
/// `RNAtwine/porting/_pcg_probe.py`: the raw 64-bit outputs, the doubles
/// (`(x >> 11) * 2^-53`), and `choice`'s cumulative-search mapping all agree
/// exactly for seeds 0, 1, 7 and 20260830.
///
/// The alternative — refusing to export placeholder-bearing designs — would make
/// three of the six parity fixtures unexportable, since `origami_base`,
/// `origami_plus2` and `3HT` all carry placeholders.
#[derive(Debug, Clone, Copy)]
pub struct Pcg64 {
    state: u128,
    inc: u128,
}

impl Pcg64 {
    /// The LCG multiplier PCG64 uses.
    const MULT: u128 = 0x2360_ed05_1fc6_5da4_4385_df64_9fcc_f645;

    /// Seed exactly as `numpy.random.default_rng(seed)` does.
    ///
    /// numpy runs the seed through `SeedSequence(seed).generate_state(4, uint64)`
    /// to get a 128-bit state and a 128-bit sequence selector, then does one LCG
    /// step, adds the state, and steps again.
    #[must_use]
    pub fn new(seed: u64) -> Self {
        let w = seed_sequence_state4(seed);
        let s = (u128::from(w[0]) << 64) | u128::from(w[1]);
        let i = (u128::from(w[2]) << 64) | u128::from(w[3]);
        let inc = (i << 1) | 1;
        let mut state = inc;
        state = state.wrapping_add(s);
        state = state.wrapping_mul(Self::MULT).wrapping_add(inc);
        Self { state, inc }
    }

    /// The next 64-bit output. numpy steps the LCG first, then outputs.
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_mul(Self::MULT).wrapping_add(self.inc);
        let hi = (self.state >> 64) as u64;
        let lo = self.state as u64;
        let x = hi ^ lo;
        let r = (hi >> 58) as u32;
        x.rotate_right(r)
    }

    /// A double in `[0, 1)`, numpy's `random()`: the top 53 bits scaled.
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / 9_007_199_254_740_992.0)
    }

    /// `numpy.random.Generator.choice(items, p=weights)`.
    ///
    /// One uniform double, located in the cumulative sum by a right-side search
    /// — verified against numpy's own output in `_pcg_probe.py` for both uniform
    /// and non-uniform weights.
    pub fn choice(&mut self, items: &[char], weights: &[f64]) -> char {
        let u = self.next_f64();
        let mut acc = 0.0;
        for (k, w) in weights.iter().enumerate() {
            acc += w;
            // `searchsorted(cum, u, side="right")`: the first index whose
            // cumulative weight is strictly greater than u.
            if acc > u {
                return items[k];
            }
        }
        items[items.len() - 1]
    }
}

/// numpy's `SeedSequence(seed).generate_state(4, dtype=uint64)`.
///
/// The SeedSequence hashing mix, as numpy implements it: a 32-bit entropy pool
/// seeded from the entropy and the (empty) spawn key, then a hashmix-based
/// generator. Reproduced in 32-bit words and packed into 64-bit pairs, which is
/// how numpy's `generate_state(n, uint64)` assembles them (low word first).
fn seed_sequence_state4(seed: u64) -> [u64; 4] {
    const POOL_SIZE: usize = 4;
    const INIT_A: u32 = 0x43b0_d7e5;
    const MULT_A: u32 = 0x931e_8875;
    const INIT_B: u32 = 0x8b51_f9dd;
    const MULT_B: u32 = 0x58f3_8ded;
    const MIX_MULT_L: u32 = 0xca01_f9dd;
    const MIX_MULT_R: u32 = 0x4973_f715;
    const XSHIFT: u32 = 16;

    // The entropy, as 32-bit words, little end first — numpy's
    // `_coerce_to_uint32_array` on a Python int.
    let mut entropy: Vec<u32> = vec![seed as u32, (seed >> 32) as u32];
    while entropy.len() > 1 && *entropy.last().expect("non-empty") == 0 {
        entropy.pop();
    }

    // mix_entropy: seed the pool with hashes of the entropy, then mix pairwise.
    let mut hash_const = INIT_A;
    let hash = |value: u32, hc: &mut u32| -> u32 {
        let mut v = value ^ *hc;
        *hc = hc.wrapping_mul(MULT_A);
        v = v.wrapping_mul(*hc);
        v ^= v >> XSHIFT;
        v
    };
    let mix = |x: u32, y: u32| -> u32 {
        let mut r = MIX_MULT_L
            .wrapping_mul(x)
            .wrapping_sub(MIX_MULT_R.wrapping_mul(y));
        r ^= r >> XSHIFT;
        r
    };

    let mut pool = [0u32; POOL_SIZE];
    for i in 0..POOL_SIZE {
        pool[i] = hash(entropy.get(i).copied().unwrap_or(0), &mut hash_const);
    }
    for i_src in 0..POOL_SIZE {
        for i_dst in 0..POOL_SIZE {
            if i_src != i_dst {
                pool[i_dst] = mix(pool[i_dst], hash(pool[i_src], &mut hash_const));
            }
        }
    }
    for i_src in POOL_SIZE..entropy.len() {
        for i_dst in 0..POOL_SIZE {
            pool[i_dst] = mix(pool[i_dst], hash(entropy[i_src], &mut hash_const));
        }
    }

    // generate_state: the pool run through the hashmix generator.
    let mut state32 = [0u32; 8];
    let mut hash_const = INIT_B;
    for (i, out) in state32.iter_mut().enumerate() {
        let mut data = pool[i % POOL_SIZE];
        data ^= hash_const;
        hash_const = hash_const.wrapping_mul(MULT_B);
        data = data.wrapping_mul(hash_const);
        data ^= data >> XSHIFT;
        *out = data;
    }
    [
        u64::from(state32[0]) | (u64::from(state32[1]) << 32),
        u64::from(state32[2]) | (u64::from(state32[3]) << 32),
        u64::from(state32[4]) | (u64::from(state32[5]) << 32),
        u64::from(state32[6]) | (u64::from(state32[7]) << 32),
    ]
}

/// A random sequence CONSISTENT WITH THE DESIGN'S PAIRING.
///
/// Python: `io/pdb.py::random_sequence`.
///
/// # Why not a per-position draw
///
/// The obvious implementation — pick a base independently at every index —
/// produces a structure whose "base pairs" are mismatched at roughly 3/4 of
/// every paired site, because a pair is not two free choices: drawing at
/// position `i` FIXES its partner. Measured share of pair-constrained positions:
/// Origami_base 160 of 194 (83%), 6HBC_revised 630 of 720 (88%), Rect_plus11
/// 2160 of 2523 (86%).
///
/// So the draw is per PAIR: choose the base at the lower index, set the partner
/// from [`wc_complement`]. Unpaired nucleotides are drawn freely.
///
/// # The exception that makes this more than bookkeeping
///
/// The A:A symmetric bulge flanking each kissing loop is NON-CANONICAL, both
/// members adenine. Complementing it would write A:U and the exporter would then
/// place a Watson-Crick step where the library has a trans pair. Those positions
/// are forced to A on both sides FIRST, from the design's own bulge annotation
/// rather than from sequence, so the canonical pass cannot overwrite them.
///
/// This replaces an all-G fallback, which wrote a purine ring at every pyrimidine
/// position and so gave every pyrimidine a wrong C1'-N1 glycosidic bond.
#[must_use]
pub fn random_sequence(
    case: &RelaxationCase,
    seed: u64,
    gc_fraction: f64,
) -> (Vec<char>, RandomSequenceReport) {
    let n = case.pos_built.len();
    let mut rng = Pcg64::new(seed);
    let mut seq: Vec<Option<char>> = vec![None; n];

    let mut partner: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in &case.pairs {
        partner.insert(a, b);
        partner.insert(b, a);
    }

    // Non-canonical same-base pairs FIRST.
    let mut n_nc = 0usize;
    for (a, b) in klm::bulge_pairs(&case.pos_built, &case.pairs, klm::NONCANONICAL_PAIR_TOL_NM) {
        if a < n && b < n {
            seq[a] = Some(NONCANONICAL_SAME_BASE);
            seq[b] = Some(NONCANONICAL_SAME_BASE);
            n_nc += 2;
        }
    }

    let gc = gc_fraction;
    // Python: `weights = [(1-gc)/2, (1-gc)/2, gc/2, gc/2]` over `["A","U","G","C"]`.
    let items = ['A', 'U', 'G', 'C'];
    let weights = [(1.0 - gc) / 2.0, (1.0 - gc) / 2.0, gc / 2.0, gc / 2.0];
    let (mut n_pair, mut n_free) = (0usize, 0usize);
    for i in 0..n {
        if seq[i].is_some() {
            continue;
        }
        let j = partner.get(&i).copied();
        let base = rng.choice(&items, &weights);
        seq[i] = Some(base);
        match j {
            Some(j) if j < n && seq[j].is_none() => {
                seq[j] = wc_complement(base);
                n_pair += 1;
            }
            None => n_free += 1,
            Some(_) => {}
        }
    }

    let out: Vec<char> = seq.into_iter().map(|c| c.unwrap_or('A')).collect();
    let bad = case
        .pairs
        .iter()
        .filter(|&&(a, b)| {
            out[a] != NONCANONICAL_SAME_BASE && wc_complement(out[a]) != Some(out[b])
        })
        .count();
    (
        out.clone(),
        RandomSequenceReport {
            n_nt: n,
            n_pairs_drawn: n_pair,
            n_unpaired: n_free,
            n_noncanonical_forced: n_nc,
            n_mismatched_pairs: bad,
            gc_fraction: gc,
            seed,
        },
    )
}

/// Bases from an oxDNA topology, handling both file formats.
///
/// Python: `io/pdb.py::read_sequence`. Returns an empty vector when neither
/// shape parses, so the caller falls through.
///
/// # The `[]`-on-placeholders behaviour is reproduced, and it is a finding
///
/// A `.top` whose sequence line contains N or K placeholders fails the
/// all-bases token test and this returns **nothing** — silently. PORT_LOG
/// records it as Phase 0 finding 2. `rnatwine-core`'s
/// `read_sequence_with_placeholders` is the reader that recovers one base per
/// nucleotide, and [`crate::export::export_pdb`] uses this one only because
/// Python does: changing it here would change which source the preference order
/// selects and therefore which bases are exported.
#[must_use]
pub fn read_sequence(text: &str) -> Vec<char> {
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    if lines.len() < 2 {
        return Vec::new();
    }
    // New format: line 2 holds the sequence, but each strand is followed by
    // key=value annotations — a real example reads
    //     GGGACUCAUCC...GGGUUCC type=RNA circular=false
    // so joining ALL whitespace-separated tokens drags those in and the base-set
    // check then rejects the whole line. Keep only all-base tokens.
    let toks: Vec<&str> = lines[1]
        .split_whitespace()
        .filter(|t| {
            !t.is_empty() && !t.contains('=') && t.chars().all(|c| "ACGUTacgut".contains(c))
        })
        .collect();
    if !toks.is_empty() {
        return toks
            .concat()
            .chars()
            .map(|c| {
                let u = c.to_ascii_uppercase();
                if u == 'T' {
                    'U'
                } else {
                    u
                }
            })
            .collect();
    }
    // Legacy: `strand_id base 3' 5'` per line.
    let mut out = Vec::new();
    for l in &lines[1..] {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.len() >= 2 && f[1].chars().count() == 1 {
            let c = f[1].chars().next().expect("one char").to_ascii_uppercase();
            if "ACGUT".contains(c) {
                out.push(if c == 'T' { 'U' } else { c });
            }
        }
    }
    out
}

/// The `Sequence:` block of a design `.txt`, when it is a complete ACGU string.
///
/// Python inlines this in `export_pdb`. It matters: `nanopore` (2573 nt) and
/// `Triangle` (4251 nt) both carry a complete sequence here and no `.top` at
/// all, so before this source existed they fell through to the random fallback
/// and were exported with arbitrary bases — 1894 of 2573 and 3139 of 4251
/// residues differing from the design.
///
/// Degenerate sequences (N/K placeholders) fail the ACGU test and correctly fall
/// through.
#[must_use]
pub fn sequence_block(txt: &str, n_expected: usize) -> Option<Vec<char>> {
    let lines: Vec<&str> = txt.split('\n').collect();
    let i = lines.iter().position(|l| *l == "Sequence:")?;
    let raw = lines.get(i + 1)?.trim().split_whitespace().next()?;
    if raw.chars().count() == n_expected && raw.chars().all(|c| "ACGU".contains(c)) {
        Some(raw.chars().collect())
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_pcg64_stream_matches_numpy() {
        // Reference values from numpy 2.4.6:
        //   np.random.default_rng(0).bit_generator.random_raw() x 4
        let mut r = Pcg64::new(0);
        assert_eq!(r.next_u64(), 11_749_869_230_777_074_271);
        assert_eq!(r.next_u64(), 4_976_686_463_289_251_617);
        assert_eq!(r.next_u64(), 755_828_109_848_996_024);
        assert_eq!(r.next_u64(), 304_881_062_738_325_533);
        // And the doubles: np.random.default_rng(0).random() x 3
        let mut r = Pcg64::new(0);
        assert!((r.next_f64() - 0.636_961_687_321_454_3).abs() < 1e-17);
        assert!((r.next_f64() - 0.269_786_713_763_870_3).abs() < 1e-17);
        assert!((r.next_f64() - 0.040_973_523_936_194_69).abs() < 1e-17);
    }

    #[test]
    fn choice_matches_numpys_mapping() {
        // np.random.default_rng(0).choice(list("AUGC"), p=[.25]*4) x 12
        let mut r = Pcg64::new(0);
        let items = ['A', 'U', 'G', 'C'];
        let w = [0.25; 4];
        let got: String = (0..12).map(|_| r.choice(&items, &w)).collect();
        assert_eq!(got, "GUAACCGGGCCA");
        // And a non-uniform draw, seed 3, p=[.2,.2,.3,.3]
        let mut r = Pcg64::new(3);
        let w = [0.2, 0.2, 0.3, 0.3];
        let got: String = (0..15).map(|_| r.choice(&items, &w)).collect();
        assert_eq!(got, "AUCGAGGACAUGGGC");
    }

    #[test]
    fn read_sequence_strips_the_annotation_tokens() {
        let top = "3 1\nGGGACU type=RNA circular=false\n";
        assert_eq!(read_sequence(top), vec!['G', 'G', 'G', 'A', 'C', 'U']);
        // Multi-strand: tokens concatenate in file order.
        let top = "6 2\nGGG AAA type=RNA\n";
        assert_eq!(read_sequence(top).len(), 6);
        // T is normalised to U.
        assert_eq!(read_sequence("1 1\nATG\n"), vec!['A', 'U', 'G']);
    }

    #[test]
    fn read_sequence_returns_nothing_for_placeholders_as_python_does() {
        // The Phase 0 finding, reproduced deliberately: N/K fail the base test.
        assert!(read_sequence("6 1\nGGNNKC type=RNA\n").is_empty());
    }

    #[test]
    fn the_legacy_format_is_shadowed_by_the_new_one_an_upstream_defect() {
        // MEASURED against Python on the same text: it returns ['G'], not
        // ['G', 'C', 'A'].
        //
        // The legacy branch is unreachable whenever line 2's base column is
        // itself a valid base token: the new-format filter matches the bare "G"
        // on line 2, `toks` is non-empty, and the function returns that ONE
        // character without ever reaching the per-line loop. Only a topology
        // whose line 2 has no all-base token (e.g. a numeric base encoding)
        // falls through — and then the loop's `f[1] in "ACGUT"` test rejects
        // every line anyway, giving [].
        //
        // So the legacy path returns a wrong-length sequence rather than
        // nothing, which the caller's `len(seq) == len(pos)` gate then rejects,
        // falling through to the next source. Harmless in the preference order
        // and reproduced rather than fixed: "fixing" it would make legacy
        // topologies resolve to a sequence Python never uses, changing the
        // exported bases. Recorded in PORT_LOG.md.
        let top = "3 1\n0 G -1 1\n0 C 0 2\n0 A 1 -1\n";
        assert_eq!(read_sequence(top), vec!['G']);
        // A numeric-base legacy file reaches the loop and is rejected there.
        assert!(read_sequence("3 1\n0 3 -1 1\n0 1 0 2\n").is_empty());
    }

    #[test]
    fn the_sequence_block_is_taken_only_when_complete_and_acgu() {
        let txt = "stuff\nSequence:\nACGUACGU\nmore\n";
        assert_eq!(
            sequence_block(txt, 8).map(String::from_iter).as_deref(),
            Some("ACGUACGU")
        );
        assert!(sequence_block(txt, 7).is_none(), "length must match");
        let degen = "Sequence:\nACGNNKGU\n";
        assert!(
            sequence_block(degen, 8).is_none(),
            "placeholders fall through"
        );
    }
}
