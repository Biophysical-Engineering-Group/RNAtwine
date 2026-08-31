//! Is `serde_json`'s float parse correctly rounded?
//!
//! `cargo run -p rnatwine-core --example parse_probe`

fn main() {
    let s = "2.3614390561749006";
    let via_str: f64 = s.parse().unwrap();
    let via_json: f64 = serde_json::from_str(s).unwrap();
    println!("str::parse   {:#x}  {via_str:.17e}", via_str.to_bits());
    println!("serde_json   {:#x}  {via_json:.17e}", via_json.to_bits());
    println!("Python got   0x4002e43a28ee257d (correctly rounded)");
    println!("agree: {}", via_str.to_bits() == via_json.to_bits());

    // How often does serde_json disagree with str::parse over the dumped values?
    let mut n = 0usize;
    let mut bad = 0usize;
    for name in [
        "origami_base",
        "origami_plus2",
        "3HT",
        "5HTA",
        "6HBC_prog",
        "Nanopore_8H_bKL",
    ] {
        let txt =
            std::fs::read_to_string(format!("rnatwine-core/tests/refs/kl/{name}.json")).unwrap();
        // Scan the raw text for bare decimal literals and compare both parses.
        for tok in txt.split(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e')) {
            if tok.len() < 8 || !tok.contains('.') {
                continue;
            }
            let Ok(a) = tok.parse::<f64>() else { continue };
            let Ok(b) = serde_json::from_str::<f64>(tok) else {
                continue;
            };
            n += 1;
            if a.to_bits() != b.to_bits() {
                bad += 1;
            }
        }
    }
    println!("serde_json vs str::parse differ on {bad} of {n} dumped literals");
}
