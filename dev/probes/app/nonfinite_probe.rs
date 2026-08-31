//! Evidence for `knobs::non_finite`: the validated config reader accepts `nan`
//! and `inf`.
//!
//! Phase 7's standing requirement is that the GUI cannot construct a config the
//! TOML reader would reject, enforced by round-tripping every edit through
//! `Flags::to_toml_table` -> `Flags::from_toml`. That round trip is necessary and
//! it is **not sufficient**: TOML has literals for `nan` and `inf`,
//! `toml::Value::Float` carries either, and `from_toml` type-checks rather than
//! range-checks. A NaN dragged into a `DragValue` would therefore pass the
//! "real validated path" and poison every energy in the run with no error
//! anywhere.
//!
//! `knobs::validate` screens for non-finite values BEFORE serialising, and
//! `a_non_finite_value_is_caught_before_it_reaches_the_reader` pins it. This
//! probe is the measurement that made the guard necessary rather than
//! precautionary.
//!
//! ```text
//! cargo run --release -p rnatwine-app --example nonfinite_probe
//! ```

use rnatwine_core::config::{Config, Flags};

fn main() {
    println!("{:<5}  {:<24}  {:<22}  {}", "value", "rendered TOML", "from_toml (in memory)", "Config::from_toml (text)");
    for (label, bad) in [("nan", f64::NAN), ("inf", f64::INFINITY), ("-inf", f64::NEG_INFINITY)] {
        let mut f = Flags::adopted();
        f.k_stack_scale = bad;

        let table = f.to_toml_table();
        let line = toml::to_string(&table)
            .unwrap_or_default()
            .lines()
            .find(|l| l.starts_with("k_stack_scale"))
            .unwrap_or("<absent>")
            .to_string();

        let in_memory = match Flags::from_toml(&table) {
            Ok(b) => format!("ACCEPTED ({})", b.k_stack_scale),
            Err(e) => format!("refused: {e}"),
        };

        let mut doc = toml::Table::new();
        doc.insert("flags".into(), toml::Value::Table(table));
        let via_text = match toml::to_string(&doc).map(|t| Config::from_toml(&t)) {
            Ok(Ok(c)) => format!("ACCEPTED ({})", c.flags.k_stack_scale),
            Ok(Err(e)) => format!("refused: {e}"),
            Err(e) => format!("could not render: {e}"),
        };

        println!("{label:<5}  {line:<24}  {in_memory:<22}  {via_text}");
    }

    println!(
        "\nBoth paths accept it, which is why knobs::validate screens for non-finite values\n\
         before serialising rather than relying on the round trip alone."
    );

    let mut f = Flags::adopted();
    f.k_stack_scale = f64::NAN;
    match rnatwine_app::knobs::validate(&f) {
        Ok(()) => println!("\nBUT knobs::validate ACCEPTED it — the guard has regressed."),
        Err(e) => println!("\nknobs::validate refuses it: {e}"),
    }
}
