//! Pictures of the Edit step without a GPU: a nucleotide selected, or a loop's handle clicked,
//! with an editing session started, so the panel shows what can change there.
//!
//! edit_shots <library folder> <design name> <out folder> <nt | handle:KEY>...

use std::path::Path;

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(
        a.len() >= 5,
        "edit_shots <library folder> <design name> <out folder> <nt | handle:KEY>..."
    );
    // The app saves the last folder and design as it opens them: keep that beside the pictures.
    std::env::set_var("XDG_CONFIG_HOME", &a[3]);
    let mut nts = Vec::new();
    let mut handles = Vec::new();
    for p in &a[4..] {
        match p.strip_prefix("handle:") {
            Some(k) => handles.push(k.to_string()),
            None => nts.push(p.parse()?),
        }
    }
    let (out, lib) = (Path::new(&a[3]), Path::new(&a[1]));
    rnatwine_app::app::shots::edit(lib, &a[2], out, [1500.0, 950.0], 2.0, &nts, &handles)
}
