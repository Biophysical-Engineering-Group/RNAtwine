use super::*;

/// The whole point of the module: index order out, whatever order in.
#[test]
fn results_come_back_in_index_order() {
    // Cost deliberately decreasing in the index, so a completion-order collect would
    // come back reversed on any real scheduler.
    let got = map_indexed(64, |k| {
        let mut acc = 0u64;
        for j in 0..((64 - k) * 4096) {
            acc = acc.wrapping_add(j as u64);
        }
        (k, acc == u64::MAX)
    });
    let want: Vec<(usize, bool)> = (0..64).map(|k| (k, false)).collect();
    assert_eq!(got, want);
}

#[test]
fn one_item_and_no_items_are_handled() {
    assert!(map_indexed(0, |k: usize| k).is_empty());
    assert_eq!(map_indexed(1, |k| k * 3), vec![0]);
}

/// A sum reduced through `map_indexed` must not move with the worker count — this is
/// the property the byte-identical export rests on.
#[test]
fn the_reduction_is_bit_identical_across_thread_counts() {
    let _g = tests_env_guard();
    let terms: Vec<f64> = (0..4096).map(|k| (k as f64 + 1.0).sqrt().sin() * 1.0e-3).collect();
    let serial = terms.iter().fold(0.0f64, |a, b| a + b);
    for nt in ["1", "2", "4", "18"] {
        std::env::set_var(THREADS_ENV, nt);
        let per = map_indexed(terms.len(), |k| terms[k]);
        let got = per.iter().fold(0.0f64, |a, b| a + b);
        assert_eq!(got.to_bits(), serial.to_bits(), "{nt} thread(s) moved the sum");
    }
    std::env::remove_var(THREADS_ENV);
}

#[test]
fn the_worker_count_honours_the_environment() {
    let _g = tests_env_guard();
    std::env::set_var(THREADS_ENV, "3");
    assert_eq!(threads(100), 3);
    assert_eq!(threads(2), 2, "never more workers than work");
    std::env::set_var(THREADS_ENV, "0");
    assert!(threads(100) >= 1, "a zero is ignored, not obeyed");
    std::env::remove_var(THREADS_ENV);
}
