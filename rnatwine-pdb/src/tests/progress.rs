use super::*;

/// An observer that records what it was told and can be asked to stop.
struct Spy {
    stages: Vec<Stage>,
    relief: Vec<ReliefProgress>,
    stop_at_stage: Option<Stage>,
}

impl Spy {
    fn new() -> Self {
        Self { stages: Vec::new(), relief: Vec::new(), stop_at_stage: None }
    }
}

impl Observer for Spy {
    fn on_stage(&mut self, stage: Stage) -> Control {
        self.stages.push(stage);
        if self.stop_at_stage == Some(stage) {
            Control::Stop
        } else {
            Control::Continue
        }
    }

    fn on_relief(&mut self, p: &ReliefProgress) -> Control {
        self.relief.push(*p);
        Control::Continue
    }
}

#[test]
fn the_default_observer_watches_nothing_and_never_stops() {
    // The plain export path installs this, so both defaults must be `Continue`:
    // a `Stop` here would silently cancel every unobserved export.
    let mut n = NoObserver;
    assert_eq!(n.on_stage(Stage::Relief), Control::Continue);
    assert_eq!(
        n.on_relief(&ReliefProgress {
            round: 0,
            n_rounds: 3,
            n_pairs: 0,
            n_iter: 0,
            energy: 0.0,
            grad_inf: 0.0,
            round_end: true,
        }),
        Control::Continue
    );
}

#[test]
fn a_partial_observer_inherits_the_continue_default_for_the_method_it_omits() {
    // The trait's whole point: an observer that only wants relief rounds must not
    // have to write an `on_stage` that happens to return the right thing.
    struct ReliefOnly(usize);
    impl Observer for ReliefOnly {
        fn on_relief(&mut self, _p: &ReliefProgress) -> Control {
            self.0 += 1;
            Control::Continue
        }
    }
    let mut o = ReliefOnly(0);
    assert_eq!(o.on_stage(Stage::Stacks), Control::Continue);
    assert_eq!(o.0, 0, "the stage call must not have reached on_relief");
}

#[test]
fn every_stage_has_its_own_label() {
    let all = [
        Stage::Library,
        Stage::Stacks,
        Stage::Motifs,
        Stage::Refit,
        Stage::Crossover,
        Stage::Closure,
        Stage::Linkage,
        Stage::Relief,
        Stage::Write,
        Stage::Measure,
    ];
    let mut seen: Vec<&str> = all.iter().map(|s| s.label()).collect();
    seen.sort_unstable();
    let n = seen.len();
    seen.dedup();
    assert_eq!(seen.len(), n, "two stages share a label, so a progress line is ambiguous");
}

#[test]
fn a_relief_line_names_the_round_out_of_the_total_and_marks_the_end_of_one() {
    let mid = ReliefProgress {
        round: 1,
        n_rounds: 3,
        n_pairs: 4096,
        n_iter: 200,
        energy: 1.5e3,
        grad_inf: 2.25e-2,
        round_end: false,
    };
    let l = mid.line();
    // Rounds are reported from one, not zero: the user is watching a count, not an index.
    assert!(l.contains("round 2/3"), "{l}");
    assert!(l.contains("200 iteration(s)"), "{l}");
    assert!(l.contains("4096 pair(s)"), "{l}");
    assert!(!l.contains("round done"), "{l}");
    assert!(ReliefProgress { round_end: true, ..mid }.line().contains("round done"));
}

#[test]
fn the_spy_records_the_stage_it_was_asked_to_stop_at_and_reports_stop_once() {
    let mut s = Spy::new();
    s.stop_at_stage = Some(Stage::Closure);
    assert_eq!(s.on_stage(Stage::Stacks), Control::Continue);
    assert_eq!(s.on_stage(Stage::Closure), Control::Stop);
    assert_eq!(s.stages, vec![Stage::Stacks, Stage::Closure]);
    assert!(s.relief.is_empty());
}
