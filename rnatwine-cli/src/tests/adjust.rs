//! `adjust --edit` read as the help says.

use super::{parse_edit, EditStep};

#[test]
fn an_edit_reads_as_a_length_a_bulge_or_a_slide() {
    let length = |delta, unpaired| EditStep::Length { delta, unpaired };
    assert_eq!(parse_edit("407:+2").unwrap(), (407, length(2, false)));
    assert_eq!(parse_edit("120:-1bp").unwrap(), (120, length(-1, false)));
    assert_eq!(parse_edit("407:+1nt").unwrap(), (407, length(1, true)));
    assert_eq!(parse_edit("520:slide+").unwrap(), (520, EditStep::Slide { grow_first: true }));
    assert_eq!(parse_edit(" 30 : slide- ").unwrap(), (30, EditStep::Slide { grow_first: false }));
    for bad in ["520:slide", "520:slide2", "slide+", "x:+1", "4:+a"] {
        assert!(parse_edit(bad).is_err(), "{bad}");
    }
}
