use super::*;

fn straight(n: usize) -> Tube {
    let pts: Vec<Vec3> = (0..n).map(|i| [i as f32 * 0.5, 0.0, 0.0]).collect();
    Tube { cols: vec![[0.2, 0.4, 0.6]; n], pts, radius: 0.25 }
}

/// Six times the volume enclosed, by the triangles' winding: positive when they face out.
fn signed_volume(m: &Mesh) -> f32 {
    m.idx
        .as_chunks::<3>()
        .0
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| m.pos[i as usize]);
            dot(a, cross(b, c))
        })
        .sum()
}

#[test]
fn a_tube_is_one_closed_surface_facing_out() {
    let mut m = Mesh::default();
    m.tube(&straight(5), 6);
    // Five rings of six, and a centre at each end.
    assert_eq!(m.vertices(), 5 * 6 + 2);
    assert_eq!(m.triangles(), 4 * 6 * 2 + 2 * 6);
    // Closed: every edge is used by exactly two triangles, once each way.
    let mut edges = std::collections::HashMap::new();
    for t in m.idx.as_chunks::<3>().0 {
        for k in 0..3 {
            *edges.entry((t[k], t[(k + 1) % 3])).or_insert(0) += 1;
        }
    }
    for (&(a, b), &n) in &edges {
        assert_eq!((n, edges.get(&(b, a)).copied()), (1, Some(1)), "edge {a}-{b}");
    }
    // Facing out, and enclosing a cylinder's worth: a hexagonal prism 2 long, radius 0.25.
    let hexagon = 1.5 * 3.0_f32.sqrt() * 0.25 * 0.25;
    assert!((signed_volume(&m) / 6.0 - hexagon * 2.0).abs() < 1e-4, "{}", signed_volume(&m) / 6.0);
    // Normals are unit and point away from the axis on the wall.
    for (p, n) in m.pos.iter().zip(&m.nrm).take(5 * 6) {
        assert!((length(*n) - 1.0).abs() < 1e-5);
        assert!(dot(*n, [0.0, p[1], p[2]]) > 0.0);
    }
}

#[test]
fn a_strand_is_three_plies_each_a_core_and_seven_fibres_or_one_smooth_tube() {
    let path: Vec<Vec3> = (0..6).map(|i| [i as f32 * 0.6, 0.0, 0.0]).collect();
    let cols = vec![[0.5, 0.4, 0.2]; 6];
    let full = strand_tubes(&path, &cols, true);
    let light = strand_tubes(&path, &cols, false);
    assert_eq!((full.len(), light.len()), (3 * 8, 3));
    // Every tube runs the length of the strand at the ring spacing.
    let rings = (3.0_f32 / STEP).ceil() as usize + 1;
    assert!(full.iter().chain(&light).all(|t| t.pts.len() == rings && t.cols.len() == rings));
    // A ply's centre stays at its offset from the strand's axis, and winds a full turn in one lay.
    let ply = &light[0];
    for p in &ply.pts {
        assert!(((p[1] * p[1] + p[2] * p[2]).sqrt() - PLY_OFFSET).abs() < 1e-4);
    }
    let angle = |p: &Vec3| p[2].atan2(p[1]);
    let per_ring = (angle(&ply.pts[1]) - angle(&ply.pts[0])).rem_euclid(TAU);
    let turn = TAU * (3.0 / (rings - 1) as f32) / LAY.abs();
    assert!((per_ring.min(TAU - per_ring) - turn).abs() < 1e-3, "{per_ring} against {turn}");
    // A fibre lies on its ply's surface, inside the ply's radius.
    for (f, c) in full[1].pts.iter().zip(&full[0].pts) {
        assert!((length(sub(*f, *c)) - (PLY_R - FIBRE_R)).abs() < 1e-4);
    }
    // The core is darker than the strand; the fibres stay within their tone of it.
    assert!(full[0].cols[0][0] < cols[0][0]);
    for t in full.iter().filter(|t| t.radius == FIBRE_R) {
        assert!((t.cols[0][0] / cols[0][0] - 1.0).abs() <= FIBRE_TONE * 2.0 + 1e-5);
    }
}

#[test]
fn the_file_is_a_glb_whose_parts_add_up() {
    let (mut a, mut b) = (Mesh::default(), Mesh::default());
    a.tube(&straight(4), 6);
    b.tube(&straight(2), 8);
    let path = std::env::temp_dir().join(format!("rnatwine_mesh_{}.glb", std::process::id()));
    write_glb(&path, &[("strands", &a, 0.75), ("base_pairs", &b, 0.5)]).expect("written");
    let bytes = std::fs::read(&path).expect("read back");
    let _ = std::fs::remove_file(&path);
    let word = |at: usize| u32::from_le_bytes(bytes[at..at + 4].try_into().expect("four bytes"));
    // Header: magic, version 2, the file's own length; then the JSON chunk and the binary one.
    assert_eq!(&bytes[..4], b"glTF");
    assert_eq!((word(4), word(8) as usize), (2, bytes.len()));
    let json_len = word(12) as usize;
    assert_eq!((word(16), json_len % 4), (0x4E4F_534A, 0));
    let bin_at = 20 + json_len;
    let bin_len = word(bin_at) as usize;
    assert_eq!((word(bin_at + 4), bin_len % 4), (0x004E_4942, 0));
    assert_eq!(bin_at + 8 + bin_len, bytes.len());

    let doc: serde_json::Value = serde_json::from_slice(&bytes[20..bin_at]).expect("valid JSON");
    assert_eq!(doc["asset"]["version"], "2.0");
    assert_eq!(doc["buffers"][0]["byteLength"].as_u64(), Some(bin_len as u64));
    let names: Vec<&str> = doc["nodes"]
        .as_array()
        .expect("nodes")
        .iter()
        .map(|n| n["name"].as_str().expect("name"))
        .collect();
    assert_eq!(names, ["strands", "base_pairs"]);
    // Every view lies inside the buffer, and each mesh's accessors count its own vertices.
    for v in doc["bufferViews"].as_array().expect("views") {
        let end =
            v["byteOffset"].as_u64().expect("offset") + v["byteLength"].as_u64().expect("length");
        assert!(end <= bin_len as u64);
    }
    for (k, mesh) in [&a, &b].into_iter().enumerate() {
        let prim = &doc["meshes"][k]["primitives"][0];
        for attr in ["POSITION", "NORMAL", "COLOR_0"] {
            let acc =
                &doc["accessors"][prim["attributes"][attr].as_u64().expect("accessor") as usize];
            assert_eq!(acc["count"].as_u64(), Some(mesh.vertices() as u64), "{attr}");
        }
        let idx = &doc["accessors"][prim["indices"].as_u64().expect("indices") as usize];
        assert_eq!(idx["count"].as_u64(), Some(3 * mesh.triangles() as u64));
        let pos =
            &doc["accessors"][prim["attributes"]["POSITION"].as_u64().expect("accessor") as usize];
        assert!(pos["min"].is_array() && pos["max"].is_array(), "positions carry their bounds");
    }
    // The first position in the data is the first vertex.
    let first = f32::from_le_bytes(bytes[bin_at + 8..bin_at + 12].try_into().expect("four bytes"));
    assert_eq!(first, a.pos[0][0]);
}
