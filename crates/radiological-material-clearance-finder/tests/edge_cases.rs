//! Boundaries, contradictions and orderings that once gave a wrong verdict.
//!
//! Each test here pins one case where the index, or the classification built on
//! it, used to come out differently from what the regulation says or from what
//! a sibling function reported for the same material.

use std::collections::BTreeMap;

use radiological_material_clearance_finder::limits::parse_limit_sets_json;
use radiological_material_clearance_finder::{
    clearable_routes, clearance_index, clearance_indices, clearance_series, get_limit_set,
    index_series, nrc_waste_class, time_to_clear, uk_waste_category, ActivityUnit,
    ClearanceOptions, ClearanceResult, DecayData, Error, LimitSet, LimitSetData, Material,
    NrcWasteClass, UkCategory,
};

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * a.abs().max(b.abs())
}

fn limits(pairs: &[(&str, f64)]) -> BTreeMap<String, f64> {
    pairs.iter().map(|&(k, v)| (k.to_string(), v)).collect()
}

fn daughters(pairs: &[(&str, &[&str])]) -> BTreeMap<String, Vec<String>> {
    pairs
        .iter()
        .map(|&(p, ds)| (p.to_string(), ds.iter().map(|d| d.to_string()).collect()))
        .collect()
}

fn assay(pairs: &[(&str, f64)]) -> Material {
    Material::from_specific_activities(pairs.iter().copied()).unwrap()
}

fn assess(material: &Material, set: &LimitSet) -> ClearanceResult {
    clearance_index(material, set, ClearanceOptions::default()).unwrap()
}

fn toy(name: &str, pairs: &[(&str, f64)]) -> LimitSetData {
    LimitSetData::new(name, "toy", "Bq/g", limits(pairs))
}

fn excluded(result: &ClearanceResult) -> Vec<&str> {
    result.excluded.iter().map(|(n, _)| n.as_str()).collect()
}

fn invalid(result: Result<LimitSet, Error>) -> String {
    match result {
        Err(Error::Invalid(message)) => message,
        other => panic!("expected Invalid, got {other:?}"),
    }
}

// ----------------------------------------------------------------------
// thresholds
// ----------------------------------------------------------------------

#[test]
fn a_gross_limit_is_met_exactly_at_the_limit_as_the_classification_says() {
    let llw = get_limit_set("UK_LLW").unwrap();
    let vllw = get_limit_set("UK_VLLW").unwrap();
    // "Not exceeding 4 GBq/te alpha": 4000 Bq/g of a pure alpha emitter is LLW.
    for (nuclide, at_limit, set, inside, outside) in [
        ("Am241", 4000.0, &llw, UkCategory::Llw, UkCategory::Ilw),
        ("Co60", 12000.0, &llw, UkCategory::Llw, UkCategory::Ilw),
        ("Cs137", 4.0, &vllw, UkCategory::Vllw, UkCategory::Llw),
    ] {
        let on = assay(&[(nuclide, at_limit)]);
        let result = assess(&on, set);
        assert_eq!(result.index, 1.0, "{nuclide}");
        assert!(result.clearable(), "{nuclide} exactly at the limit");
        assert_eq!(uk_waste_category(&on).unwrap().category, inside);

        let over = assay(&[(nuclide, at_limit * 1.001)]);
        assert!(!assess(&over, set).clearable(), "{nuclide} above the limit");
        assert_eq!(uk_waste_category(&over).unwrap().category, outside);
    }
}

#[test]
fn a_sum_of_fractions_exactly_at_the_threshold_still_fails() {
    let set = LimitSet::new(toy("TOY_EXACT", &[("Co60", 1.0)])).unwrap();
    let result = assess(&assay(&[("Co60", 1.0)]), &set);
    assert_eq!(result.index, 1.0);
    assert!(!result.clearable());
}

#[test]
fn nrc_boundaries_follow_the_wording_for_one_nuclide_and_for_a_mixture() {
    // At 1 g/cm3, 37000 Bq/g is exactly 1 Ci/m3.
    let ci_per_m3 = |pairs: &[(&str, f64)]| {
        let scaled: Vec<(&str, f64)> = pairs.iter().map(|&(n, v)| (n, v * 3.7e4)).collect();
        assay(&scaled).with_density(1.0).unwrap()
    };
    let class = |pairs: &[(&str, f64)]| nrc_waste_class(&ci_per_m3(pairs), false).unwrap();

    // 61.55(a)(4)(i): a concentration that "does not exceed" the Column 1
    // value is Class A. Cs-137 is listed at 1 Ci/m3.
    assert_eq!(class(&[("Cs137", 1.0)]), NrcWasteClass::A);
    assert_eq!(class(&[("Cs137", 1.001)]), NrcWasteClass::B);
    // 61.55(a)(7): for a mixture the sum of fractions "must be less than 1.0".
    // Half the Cs-137 value and half the Sr-90 value sum to exactly one.
    assert_eq!(class(&[("Cs137", 0.5), ("Sr90", 0.02)]), NrcWasteClass::B);
    assert_eq!(class(&[("Cs137", 0.5), ("Sr90", 0.0199)]), NrcWasteClass::A);
    // 61.55(a)(3)(i): a tenth of the Table 1 value is still Class A. C-14 is
    // listed at 8 Ci/m3.
    assert_eq!(class(&[("C14", 0.8)]), NrcWasteClass::A);
    assert_eq!(class(&[("C14", 0.801)]), NrcWasteClass::C);
    assert_eq!(class(&[("C14", 8.0)]), NrcWasteClass::C);
    assert_eq!(class(&[("C14", 8.01)]), NrcWasteClass::Gtcc);
}

// ----------------------------------------------------------------------
// what a limit set may hold
// ----------------------------------------------------------------------

#[test]
fn a_set_with_no_limits_of_any_kind_is_refused() {
    let message = invalid(LimitSet::new(toy("SITE", &[])));
    assert!(message.contains("no limits of any kind"), "{message}");

    let mut only_unlimited = toy("SITE", &[]);
    only_unlimited.unlimited = vec!["Co60".into()];
    assert!(LimitSet::new(only_unlimited).is_err());

    // A catch-all on its own does limit every nuclide.
    let mut catch_all = toy("SITE", &[]);
    catch_all.default_limit = Some(0.01);
    let set = LimitSet::new(catch_all).unwrap();
    assert!(close(
        assess(&assay(&[("Co60", 1.0)]), &set).index,
        100.0,
        1e-12
    ));
}

#[test]
fn a_nuclide_cannot_be_both_limited_and_unlimited() {
    let mut data = toy("BOTH", &[("Co60", 1.0)]);
    data.unlimited = vec!["Co-60".into()];
    let message = invalid(LimitSet::new(data));
    assert!(
        message.contains("Co60 is in both limits and unlimited"),
        "{message}"
    );
}

#[test]
fn size_and_coverage_see_gross_and_per_gram_limits() {
    let llw = get_limit_set("UK_LLW").unwrap();
    assert_eq!(llw.len(), 2);
    assert!(!llw.is_empty());
    assert!(llw.covers("Co60") && llw.covers("Am241"));

    let vllw = get_limit_set("UK_VLLW").unwrap();
    assert!(vllw.covered_nuclides().contains("H3"));
    assert!(vllw.covers("Cs137"));

    // The transuranics are limited per gram only, and the activated metal rows
    // add nuclides the plain table does not list.
    let long = get_limit_set("NRC_long").unwrap();
    assert!(long.covers("Pu239") && long.covers("Ni59"));
    assert!(!long.covers("Co60"));
    assert_eq!(
        long.len(),
        long.limits().len() + long.limits_per_gram().len()
    );

    // A catch-all covers everything, named or not.
    assert!(get_limit_set("UK_EPR16_out_of_scope")
        .unwrap()
        .covers("Og294"));
    assert!(!get_limit_set("IAEA_GSR3_clearance")
        .unwrap()
        .covers("Og294"));
}

#[test]
fn limit_set_files_reject_what_they_cannot_read() {
    let one = r#"{"name": "A", "label": "a", "units": "Bq/g", "limits": {"Co60": 1.0}}"#;
    let parsed =
        parse_limit_sets_json(&format!(r#"{{"_generated_by": "hand", "sets": [{one}]}}"#)).unwrap();
    assert_eq!(parsed.len(), 1);

    for (text, expected) in [
        // A misspelt "sets" used to load as no sets at all.
        (format!(r#"{{"set": [{one}]}}"#), "unknown key 'set'"),
        (format!(r#"{{"sets": [{one}], "junk": 1}}"#), "unknown key 'junk'"),
        (r#"{"_note": "nothing here"}"#.to_string(), "no 'sets' key"),
        (r#"{"sets": []}"#.to_string(), "'sets' is empty"),
        // Inside a set every unknown key is an error, underscore or not.
        (
            r#"{"sets": [{"name": "A", "label": "a", "units": "Bq/g", "limits": {"Co60": 1.0}, "_note": 1}]}"#
                .to_string(),
            "unknown field",
        ),
        ("[]".to_string(), "not valid"),
    ] {
        match parse_limit_sets_json(&text) {
            Err(Error::Invalid(message)) => assert!(message.contains(expected), "{message}"),
            other => panic!("{text}: expected Invalid, got {other:?}"),
        }
    }
}

// ----------------------------------------------------------------------
// parents and daughters
// ----------------------------------------------------------------------

#[test]
fn the_whole_chain_limit_needs_the_long_lived_chain_to_be_there() {
    let set = get_limit_set("UK_EPR16_out_of_scope").unwrap();
    let alone = assess(&assay(&[("U238", 0.5)]), &set);
    assert_eq!(alone.limit_used("U238"), Some(1.0));
    assert!(close(alone.index, 0.5, 1e-12));

    // A trace of U-234 used to switch U-238 to the whole chain value, a
    // hundred times stricter, and take the index from 0.5 to 50.
    let trace = assess(&assay(&[("U238", 0.5), ("U234", 1e-9)]), &set);
    assert_eq!(trace.limit_used("U238"), Some(1.0));
    assert!(close(trace.index, 0.5, 1e-6));
    assert!(trace.excluded.is_empty());

    // Chemically separated uranium carries its U-234 but none of the chain
    // below it. Both are assessed on their own rows.
    let separated = assess(&assay(&[("U238", 0.5), ("U234", 0.5)]), &set);
    assert_eq!(separated.limit_used("U238"), Some(1.0));
    assert!(separated.limit_used("U234").is_some());
    assert!(separated.excluded.is_empty());
    assert!(separated.uncovered.is_empty());

    // With U-234, Th-230, Ra-226 and Pb-210 all there, the chain is in
    // equilibrium and the whole chain value applies. The short lived members
    // need not be listed for that.
    let chain = [
        ("U238", 0.5),
        ("U234", 0.5),
        ("Th230", 0.5),
        ("Ra226", 0.5),
        ("Pb210", 0.5),
        ("Po210", 0.5),
    ];
    let ore = assess(&assay(&chain), &set);
    assert_eq!(ore.limit_used("U238"), Some(0.01));
    assert!(close(ore.index, 50.0, 1e-12));
    assert_eq!(ore.excluded.len(), 5);

    // Short of equilibrium, every member is charged against its own row, so
    // nothing is lost by not taking the whole chain value.
    let young: Vec<(&str, f64)> = chain
        .iter()
        .map(|&(n, v)| (n, if n == "U238" { v } else { v * 0.05 }))
        .collect();
    let partial = assess(&assay(&young), &set);
    assert_eq!(partial.limit_used("U238"), Some(1.0));
    // Pb-210's own row still accounts for its Po-210; U-238's accounts for
    // none of them.
    assert!(partial
        .excluded
        .iter()
        .all(|(_, why)| !why.contains("U238")));
    assert!(partial.uncovered.is_empty());
    assert!(partial.index > 0.5 + 0.025 / 0.01);
}

#[test]
fn the_whole_chain_limit_is_kept_where_a_member_would_otherwise_go_unassessed() {
    let build = |with_u234_row: bool| {
        let mut rows = vec![("U238", 1.0), ("U238_sec", 0.01)];
        if with_u234_row {
            rows.push(("U234", 1.0));
        }
        let mut data = toy("TOY_CHAIN", &rows);
        data.secular_equilibrium = daughters(&[("U238", &["Th234"])]);
        data.secular_equilibrium_sec = daughters(&[("U238", &["Th234", "U234", "Ra226"])]);
        LimitSet::new(data).unwrap()
    };
    let material = assay(&[("U238", 1.0), ("U234", 0.01)]);

    // U-234 has its own row, so the "+" value applies and it is charged there.
    let own_row = assess(&material, &build(true));
    assert_eq!(own_row.limit_used("U238"), Some(1.0));
    assert!(close(own_row.index, 1.01, 1e-12));

    // With no row and no catch-all, falling back to the "+" value would drop
    // the U-234 from the index altogether. The stricter value stays.
    let no_row = assess(&material, &build(false));
    assert_eq!(no_row.limit_used("U238"), Some(0.01));
    assert_eq!(excluded(&no_row), ["U234"]);
    assert!(no_row.uncovered.is_empty());
}

#[test]
fn an_unlimited_parent_accounts_for_nothing_even_under_a_catch_all() {
    let build = |default_limit: Option<f64>| {
        let mut data = toy("TOY_UNLIMITED", &[("Y90", 1.0)]);
        data.unlimited = vec!["Sr90".into()];
        data.secular_equilibrium = daughters(&[("Sr90", &["Y90"])]);
        data.default_limit = default_limit;
        LimitSet::new(data).unwrap()
    };
    let material = assay(&[("Sr90", 1e6), ("Y90", 1e6)]);
    for default_limit in [None, Some(0.01)] {
        // With the catch-all the Y-90 used to be excluded and the index zero.
        let result = assess(&material, &build(default_limit));
        assert!(close(result.index, 1e6, 1e-12), "{default_limit:?}");
        assert!(result.excluded.is_empty());
        assert_eq!(result.unlimited, ["Sr90"]);
    }
}

#[test]
fn an_excluded_nuclide_cannot_exclude_others_whatever_its_name() {
    // Sr-90 covers the middle nuclide, which covers Y-90, but Sr-90's own row
    // does not list Y-90. The middle nuclide sorts before Sr-90 in one set and
    // after it in the other, which used to decide whether Y-90 was dropped.
    for middle in ["Rb86", "Zr95"] {
        let mut data = toy("TOY_NESTED", &[("Sr90", 1.0), (middle, 1.0), ("Y90", 1.0)]);
        data.secular_equilibrium = daughters(&[("Sr90", &[middle]), (middle, &["Y90"])]);
        let set = LimitSet::new(data).unwrap();
        let result = assess(
            &assay(&[("Sr90", 10.0), (middle, 10.0), ("Y90", 10.0)]),
            &set,
        );
        assert!(
            close(result.index, 20.0, 1e-12),
            "{middle}: {}",
            result.index
        );
        assert_eq!(excluded(&result), [middle]);
    }
}

#[test]
fn a_ring_of_parents_loses_one_member_not_all_of_them() {
    let mut pair = toy("TOY_PAIR", &[("Sr90", 1.0), ("Y90", 1.0)]);
    pair.secular_equilibrium = daughters(&[("Sr90", &["Y90"]), ("Y90", &["Sr90"])]);
    let result = assess(
        &assay(&[("Sr90", 10.0), ("Y90", 10.0)]),
        &LimitSet::new(pair).unwrap(),
    );
    assert!(close(result.index, 10.0, 1e-12));
    assert_eq!(excluded(&result), ["Y90"]);

    // Rb-86 and Zr-95 account for each other, and Sr-90 accounts for Rb-86.
    // Rb-86 is out of the sum on Sr-90's account, so it cannot take Zr-95 out
    // with it.
    let mut ring = toy("TOY_RING", &[("Sr90", 1.0), ("Rb86", 1.0), ("Zr95", 1.0)]);
    ring.secular_equilibrium = daughters(&[
        ("Sr90", &["Rb86"]),
        ("Rb86", &["Zr95"]),
        ("Zr95", &["Rb86"]),
    ]);
    let result = assess(
        &assay(&[("Sr90", 10.0), ("Rb86", 10.0), ("Zr95", 10.0)]),
        &LimitSet::new(ring).unwrap(),
    );
    assert!(close(result.index, 20.0, 1e-12));
    assert_eq!(excluded(&result), ["Rb86"]);
}

#[test]
fn a_daughter_one_parent_covers_in_full_is_not_also_credited() {
    let mut data = toy("TOY_TWO", &[("Sr90", 1.0), ("Zr95", 1.0), ("Y90", 1.0)]);
    data.secular_equilibrium = daughters(&[("Sr90", &["Y90"]), ("Zr95", &["Y90"])]);
    let set = LimitSet::new(data).unwrap();
    let result = assess(
        &assay(&[("Sr90", 10.0), ("Zr95", 1.0), ("Y90", 10.0)]),
        &set,
    );
    assert_eq!(excluded(&result), ["Y90"]);
    assert!(result.credited.is_empty());
    assert_eq!(result.assessed_activity("Y90"), 0.0);
    assert!(close(result.index, 11.0, 1e-12));

    // Neither parent covers it all: the larger support is credited.
    let result = assess(&assay(&[("Sr90", 4.0), ("Zr95", 1.0), ("Y90", 10.0)]), &set);
    assert!(result.excluded.is_empty());
    assert_eq!(result.credited, [("Y90".to_string(), 4.0)]);
    assert_eq!(result.assessed_activity("Y90"), 6.0);
}

// ----------------------------------------------------------------------
// decay data
// ----------------------------------------------------------------------

#[test]
fn an_isomer_the_data_does_not_hold_is_unknown_not_stable() {
    let data = DecayData::shared_default();
    for name in ["Co60_m3", "Ag108_m2", "Fe56_m1"] {
        assert!(
            matches!(data.half_life(name), Err(Error::UnknownNuclide { .. })),
            "{name}"
        );
        assert!(!data.knows(name).unwrap(), "{name}");
    }
    assert!(data.half_life("Ag108_m1").unwrap().is_some());
    // The one isomer that is stable in practice, and the regulations list it.
    assert_eq!(data.half_life("Ta180_m1").unwrap(), None);
    assert!(data.knows("Ta180_m1").unwrap());

    // It used to contribute a specific activity of zero.
    let mislabelled = Material::from_atom_counts([("Fe56", 1e22), ("Co60_m3", 1e20)]).unwrap();
    assert!(matches!(
        mislabelled.specific_activity(),
        Err(Error::UnknownNuclide { .. })
    ));

    // Saying it is stable remains possible, explicitly.
    let declared = data.with_overrides([("Co60_m3", None)]).unwrap();
    assert_eq!(declared.half_life("Co60_m3").unwrap(), None);
    let chain = DecayData::from_chain_xml_str(
        r#"<depletion_chain><nuclide name="Co60_m3"/><nuclide name="Co60" half_life="1.0"/></depletion_chain>"#,
        "chain",
    )
    .unwrap();
    assert_eq!(chain.half_life("Co60_m3").unwrap(), None);
    assert!(chain.half_life("Co60_m2").is_err());
}

// ----------------------------------------------------------------------
// the material
// ----------------------------------------------------------------------

#[test]
fn a_density_that_contradicts_the_inventory_is_refused_for_volumetric_units_too() {
    // 1000 g in 1 cm3 is not 7.87 g/cm3. `mass` said so, but the volumetric
    // activity went ahead with the declared density.
    let material = Material::from_masses([("Fe56", 1000.0), ("Co60", 1e-9)])
        .unwrap()
        .with_density(7.87)
        .unwrap()
        .with_volume(1.0)
        .unwrap();
    for result in [
        material.mass_density(),
        material.mass(),
        material.activity(ActivityUnit::BqPerCm3),
        material.activity(ActivityUnit::CiPerM3),
    ] {
        match result {
            Err(Error::Invalid(message)) => assert!(message.contains("over-determined")),
            other => panic!("expected Invalid, got {other:?}"),
        }
    }
    assert!(clearance_index(
        &material,
        &get_limit_set("Fetter").unwrap(),
        ClearanceOptions::default()
    )
    .is_err());
    // Bq/g does not involve the density, so it is unaffected.
    assert!(material.activity(ActivityUnit::BqPerG).unwrap() > 0.0);

    let consistent = Material::from_masses([("Fe56", 787.0), ("Co60", 1e-9)])
        .unwrap()
        .with_density(7.87)
        .unwrap()
        .with_volume(100.0)
        .unwrap();
    assert!(close(consistent.mass_density().unwrap(), 7.87, 1e-12));
    assert!(close(consistent.mass().unwrap(), 787.0, 1e-9));
}

#[test]
fn an_unknown_mass_names_what_is_actually_missing() {
    let fractions = || Material::from_mass_fractions([("Fe56", 0.99), ("Co60", 0.01)]).unwrap();
    let message = |material: Material| match material.mass() {
        Err(Error::InsufficientData(message)) => message,
        other => panic!("expected InsufficientData, got {other:?}"),
    };
    // It has a volume. Telling it to "give it a volume" was no help.
    assert!(message(fractions().with_volume(1.0).unwrap()).contains("give it a density"));
    assert!(message(fractions().with_density(7.87).unwrap()).contains("give it a volume"));
    assert!(message(fractions()).contains("a density and a volume"));
    let densities = Material::from_atom_densities([("Fe56", 0.0849)]).unwrap();
    assert!(message(densities).contains("give it a volume"));
}

#[test]
fn an_empty_assay_is_not_a_clean_material() {
    let nothing = Material::from_specific_activities(Vec::<(&str, f64)>::new()).unwrap();
    let set = get_limit_set("UK_EPR16_out_of_scope").unwrap();
    assert!(matches!(
        clearance_index(&nothing, &set, ClearanceOptions::default()),
        Err(Error::InsufficientData(_))
    ));
    // Nor is it a material no set applies to, which an empty list would say.
    assert!(matches!(
        clearance_indices(&nothing, None, ClearanceOptions::default()),
        Err(Error::InsufficientData(_))
    ));
    assert!(matches!(
        clearable_routes(&nothing, None, ClearanceOptions::default()),
        Err(Error::InsufficientData(_))
    ));
    // A measured zero is a statement about the material, and does clear.
    assert!(assess(&assay(&[("Co60", 0.0)]), &set).clearable());
}

#[test]
fn amounts_that_sum_to_infinity_are_refused() {
    match Material::from_specific_activities([("Co60", 1e308), ("Co-60", 1e308)]) {
        Err(Error::Invalid(message)) => assert!(message.contains("sum to infinity"), "{message}"),
        other => panic!("expected Invalid, got {other:?}"),
    }
}

// ----------------------------------------------------------------------
// the scope rule
// ----------------------------------------------------------------------

fn scope_set() -> LimitSet {
    let mut data = toy("TOY_SCOPE", &[("N16", 1.0), ("Co60", 1.0)]);
    data.min_half_life_scope = Some(100.0);
    LimitSet::new(data).unwrap()
}

#[test]
fn a_nuclide_with_no_decay_data_keeps_the_material_in_scope() {
    let set = scope_set();
    // Og-296 parses but is in no table, so it cannot be called short lived.
    // Whether this raised used to depend on a long lived nuclide sorting first.
    for others in [&[("N16", 1e6)][..], &[("Co60", 1.0)][..], &[][..]] {
        let mut pairs = vec![("Og296", 1.0)];
        pairs.extend_from_slice(others);
        let result = assess(&assay(&pairs), &set);
        assert!(!result.out_of_scope, "{pairs:?}");
        assert_eq!(result.uncovered, [("Og296".to_string(), 1.0)]);
    }
}

#[test]
fn cooling_honours_the_scope_rule_and_the_gross_boundary() {
    let set = scope_set();
    let hot = assay(&[("N16", 1e6), ("Co60", 50.0)]);
    let short_lived_only = assay(&[("N16", 1e5)]);
    // Once only N-16 is left the material is outside the regulation, though
    // its index is still 1e5. `time_to_clear` used to answer "never".
    let series = [(0.0, &hot), (100.0, &short_lived_only)];
    let results = clearance_series(series, &set, ClearanceOptions::default()).unwrap();
    assert!(!results[0].1.clearable() && results[1].1.clearable());
    assert!(results[1].1.out_of_scope && results[1].1.index > 1.0);
    assert_eq!(
        time_to_clear(series, &set, ClearanceOptions::default(), false).unwrap(),
        Some(100.0)
    );
    assert_eq!(
        index_series(series, &set, ClearanceOptions::default()).unwrap()[1],
        (100.0, 1e5)
    );

    // A later sample back in scope and over the limit is ingrowth.
    let series = [(0.0, &hot), (100.0, &short_lived_only), (200.0, &hot)];
    assert!(matches!(
        time_to_clear(series, &set, ClearanceOptions::default(), false),
        Err(Error::Ingrowth(_))
    ));
    assert_eq!(
        time_to_clear(series, &set, ClearanceOptions::default(), true).unwrap(),
        Some(100.0)
    );

    // Already out of scope at the first sample.
    let series = [(5.0, &short_lived_only), (100.0, &short_lived_only)];
    assert_eq!(
        time_to_clear(series, &set, ClearanceOptions::default(), false).unwrap(),
        Some(5.0)
    );

    // A gross limit is met at the limit itself, so a sample sitting exactly on
    // it is the crossing.
    let llw = get_limit_set("UK_LLW").unwrap();
    let (above, on) = (assay(&[("Am241", 8000.0)]), assay(&[("Am241", 4000.0)]));
    assert_eq!(
        time_to_clear(
            [(0.0, &above), (100.0, &on)],
            &llw,
            ClearanceOptions::default(),
            false
        )
        .unwrap(),
        Some(100.0)
    );
}

// ----------------------------------------------------------------------
// units other than Bq/g
// ----------------------------------------------------------------------

#[test]
fn per_gram_limits_convert_with_the_density_and_cancel_it() {
    // 10 CFR 61.55 Table 1 gives the alpha emitting transuranics as 100 nCi/g,
    // which is 3700 Bq/g whatever the density.
    let set = get_limit_set("NRC_long").unwrap();
    let plutonium = assay(&[("Pu239", 3700.0)]);
    assert!(matches!(
        clearance_index(&plutonium, &set, ClearanceOptions::default()),
        Err(Error::InsufficientData(_))
    ));
    for density in [1.0, 2.3, 7.87] {
        let material = plutonium.clone().with_density(density).unwrap();
        let result = assess(&material, &set);
        assert!(close(result.index, 1.0, 1e-12), "{density}");
        // 100 nCi/g is 0.1 Ci/m3 for each g/cm3.
        assert!(close(
            result.limit_used("Pu239").unwrap(),
            0.1 * density,
            1e-12
        ));
    }
    // Pu-241 and Cm-242 have their own, higher values.
    let material = assay(&[
        ("Pu241", 3500.0 * 37.0 / 2.0),
        ("Cm242", 20000.0 * 37.0 / 4.0),
    ])
    .with_density(2.0)
    .unwrap();
    let result = assess(&material, &set);
    assert!(close(result.index, 0.75, 1e-12));
    assert!(result.uncovered.is_empty());
}

#[test]
fn nrc_long_mixes_volumetric_and_per_gram_rows() {
    let set = get_limit_set("NRC_long").unwrap();
    // 4 Ci/m3 of C-14 against 8, and 50 nCi/g of Am-241 against 100.
    let density = 2.0;
    let c14 = 4.0 * 3.7e10 / (density * 1e6);
    let material = assay(&[("C14", c14), ("Am241", 50.0 * 37.0), ("Co60", 1e3)])
        .with_density(density)
        .unwrap();
    let result = assess(&material, &set);
    assert!(close(result.index, 1.0, 1e-12));
    assert_eq!(result.limit_used("C14"), Some(8.0));
    // Co-60 is not a Table 1 nuclide.
    assert_eq!(result.uncovered.len(), 1);
    assert_eq!(result.uncovered[0].0, "Co60");

    // The activated metal row replaces the plain one.
    let metal = clearance_index(
        &material,
        &set,
        ClearanceOptions {
            metal: true,
            ..ClearanceOptions::default()
        },
    )
    .unwrap();
    assert_eq!(metal.limit_used("C14"), Some(80.0));
    assert!(close(metal.index, 0.55, 1e-12));
}

#[test]
fn a_total_activity_set_needs_the_mass_and_uses_it() {
    let set = LimitSet::new(LimitSetData::new(
        "TOY_TOTAL",
        "toy",
        "Bq",
        limits(&[("Co60", 1e5)]),
    ))
    .unwrap();
    let per_gram = assay(&[("Co60", 10.0)]);
    assert!(matches!(
        clearance_index(&per_gram, &set, ClearanceOptions::default()),
        Err(Error::InsufficientData(_))
    ));
    // 2 g/cm3 times 500 cm3 is 1 kg, so 10 Bq/g is 1e4 Bq.
    let kilogram = per_gram
        .with_density(2.0)
        .unwrap()
        .with_volume(500.0)
        .unwrap();
    let result = assess(&kilogram, &set);
    assert_eq!(result.units, ActivityUnit::Bq);
    assert!(close(result.index, 0.1, 1e-12));

    // The shipped exemption table is one of these.
    let shipped = get_limit_set("StrlSchV_exemption_activity").unwrap();
    assert_eq!(shipped.units(), ActivityUnit::Bq);
    let limit = shipped.limits()["Co60"];
    let result = assess(&kilogram, &shipped);
    assert!(close(result.index, 1e4 / limit, 1e-12));
}

#[test]
fn a_zero_amount_entry_does_not_change_the_scope_test() {
    let set = get_limit_set("UK_EPR16_out_of_scope").unwrap();
    // N-16 has a 7 second half-life, so nothing present outlives 100 seconds.
    let short = Material::from_atom_counts([("Fe56", 1e22), ("N16", 1e3)]).unwrap();
    assert!(assess(&short, &set).out_of_scope);
    // Listing a long lived nuclide at zero says it is absent, and used to pull
    // the material back into scope.
    let listed = Material::from_atom_counts([("Fe56", 1e22), ("N16", 1e3), ("Co60", 0.0)]).unwrap();
    assert!(assess(&listed, &set).out_of_scope);
    // A short lived nuclide at zero is not a radionuclide the material
    // contains, so the rule has nothing to be true of.
    let none = Material::from_atom_counts([("Fe56", 1e22), ("N16", 0.0)]).unwrap();
    assert!(!assess(&none, &set).out_of_scope);
    // One that is present still decides it.
    let long = Material::from_atom_counts([("Fe56", 1e22), ("N16", 1e3), ("Co60", 1.0)]).unwrap();
    assert!(!assess(&long, &set).out_of_scope);
    // The same for an assay, where the amounts are activities.
    assert!(assess(&assay(&[("N16", 5.0), ("Co60", 0.0)]), &set).out_of_scope);
    assert!(!assess(&assay(&[("N16", 0.0)]), &set).out_of_scope);
}

#[test]
fn a_zero_amount_entry_does_not_change_whether_an_inventory_looks_truncated() {
    let truncated = Material::from_atom_counts([("Co60", 1e9), ("Cs137", 1e9)]).unwrap();
    assert!(truncated.looks_truncated());
    // A stable nuclide listed at zero adds no mass.
    let padded =
        Material::from_atom_counts([("Co60", 1e9), ("Cs137", 1e9), ("Fe56", 0.0)]).unwrap();
    assert!(padded.looks_truncated());
    // And a radioactive one at zero does not turn a pure source into a mixture.
    let source = Material::from_atom_counts([("Co60", 1e9), ("Cs137", 0.0)]).unwrap();
    assert!(!source.looks_truncated());
    let complete = Material::from_atom_counts([("Fe56", 1e22), ("Co60", 1e9)]).unwrap();
    assert!(!complete.looks_truncated());
}

#[test]
fn nothing_to_assess_is_an_error_for_many_sets_as_it_is_for_one() {
    let options = ClearanceOptions::default();
    let empty = Material::from_specific_activities(Vec::<(&str, f64)>::new()).unwrap();
    let massless = Material::from_atom_counts([("Fe56", 0.0)]).unwrap();
    for material in [&empty, &massless] {
        let set = get_limit_set("IAEA_GSR3_clearance").unwrap();
        assert!(matches!(
            clearance_index(material, &set, options),
            Err(Error::InsufficientData(_))
        ));
        assert!(matches!(
            clearance_indices(material, None, options),
            Err(Error::InsufficientData(_))
        ));
        assert!(matches!(
            clearable_routes(material, None, options),
            Err(Error::InsufficientData(_))
        ));
    }
    // A set whose units the material cannot supply is still only skipped.
    let no_density = assay(&[("Co60", 0.001)]);
    let results = clearance_indices(
        &no_density,
        Some(&["IAEA_GSR3_clearance", "NRC_long"]),
        options,
    )
    .unwrap();
    assert_eq!(results.len(), 1);
    assert_eq!(results[0].limit_set, "IAEA_GSR3_clearance");
    assert_eq!(
        clearable_routes(
            &no_density,
            Some(&["IAEA_GSR3_clearance", "NRC_long"]),
            options
        )
        .unwrap(),
        ["IAEA_GSR3_clearance"]
    );
}

#[test]
fn an_inactive_material_is_said_to_have_no_activity() {
    let inactive = Material::from_atom_counts([("Fe56", 1e22)]).unwrap();
    let result = uk_waste_category(&inactive).unwrap();
    // The enum has nothing below VLLW, so the reason carries it.
    assert_eq!(result.category, UkCategory::Vllw);
    assert_eq!(result.total, 0.0);
    assert!(result.reason.contains("no activity"), "{}", result.reason);
    assert!(result.reason.contains("not radioactive waste"));
    assert!(!result.reason.contains("within the"));
    // Any activity at all gets the ordinary reason.
    let active = uk_waste_category(&assay(&[("Co60", 0.5)])).unwrap();
    assert!(active.reason.contains("within the high volume VLLW limit"));
}
