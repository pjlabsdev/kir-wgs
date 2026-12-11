//! The English function figure docs/ablauf.en.html next to the German docs/ablauf.html (rule of the
//! PJ Labs tools: every ablauf.html also in English). Both pages draw the same schema data, have the
//! same sections, the same numbers from validation/results and the same names in `<code>`, link to
//! each other, and the English page has no German text left outside the schema data.

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn read(name: &str) -> String {
    std::fs::read_to_string(format!("{ROOT}/docs/{name}")).unwrap_or_else(|_| panic!("docs/{name} missing"))
}

/// the text between `start` and the next `end`
fn block<'a>(p: &'a str, start: &str, end: &str) -> &'a str {
    let a = p.find(start).unwrap_or_else(|| panic!("{start} not found"));
    let b = a + p[a..].find(end).unwrap();
    &p[a..b]
}

/// all values of an attribute, in page order
fn attrs(p: &str, key: &str) -> Vec<String> {
    let k = format!(" {key}=\"");
    p.match_indices(&k).map(|(i, _)| {
        let r = &p[i + k.len()..];
        r[..r.find('"').unwrap()].to_string()
    }).collect()
}

/// every `data-v` source with the number shown
fn numbers(p: &str) -> Vec<(String, String)> {
    p.match_indices("data-v=\"").map(|(i, _)| {
        let r = &p[i + 8..];
        (r[..r.find('"').unwrap()].to_string(), r[r.find('>').unwrap() + 1..r.find('<').unwrap()].to_string())
    }).collect()
}

fn codes(p: &str) -> std::collections::BTreeSet<String> {
    p.match_indices("<code>").map(|(i, _)| {
        let r = &p[i + 6..];
        r[..r.find("</code>").unwrap()].to_string()
    }).collect()
}

#[test]
fn english_page_matches_german_page() {
    let (de, en) = (read("ablauf.html"), read("ablauf.en.html"));
    assert!(de.contains("<html lang=\"de\">") && en.contains("<html lang=\"en\">"));
    assert!(de.contains("href=\"ablauf.en.html\"") && en.contains("href=\"ablauf.html\""), "the pages must link to each other");
    let s = ("<script type=\"application/json\" id=\"schema-data\">", "</script>");
    assert_eq!(block(&de, s.0, s.1), block(&en, s.0, s.1), "schema data differs between the pages");
    // the drawing script is the same; it takes the _en labels when the page is English
    let js = ("const en=document.documentElement.lang==='en'", "</script>");
    assert_eq!(block(&de, js.0, js.1), block(&en, js.0, js.1), "drawing script differs between the pages");
    assert_eq!(attrs(&de, "id"), attrs(&en, "id"), "sections differ");
    assert_eq!(numbers(&de), numbers(&en), "numbers with a source differ");
    assert!(numbers(&en).len() >= 3, "too few numbers with a source on the English page");
    assert_eq!(codes(&de), codes(&en), "names in <code> differ");
    assert_eq!(de.matches("<tr>").count(), en.matches("<tr>").count(), "table rows differ");
}

#[test]
fn english_page_has_no_german_text() {
    let en = read("ablauf.en.html");
    let a = en.find("id=\"schema-data\"").unwrap();
    let b = a + en[a..].find("</script>").unwrap();
    let text = format!("{}{}", &en[..a], &en[b..]).to_lowercase();
    for w in [" und ", " der ", " die ", " das ", " nicht ", " wird ", " eine ", " mit ", " für ", " über ", " oder ", " ist "] {
        assert!(!text.contains(w), "German word '{}' on the English page", w.trim());
    }
}
