//! The manual stays in step with the code: every error code is documented, every relative link resolves.
use std::path::Path;

fn files(dir: &Path, ext: &str, out: &mut Vec<std::path::PathBuf>) {
    for e in std::fs::read_dir(dir).unwrap().flatten() {
        let p = e.path();
        if p.is_dir() {
            if !p.ends_with("target") && !p.ends_with(".git") {
                files(&p, ext, out);
            }
        } else if p.extension().is_some_and(|x| x == ext) {
            out.push(p);
        }
    }
}

#[test]
fn every_error_code_is_documented() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let doc = std::fs::read_to_string(root.join("docs/fehlercodes.md")).unwrap();
    let mut rs = vec![];
    files(&root.join("src"), "rs", &mut rs);
    for f in rs {
        let s = std::fs::read_to_string(&f).unwrap();
        for (i, _) in s.match_indices("PA-E") {
            let code = &s[i..i + 7];
            if !code[4..].bytes().all(|b| b.is_ascii_digit()) {
                continue;
            }
            assert!(doc.contains(code), "{code} from {} is missing in docs/fehlercodes.md", f.display());
        }
    }
}

#[test]
fn relative_links_resolve() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut md = vec![];
    files(root, "md", &mut md);
    for f in md {
        let s = std::fs::read_to_string(&f).unwrap();
        for (i, _) in s.match_indices("](") {
            let rest = &s[i + 2..];
            let link = &rest[..rest.find(')').unwrap()];
            if link.starts_with("http") || link.starts_with('#') {
                continue;
            }
            let target = f.parent().unwrap().join(link.split('#').next().unwrap());
            assert!(target.exists(), "{}: link {link} does not resolve", f.display());
        }
    }
}
