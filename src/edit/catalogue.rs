//! One local command reference for keyboard completion, lookup, CLI and OpenAPI.
use serde_json::{Value, json};
use std::{collections::BTreeMap, sync::LazyLock};
// The GUI receives the same static rules with the catalogue. These rules
// suggest documentation only. They never translate or execute a command.
static TOPICS: LazyLock<BTreeMap<&str, &str>> = LazyLock::new(|| {
    include_str!("../../assets/command-queries.tsv")
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| l.split_once('\t').expect("command and pattern"))
        .collect()
});
static PATTERNS: LazyLock<BTreeMap<&str, regex::Regex>> = LazyLock::new(|| {
    TOPICS
        .iter()
        .map(|(&k, &p)| (k, regex::Regex::new(p).expect("valid command query")))
        .collect()
});
static ENTRIES: LazyLock<Vec<Value>> = LazyLock::new(|| {
    include_str!("../../assets/commands.tsv").lines().filter(|s|!s.is_empty()&&!s.starts_with('#')).map(|line|{
        let mut it=line.split('\t');
        let group=it.next().unwrap();
        let commands=it.next().unwrap();
        let usage=it.next().unwrap();
        let help=it.next().unwrap();
        let syntax=it.next().filter(|s|!s.is_empty()).unwrap_or(usage);
        let detail=it.next().unwrap_or_default();
        let alternate=it.next().unwrap_or_default();
        let keywords=it.next().unwrap_or_default();
        let topics=it.next().unwrap_or_default();
        let first=commands.split_whitespace().next().unwrap_or_default();
        let pattern=TOPICS.get(first).filter(|_|commands==first||!matches!(first,"restrain"|"mode"|"sel"));
        json!({"group":group,"pattern":pattern,"commands":commands,"usage":usage,"help":help,"syntax":syntax,"detail":detail,"alternate":alternate,"keywords":keywords,"topics":topics})
    }).collect()
});
fn normalized(word: &str) -> String {
    let text = word.trim().to_ascii_lowercase();
    if matches!(text.as_str(), "bond-" | "bond+") {
        return text;
    }
    text.chars()
        .filter(|c| !matches!(c, '_' | '-' | ' ' | '　'))
        .collect()
}
fn query_terms(query: &str) -> Vec<String> {
    let question = query
        .trim()
        .trim_end_matches(['？', '。', '！', '!'])
        .trim();
    let mut terms = vec![];
    for word in question.split_whitespace() {
        let mut word = word;
        for prefix in [
            "请问",
            "我想知道",
            "我想看",
            "我想",
            "请帮我",
            "帮我",
            "如何",
            "怎么才能",
            "怎么",
            "怎样",
            "在哪",
            "哪里可以",
            "关于",
        ] {
            if let Some(rest) = word.strip_prefix(prefix) {
                word = rest;
            }
        }
        for suffix in [
            "怎么做",
            "怎么用",
            "怎么设置",
            "怎么显示",
            "的命令",
            "的指令",
            "的说明",
            "是什么",
            "命令",
            "指令",
            "？",
        ] {
            if let Some(rest) = word.strip_suffix(suffix) {
                word = rest;
            }
        }
        let word = word.trim_end_matches(['?', '。']);
        let term = normalized(if word.is_empty() && query == "?" {
            query
        } else {
            word
        });
        if !term.is_empty() {
            terms.push(term)
        }
    }
    terms
}
// A single insertion, deletion, substitution or adjacent transposition.
// Restrict this to long command names. C, Q, H, atom labels and numbers
// must never produce a long list of look-alikes.
fn nearby(q: &str, name: &str) -> bool {
    if q.len() < 4
        || name.len() < 4
        || q.len().abs_diff(name.len()) > 1
        || !q.bytes().all(|c| c.is_ascii_lowercase())
        || !name.bytes().all(|c| c.is_ascii_lowercase())
    {
        return false;
    }
    let (a, b) = (q.as_bytes(), name.as_bytes());
    let n = a.iter().zip(b).take_while(|(x, y)| x == y).count();
    if a.len() != b.len() {
        return if a.len() < b.len() {
            a[n..] == b[n + 1..]
        } else {
            a[n + 1..] == b[n..]
        };
    }
    n < a.len()
        && (a[n + 1..] == b[n + 1..]
            || (n + 1 < a.len()
                && a[n] == b[n + 1]
                && a[n + 1] == b[n]
                && a[n + 2..] == b[n + 2..]))
}
pub fn search(query: &str) -> Value {
    let terms = query_terms(query);
    if terms.is_empty() {
        return Value::Array(ENTRIES.clone());
    }
    let raw = query.trim().to_ascii_lowercase();
    let simple = raw
        .chars()
        .filter(|x| !x.is_whitespace())
        .take(256)
        .collect::<String>();
    let prefix = raw.split(['(', ' ', '\t']).next().unwrap_or("");
    let mut hits = vec![];
    for row in ENTRIES.iter() {
        let words = |key: &str| row[key].as_str().unwrap_or("");
        let aliases = words("commands")
            .split_whitespace()
            .map(normalized)
            .collect::<Vec<_>>();
        let fields = [
            "commands",
            "help",
            "keywords",
            "usage",
            "syntax",
            "alternate",
            "detail",
            "group",
        ]
        .map(|k| normalized(words(k)));
        let lang = if fields[5].is_empty() {
            ""
        } else if words("alternate")
            .chars()
            .any(|v| ('\u{3400}'..='\u{9fff}').contains(&v))
        {
            "中文自然语言"
        } else {
            "简写"
        };
        let rank = terms.iter().try_fold(0, |total, w| {
            let n = if aliases[0] == *w
                || fields[0] == *w
                || words("usage")
                    .split(['(', ' '])
                    .next()
                    .is_some_and(|k| normalized(k) == *w)
            {
                0
            } else if aliases.contains(w)
                || words("topics")
                    .split_whitespace()
                    .any(|v| normalized(v) == *w)
            {
                1
            } else if aliases.iter().any(|v| v.starts_with(w)) {
                2
            } else if fields[1].contains(w) {
                3
            } else if fields[2].contains(w) {
                4
            } else if aliases.iter().any(|v| v.contains(w)) {
                5
            } else if fields[3].contains(w) || fields[4].contains(w) {
                6
            } else if fields[5].contains(w) || lang.contains(w) {
                7
            } else if fields[6].contains(w) {
                8
            } else if fields[7].contains(w) {
                9
            } else {
                return None;
            };
            Some(total + n)
        });
        let name = words("commands").split_whitespace().next().unwrap();
        let literal = prefix != raw
            && prefix.len() >= 2
            && (words("commands").split_whitespace().any(|a| a == prefix)
                || prefix
                    .strip_prefix(name)
                    .is_some_and(|tail| tail.starts_with('_') && tail.len() > 1));
        let pattern =
            row["pattern"].is_string() && PATTERNS.get(name).is_some_and(|rx| rx.is_match(&simple));
        let phrase = matches!(name, "mode" | "sel" | "restrain" | "save" | "load")
            && words("commands").contains(' ')
            && (raw == words("commands")
                || raw
                    .strip_prefix(words("commands"))
                    .is_some_and(|s| s.starts_with(' ')));
        let rank = if phrase {
            Some(0)
        } else if literal {
            Some(rank.unwrap_or(1).min(1))
        } else if pattern {
            Some(rank.unwrap_or(2).min(2))
        } else {
            rank
        };
        if let Some(order) = rank {
            hits.push((order, row))
        }
    }
    if hits.is_empty() && terms.len() == 1 && terms[0].len() <= 32 {
        for r in ENTRIES.iter() {
            if r["commands"]
                .as_str()
                .unwrap()
                .split_whitespace()
                .any(|cmd| nearby(&terms[0], cmd))
            {
                hits.push((10, r))
            }
        }
    }
    hits.sort_by_key(|r| r.0);
    Value::Array(hits.into_iter().map(|(_, r)| r.clone()).collect())
}
pub fn favorites(base: &std::path::Path) -> Vec<String> {
    let file = base.join("command-favorites.json");
    if !file.is_file() || file.metadata().is_ok_and(|s| s.len() > 131072) {
        return vec![];
    }
    std::fs::read(file)
        .ok()
        .and_then(|bytes| serde_json::from_slice(&bytes).ok())
        .unwrap_or_default()
}
pub fn toggle(base: &std::path::Path, key: &str, on: bool) -> anyhow::Result<Vec<String>> {
    anyhow::ensure!(ENTRIES.iter().any(|e| e["commands"] == key), "命令不存在");
    let mut items = favorites(base);
    items.retain(|k| k != key);
    if on {
        items.push(key.into())
    }
    std::fs::create_dir_all(base)?;
    crate::project::atomic_save(
        &base.join("command-favorites.json"),
        &serde_json::to_vec(&items)?,
        true,
    )?;
    Ok(items)
}
pub fn known(word: &str) -> bool {
    ENTRIES.iter().any(|item| {
        item["commands"]
            .as_str()
            .unwrap()
            .split_whitespace()
            .any(|cmd| cmd.eq_ignore_ascii_case(word))
    })
}
