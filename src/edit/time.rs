//! Olex date/time tokens. Use the host's calendar (including DST) in the UI,
//! and UTC on explicit request for portable lab records.
use super::*;
use std::fmt::Write;
use std::time::{SystemTime, UNIX_EPOCH};

const DEFAULT: &str = "ddd MMM dd hh:mm:ss yyyy";
const DAYS: [&str; 7] = [
    "Sunday",
    "Monday",
    "Tuesday",
    "Wednesday",
    "Thursday",
    "Friday",
    "Saturday",
];
const MONTHS: [&str; 12] = [
    "January",
    "February",
    "March",
    "April",
    "May",
    "June",
    "July",
    "August",
    "September",
    "October",
    "November",
    "December",
];

pub fn epoch(time: SystemTime) -> i64 {
    match time.duration_since(UNIX_EPOCH) {
        Ok(t) => t.as_secs() as i64,
        Err(e) => -(e.duration().as_secs() as i64) - i64::from(e.duration().subsec_nanos() != 0),
    }
}
pub fn now() -> i64 {
    epoch(SystemTime::now())
}
fn calendar(epoch: i64, utc: bool) -> Result<libc::tm> {
    ensure!(
        (-62135596800..=253402300799).contains(&epoch),
        "时间戳超出范围"
    );
    let stamp = epoch as libc::time_t;
    ensure!(stamp as i64 == epoch, "本机不支持此时间戳");
    let mut out = std::mem::MaybeUninit::<libc::tm>::uninit();
    // SAFETY: *_r and *_s write to caller-owned storage. No shared static tm
    // is used. Read it only if the OS reports success.
    #[cfg(unix)]
    let ok = unsafe {
        let p = if utc {
            libc::gmtime_r(&stamp, out.as_mut_ptr())
        } else {
            libc::localtime_r(&stamp, out.as_mut_ptr())
        };
        !p.is_null()
    };
    #[cfg(windows)]
    let ok = unsafe {
        if utc {
            libc::gmtime_s(out.as_mut_ptr(), &stamp) == 0
        } else {
            libc::localtime_s(out.as_mut_ptr(), &stamp) == 0
        }
    };
    ensure!(ok, "本机无法转换该时间");
    Ok(unsafe { out.assume_init() })
}
pub fn format(epoch: i64, fmt: Option<&str>) -> Result<String> {
    let template = fmt.unwrap_or(DEFAULT);
    ensure!(template.len() <= 1024, "日期格式过长");
    let utc = template.starts_with("UTC:");
    let template = template.strip_prefix("UTC:").unwrap_or(template);
    let tm = calendar(epoch, utc)?;
    let mut out = String::new();
    let mut chars = template.chars().peekable();
    while let Some(c) = chars.next() {
        let limit = match c {
            'd' | 'M' | 'y' => 4,
            's' | 'm' | 'h' => 2,
            _ => {
                out.push(c);
                continue;
            }
        };
        let mut len = 1;
        while len < limit && chars.peek() == Some(&c) {
            chars.next();
            len += 1
        }
        let number = match c {
            'd' if len >= 3 => {
                let day = DAYS[tm.tm_wday as usize];
                out += if len == 3 { &day[..3] } else { day };
                continue;
            }
            'M' if len >= 3 => {
                let month = MONTHS[tm.tm_mon as usize];
                out += if len == 3 { &month[..3] } else { month };
                continue;
            }
            'd' => tm.tm_mday,
            'M' => tm.tm_mon + 1,
            'm' => tm.tm_min,
            'h' => tm.tm_hour,
            's' => tm.tm_sec,
            _ if len <= 2 => (tm.tm_year + 1900).rem_euclid(100),
            _ => tm.tm_year + 1900,
        };
        write!(out, "{number:0len$}")?;
    }
    Ok(out)
}
pub fn run(cmd: &str, args: &[&str]) -> Result<Answer> {
    use super::expression::value;
    Ok(match (cmd, args) {
        ("time.df", []) => value("yyyy.MM.dd hh:mm:ss"),
        ("time.now", []) => value(now()),
        ("time.now", [fmt]) => value(format(now(), Some(fmt))?),
        ("time.formatdatetime", [stamp, tail @ ..]) if tail.len() <= 1 => value(format(
            stamp.parse().context("请用整秒 Unix 时间戳")?,
            tail.first().copied(),
        )?),
        _ => bail!("time.Now([格式])、time.DF() 或 time.FormatDateTime(时间戳 [, 格式])"),
    })
}
