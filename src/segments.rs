use crate::{Result, Unit};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::process::{Command, Stdio};

fn split_file(
    source: &Path,
    block_bp: u64,
    mut next_file: impl FnMut(usize) -> Result<File>,
) -> Result<u64> {
    if source.extension().is_some_and(|e| e == "gz") {
        let mut gzip = Command::new("gzip")
            .arg("-dc")
            .arg("--")
            .arg(source)
            .stdout(Stdio::piped())
            .spawn()
            .map_err(|e| format!("gzip is required for compressed segment inputs: {e}"))?;
        let result = split(
            BufReader::new(gzip.stdout.take().unwrap()),
            block_bp,
            &mut next_file,
        );
        if result.is_err() {
            let _ = gzip.kill();
        }
        let status = gzip.wait()?;
        let bp = result?;
        if !status.success() {
            return Err(format!("gzip failed while reading {}", source.display()).into());
        }
        return Ok(bp);
    }
    split(
        BufReader::new(File::open(source)?),
        block_bp,
        &mut next_file,
    )
}

fn split(
    mut reader: impl BufRead,
    block_bp: u64,
    next_file: &mut impl FnMut(usize) -> Result<File>,
) -> Result<u64> {
    let mut header = String::new();
    reader.read_line(&mut header)?;
    if !header.starts_with("# SMC++ ") {
        return Err("expected an SMC++ metadata header".into());
    }
    let mut total = 0_u64;
    let mut room = 0;
    let mut index = 0;
    let mut output: Option<BufWriter<File>> = None;
    let mut line = String::new();
    while reader.read_line(&mut line)? > 0 {
        let row = line.trim();
        if !row.is_empty() {
            let (length, payload) = row
                .split_once(char::is_whitespace)
                .ok_or("SMC++ row needs a span and allele counts")?;
            let mut remaining: u64 = length.parse()?;
            if remaining == 0 {
                return Err("SMC++ spans must be positive".into());
            }
            total = total.checked_add(remaining).ok_or("total span overflow")?;
            while remaining > 0 {
                if room == 0 {
                    if let Some(previous) = &mut output {
                        previous.flush()?;
                    }
                    let mut writer = BufWriter::new(next_file(index)?);
                    writeln!(writer, "{}", header.trim_end())?;
                    output = Some(writer);
                    index += 1;
                    room = block_bp;
                }
                let chunk = room.min(remaining);
                writeln!(output.as_mut().unwrap(), "{chunk} {}", payload.trim_start())?;
                room -= chunk;
                remaining -= chunk;
            }
        }
        line.clear();
    }
    if let Some(mut writer) = output {
        writer.flush()?;
    }
    if total == 0 {
        return Err("SMC++ input has no data spans".into());
    }
    Ok(total)
}

pub fn build(whole: &[Unit], out: &Path, block: u64) -> Result<(Vec<Unit>, Vec<Unit>)> {
    let dir = out.join("segments");
    fs::create_dir(&dir)?;
    let mut pool = Vec::new();
    let mut tails = Vec::new();
    let mut inventory = File::create(out.join("segment-inventory.tsv"))?;
    writeln!(inventory, "contig\tinput_bp\tfull_blocks\tretained_tail_bp")?;
    for (chrom_index, unit) in whole.iter().enumerate() {
        let mut length = None;
        let mut windows: Vec<Unit> = Vec::new();
        for (track_index, (track, source)) in unit.tracks.iter().enumerate() {
            let bp = split_file(source, block, |window_index| {
                let path = dir.join(format!("c{chrom_index}-w{window_index}-t{track_index}.smc"));
                let start = (window_index as u64)
                    .checked_mul(block)
                    .ok_or("segment start overflow")?;
                if windows.len() == window_index {
                    windows.push(Unit {
                        chrom: unit.chrom.clone(),
                        start,
                        end: None,
                        tracks: BTreeMap::new(),
                    });
                }
                windows[window_index]
                    .tracks
                    .insert(track.clone(), path.clone());
                Ok(File::create(path)?)
            })
            .map_err(|e| format!("{} ({track}): {e}", source.display()))?;
            if let Some(expected) = length {
                if expected != bp {
                    return Err(format!(
                        "{}: tracks must start at the same coordinate and have equal spans; +                         {track} spans {bp} bp, expected {expected} bp", unit.chrom
                    ).into());
                }
            }
            length = Some(bp);
        }
        let length = length.ok_or("empty track set")?;
        writeln!(
            inventory,
            "{}\t{length}\t{}\t{}",
            unit.chrom,
            length / block,
            length % block
        )?;
        for mut window in windows {
            let end = window.start.saturating_add(block).min(length);
            window.end = Some(end);
            if end - window.start == block {
                pool.push(window);
            } else {
                tails.push(window);
            }
        }
    }
    if pool.len() < 2 {
        return Err("fewer than two full blocks; reduce --block-bp".into());
    }
    Ok((pool, tails))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn clips_spans_at_exact_block_boundaries_and_keeps_terminal_bases() {
        let dir = std::env::temp_dir().join(format!("smcpp-bootstrap-test-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let data = b"# SMC++ {}\n6 0 0 2\n1 1 0 2\n4 -1 0 0\n";
        let length = split(Cursor::new(data), 5, &mut |i| {
            Ok(File::create(dir.join(i.to_string()))?)
        })
        .unwrap();
        assert_eq!(length, 11);
        assert_eq!(
            fs::read_to_string(dir.join("0")).unwrap(),
            "# SMC++ {}\n5 0 0 2\n"
        );
        assert_eq!(
            fs::read_to_string(dir.join("1")).unwrap(),
            "# SMC++ {}\n1 0 0 2\n1 1 0 2\n3 -1 0 0\n"
        );
        assert_eq!(
            fs::read_to_string(dir.join("2")).unwrap(),
            "# SMC++ {}\n1 -1 0 0\n"
        );
        fs::remove_dir_all(dir).unwrap();
    }
}
