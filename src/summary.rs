use crate::{positive, Options, Result};
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::Write as _;
use std::path::Path;

type Curve = Vec<(f64, f64)>;
const GRID_POINTS: usize = 120;

fn read_curve(path: &Path, population: &str) -> Result<Curve> {
    let data = fs::read_to_string(path)?;
    let mut lines = data.lines();
    let header: Vec<_> = lines
        .next()
        .ok_or("empty SMC++ plot CSV")?
        .split(',')
        .collect();
    let columns = ["label", "x", "y", "plot_type"].map(|field| {
        header
            .iter()
            .position(|&h| h == field)
            .ok_or_else(|| format!("missing {field} column in {}", path.display()))
    });
    let [label, x, y, kind] = columns;
    let (label, x, y, kind) = (label?, x?, y?, kind?);
    let required = label.max(x).max(y).max(kind);
    let mut curve = Vec::new();
    for line in lines {
        let cells: Vec<_> = line.split(',').collect();
        if cells.len() <= required || cells[kind] != "path" || cells[label] != population {
            continue;
        }
        let time: f64 = cells[x].parse()?;
        let size: f64 = cells[y].parse()?;
        if positive(time) && positive(size) {
            curve.push((time, size));
        }
    }
    curve.sort_by(|a, b| a.0.total_cmp(&b.0));
    curve.dedup_by(|a, b| a.0 == b.0);
    if curve.len() < 2 {
        return Err(format!(
            "fewer than two positive points for {population} in {}",
            path.display()
        )
        .into());
    }
    Ok(curve)
}

fn interpolate(curve: &Curve, x: f64) -> f64 {
    let i = curve.partition_point(|point| point.0 < x);
    if i == 0 {
        return curve[0].1;
    }
    if i == curve.len() {
        return curve[i - 1].1;
    }
    let ((a, u), (b, v)) = (curve[i - 1], curve[i]);
    let weight = (x.ln() - a.ln()) / (b.ln() - a.ln());
    u + weight * (v - u)
}

fn quantiles(mut values: Vec<f64>) -> [f64; 3] {
    values.sort_by(f64::total_cmp);
    [0.025, 0.5, 0.975].map(|p| {
        let index = p * (values.len() - 1) as f64;
        let low = index.floor() as usize;
        let high = index.ceil() as usize;
        values[low] + (index - low as f64) * (values[high] - values[low])
    })
}

fn model_numbers(text: &str, key: &str) -> Result<Vec<f64>> {
    // SMC++ model files can contain Python's nonstandard Infinity JSON tokens.
    // The split model stores the two finite N0 values and one finite split scalar.
    let needle = format!("\"{key}\"");
    text.match_indices(&needle)
        .filter_map(|(i, _)| {
            let rest = text[i + needle.len()..].trim_start();
            rest.strip_prefix(':').map(str::trim_start)
        })
        .filter(|value| value.starts_with(|c: char| c.is_ascii_digit() || c == '-'))
        .map(|value| {
            let end = value
                .find(|c: char| !matches!(c, '0'..='9' | '.' | 'e' | 'E' | '-' | '+'))
                .unwrap_or(value.len());
            Ok(value[..end].parse()?)
        })
        .collect()
}

fn split_years(path: &Path, generation: f64) -> Result<f64> {
    let model = fs::read_to_string(path)?;
    let times = model_numbers(&model, "split")?;
    let scales = model_numbers(&model, "N0")?;
    if times.len() != 1
        || times[0] < 0.0
        || !times[0].is_finite()
        || scales.len() != 2
        || !scales.iter().copied().all(positive)
        || (scales[0] - scales[1]).abs() > 1e-8 * scales[0].max(scales[1])
    {
        return Err(format!(
            "unsupported split model or inconsistent N0 in {}",
            path.display()
        )
        .into());
    }
    Ok(times[0] * (scales[0] + scales[1]) * generation)
}

#[derive(Clone, Copy)]
struct Point {
    x: f64,
    original: f64,
    quantiles: [f64; 3],
}

fn svg_header(width: u32, height: u32, title: &str) -> String {
    format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<title>{title}</title><rect width="100%" height="100%" fill="white"/>
<style>text{{font:13px sans-serif;fill:#152534}}.title{{font-size:18px;font-weight:bold}}.grid{{stroke:#dce3e8;stroke-width:1}}.axis{{stroke:#40515d;stroke-width:1}}</style>
<text x="70" y="28" class="title">{title}</text>
"#
    )
}

fn curve_svg(out: &Path, population: &str, points: &[Point]) -> Result<()> {
    let (left, right, top, bottom) = (80.0, 690.0, 66.0, 374.0);
    let log_min = points.first().unwrap().x.ln();
    let log_max = points.last().unwrap().x.ln();
    let log_low = points
        .iter()
        .map(|p| p.original.min(p.quantiles[0]).ln())
        .fold(f64::INFINITY, f64::min)
        - 0.05;
    let log_high = points
        .iter()
        .map(|p| p.original.max(p.quantiles[2]).ln())
        .fold(f64::NEG_INFINITY, f64::max)
        + 0.05;
    let x = |t: f64| left + (right - left) * (t.ln() - log_min) / (log_max - log_min);
    let y = |n: f64| bottom - (bottom - top) * (n.ln() - log_low) / (log_high - log_low);
    let mut svg = svg_header(
        740,
        442,
        &format!("Effective population size — {population}"),
    );
    writeln!(
        svg,
        r#"<text x="80" y="51">Black: original fit · Blue: bootstrap median and pointwise 95% interval</text>"#
    )?;
    for tick in 0..=5 {
        let t = f64::from(tick) / 5.0;
        let xt = left + (right - left) * t;
        let yt = bottom - (bottom - top) * t;
        let xv = (log_min + t * (log_max - log_min)).exp();
        let yv = (log_low + t * (log_high - log_low)).exp();
        writeln!(
            svg,
            r#"<path class="grid" d="M {xt} {top} V {bottom} M {left} {yt} H {right}"/>
<text x="{xt}" y="395" text-anchor="middle">{xv:.2e}</text>
<text x="72" y="{yt}" text-anchor="end">{yv:.2e}</text>"#
        )?;
    }
    let mut band = String::new();
    let mut original = String::new();
    let mut median = String::new();
    for p in points {
        write!(band, "{:.2},{:.2} ", x(p.x), y(p.quantiles[2]))?;
        write!(original, "{:.2},{:.2} ", x(p.x), y(p.original))?;
        write!(median, "{:.2},{:.2} ", x(p.x), y(p.quantiles[1]))?;
    }
    for p in points.iter().rev() {
        write!(band, "{:.2},{:.2} ", x(p.x), y(p.quantiles[0]))?;
    }
    writeln!(
        svg,
        r##"<polygon points="{band}" fill="#d6e7f5"/>
<polyline points="{median}" fill="none" stroke="#2d6f9d" stroke-width="2"/>
<polyline points="{original}" fill="none" stroke="#19252d" stroke-width="2"/>
<path class="axis" fill="none" d="M {left} {top} V {bottom} H {right}"/>
<text x="385" y="422" text-anchor="middle">Years before present (log scale)</text>
<text transform="translate(18 220) rotate(-90)" text-anchor="middle">Ne (log scale)</text>
</svg>"##
    )?;
    fs::write(out, svg)?;
    Ok(())
}

fn split_svg(out: &Path, pairs: &[(String, f64, [f64; 3])]) -> Result<()> {
    let height = 112 + 44 * pairs.len() as u32;
    let bottom = height - 45;
    let mut svg = svg_header(790, height, "Population split times");
    writeln!(
        svg,
        r#"<text x="70" y="48">Black tick: original fit · Blue dot and line: bootstrap median and 95% interval</text>"#
    )?;
    let limit = pairs
        .iter()
        .map(|(_, orig, q)| orig.max(q[2]))
        .fold(1.0_f64, f64::max)
        * 1.07;
    let x = |n: f64| 164.0 + (748.0 - 164.0) * n / limit;
    for tick in 0..=5 {
        let n = limit * f64::from(tick) / 5.0;
        let xt = x(n);
        writeln!(
            svg,
            r#"<path class="grid" d="M {xt} 61 V {bottom}"/>
<text x="{xt}" y="{}" text-anchor="middle">{n:.2e}</text>"#,
            bottom + 17
        )?;
    }
    for (i, (name, orig, [low, med, high])) in pairs.iter().enumerate() {
        let y = 85 + i * 44;
        writeln!(
            svg,
            r##"<text x="154" y="{}" text-anchor="end">{name}</text>
<path stroke="#2d6f9d" stroke-width="3" d="M {} {y} H {}"/>
<circle cx="{}" cy="{y}" r="5" fill="#2d6f9d"/>
<path stroke="#19252d" stroke-width="2" d="M {} {} V {}"/>"##,
            y + 4,
            x(*low),
            x(*high),
            x(*med),
            x(*orig),
            y - 10,
            y + 10
        )?;
    }
    writeln!(
        svg,
        r#"<text x="456" y="{}" text-anchor="middle">Years before present</text></svg>"#,
        height - 5
    )?;
    fs::write(out, svg)?;
    Ok(())
}

pub fn write(options: &Options, populations: &[String]) -> Result<()> {
    let out = options.out.join("summary");
    fs::create_dir(&out)?;
    let original = options.out.join("original");
    let replicates: Vec<_> = (1..=options.replicates)
        .map(|i| options.out.join(format!("boot-{i:04}")))
        .collect();
    let mut ne = File::create(out.join("ne.tsv"))?;
    writeln!(ne, "population\tyears\toriginal_ne\tp025\tmedian\tp975\tn")?;
    for (i, population) in populations.iter().enumerate() {
        let key = format!("population-{:02}", i + 1);
        let csv = format!("plot/{key}.csv");
        let base = read_curve(&original.join(&csv), population)?;
        let curves: Vec<_> = replicates
            .iter()
            .map(|dir| read_curve(&dir.join(&csv), population))
            .collect::<Result<_>>()?;
        let low = curves
            .iter()
            .map(|c| c.first().unwrap().0)
            .fold(base.first().unwrap().0, f64::max);
        let high = curves
            .iter()
            .map(|c| c.last().unwrap().0)
            .fold(base.last().unwrap().0, f64::min);
        if high <= low {
            return Err(format!("no common positive time range for {population}").into());
        }
        let mut points = Vec::new();
        for tick in 0..GRID_POINTS {
            let ratio = tick as f64 / (GRID_POINTS - 1) as f64;
            let x = (low.ln() + (high.ln() - low.ln()) * ratio).exp();
            let original = interpolate(&base, x);
            let q = quantiles(curves.iter().map(|c| interpolate(c, x)).collect());
            writeln!(
                ne,
                "{population}\t{x}\t{original}\t{}\t{}\t{}\t{}",
                q[0],
                q[1],
                q[2],
                curves.len()
            )?;
            points.push(Point {
                x,
                original,
                quantiles: q,
            });
        }
        curve_svg(&out.join(format!("{key}.svg")), population, &points)?;
    }
    if !options.pairs.is_empty() {
        let mut raw = File::create(out.join("split-replicates.tsv"))?;
        let mut stats = File::create(out.join("split.tsv"))?;
        writeln!(raw, "pair\treplicate\tyears")?;
        writeln!(stats, "pair\toriginal_years\tp025\tmedian\tp975\tn")?;
        let mut summary = Vec::new();
        for (i, (a, b)) in options.pairs.iter().enumerate() {
            let pair = format!("{a}:{b}");
            let path = format!("split/pair-{:02}/model.final.json", i + 1);
            let base = split_years(&original.join(&path), options.generation)?;
            let mut values = Vec::new();
            for (rep, dir) in replicates.iter().enumerate() {
                let years = split_years(&dir.join(&path), options.generation)?;
                writeln!(raw, "{pair}\t{}\t{years}", rep + 1)?;
                values.push(years);
            }
            let q = quantiles(values);
            writeln!(
                stats,
                "{pair}\t{base}\t{}\t{}\t{}\t{}",
                q[0],
                q[1],
                q[2],
                replicates.len()
            )?;
            summary.push((pair, base, q));
        }
        split_svg(&out.join("split.svg"), &summary)?;
    }
    Ok(())
}
