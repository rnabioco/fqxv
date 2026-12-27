//! Take a gzip file apart, put it together again and compare: `rebuild <files>...`
use std::io::{BufReader, Read, Write};
use std::time::Instant;

use fqxv_deflate::{GzipReader, LayoutBuilder, Rebuilder, Recipe, Strategy};

fn main() -> std::io::Result<()> {
    for path in std::env::args().skip(1) {
        let gz = std::fs::read(&path)?;
        let mut members = Vec::new();
        let mut text = Vec::new();
        GzipReader::new(BufReader::new(&gz[..]), |m| members.push(m)).read_to_end(&mut text)?;
        let t = Instant::now();
        let guess = Strategy::guess(&gz[..gz.len().min(1 << 20)]);
        let guessed = t.elapsed();
        let tail = &gz[gz.len().saturating_sub(14)..];
        let Some(strategy) = guess.map(|g| g.with_tail(tail)) else {
            println!("{path}\tunknown\t{guessed:.2?}");
            continue;
        };
        let mut layout = LayoutBuilder::default();
        text.chunks(1 << 20).for_each(|t| layout.text(t));
        let n = members.len();
        members.into_iter().for_each(|m| layout.member(m));
        let Some(recipe) = layout.finish(strategy, true) else {
            println!("{path}\t{strategy}\tunknown layout");
            continue;
        };
        let bytes = recipe.to_bytes();
        assert_eq!(Recipe::from_bytes(&bytes).as_ref(), Some(&recipe));
        let t = Instant::now();
        let mut out = Rebuilder::new(recipe, Vec::new());
        for piece in text.chunks(1 << 20) {
            out.write_all(piece)?;
        }
        let same = out.finish()? == gz;
        let speed = text.len() as f64 / 1e6 / t.elapsed().as_secs_f64();
        println!(
            "{path}\t{strategy} {:?}\tguess {guessed:.2?}\tmembers {n}\trecipe {}\t{speed:.0} MB/s\tsame {same}",
            strategy.end,
            bytes.len()
        );
    }
    Ok(())
}
