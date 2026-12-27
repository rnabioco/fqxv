//! Compress stdin to a raw deflate stream: `deflate <level> <zlib8|zlib9|gzip>`.
use fqxv_deflate::{Blocks, Encoder, End};
use std::io::{Read, Write};

fn main() -> std::io::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let blocks = match args[2].as_str() {
        "zlib8" => Blocks::Zlib8,
        "zlib9" => Blocks::Zlib9,
        _ => Blocks::Gzip,
    };
    let mut enc = Encoder::new(args[1].parse().expect("a level"), blocks);
    let mut buf = vec![0; 1 << 18];
    let mut out = std::io::stdout().lock();
    loop {
        let n = std::io::stdin().lock().read(&mut buf)?;
        if n == 0 {
            break;
        }
        enc.write(&buf[..n]);
        out.write_all(&enc.take())?;
    }
    enc.finish(End::Finish);
    out.write_all(&enc.take())
}
