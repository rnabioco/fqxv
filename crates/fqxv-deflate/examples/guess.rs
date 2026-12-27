//! Tell how gzip files were compressed: `guess <files>...`
use std::io::Read;

fn main() -> std::io::Result<()> {
    for path in std::env::args().skip(1) {
        let mut head = Vec::new();
        std::fs::File::open(&path)?
            .take(1 << 20)
            .read_to_end(&mut head)?;
        match fqxv_deflate::Strategy::guess(&head).map(|g| g.with_tail(&[])) {
            Some(s) => println!("{path}\t{s}"),
            None => println!("{path}\tunknown"),
        }
    }
    Ok(())
}
