use std::io::{self, BufRead, Read, Write};
use witness_photon_native_consumer::{Consumer, MAX_REQUEST_BYTES};
fn main() -> io::Result<()> {
    let stdin = io::stdin();
    let mut input = stdin.lock();
    let mut output = io::BufWriter::new(io::stdout().lock());
    let mut consumer = Consumer::default();
    loop {
        let mut line = Vec::new();
        let n = input
            .by_ref()
            .take((MAX_REQUEST_BYTES + 1) as u64)
            .read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        let too_long = line.len() > MAX_REQUEST_BYTES;
        if too_long && line.last() != Some(&b'\n') {
            // Drain without unbounded allocation; reject entire oversized command.
            loop {
                let b = input.fill_buf()?;
                if b.is_empty() {
                    break;
                }
                let end = b.iter().position(|x| *x == b'\n');
                let n = end.map_or(b.len(), |i| i + 1);
                input.consume(n);
                if end.is_some() {
                    break;
                }
            }
        }
        let response = match consumer.execute_json(&line) {
            Ok(result) => serde_json::json!({"ok":true,"result":result}),
            Err(e) => serde_json::json!({"ok":false,"error":e}),
        };
        serde_json::to_writer(&mut output, &response)?;
        output.write_all(b"\n")?;
        output.flush()?;
    }
    Ok(())
}
