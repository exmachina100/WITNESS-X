//! Line-oriented native matched-trim reference harness.
use std::io::{self, BufRead};
use witness_x_surfacing_adapter::preview_closed_trim_ring_json;
fn main() {
    for line in io::stdin().lock().lines() {
        let line = line.expect("read fixture");
        if !line.trim().is_empty() {
            println!("{}", preview_closed_trim_ring_json(&line));
        }
    }
}
