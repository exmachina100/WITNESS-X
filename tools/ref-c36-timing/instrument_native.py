"""Make a temporary timing-only C36 emitter from the immutable frozen source blob."""
import hashlib
import sys
from pathlib import Path
assert len(sys.argv)==3,"instrument_native.py REPO_ROOT OUTPUT_RS"
raw=(Path(sys.argv[1])/"examples/wx_k100_matched_curved_boolean.rs").read_bytes()
blob=hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
assert blob=="0f7331db91b3b27fcd02d3478ec831759e524431",blob
src=raw.decode()
def one(a,b):
    global src
    assert src.count(a)==1,(a,src.count(a))
    src=src.replace(a,b)
one('let (a, b) = pair(axis, axes);','let start=std::time::Instant::now();\n        let (a, b) = pair(axis, axes);\n        eprintln!("PERF setup axis{axis} {}",start.elapsed().as_nanos());\n        let operand_export=std::time::Instant::now();')
one('std::fs::write(dir.join(&bf), export_graph_slab(&b).unwrap().text).unwrap();','std::fs::write(dir.join(&bf), export_graph_slab(&b).unwrap().text).unwrap();\n        eprintln!("PERF operand_export axis{axis} {}",operand_export.elapsed().as_nanos());')
one('let (text, volume, inventory) = if name == "difference" {','let post;\n            let (text, volume, inventory) = if name == "difference" {\n                let start=std::time::Instant::now();')
one('let r = graph_slab_crossing_difference(&a, &b, axis, 1., 1e-8).unwrap();','let r = graph_slab_crossing_difference(&a, &b, axis, 1., 1e-8).unwrap();\n                eprintln!("PERF operation {file} {}",start.elapsed().as_nanos());\n                post=std::time::Instant::now();')
one('let r = graph_slab_crossing_boolean(&a, &b, op, axis, 1., 1e-8).unwrap();','let start=std::time::Instant::now();\n                let r = graph_slab_crossing_boolean(&a, &b, op, axis, 1., 1e-8).unwrap();\n                eprintln!("PERF operation {file} {}",start.elapsed().as_nanos());\n                post=std::time::Instant::now();')
one('volume[1]\n            )\n            .unwrap();','volume[1]\n            )\n            .unwrap();\n            eprintln!("PERF validation_export {file} {}",post.elapsed().as_nanos());')
Path(sys.argv[2]).write_text(src)
