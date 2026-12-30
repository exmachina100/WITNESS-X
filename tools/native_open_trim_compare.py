"""Run identical native curved open-trim release binaries sequentially; no timing score."""
import json
import re
import resource
import subprocess
import sys

ROW = re.compile(
    r"case=([a-z0-9]+) median_ms=(\d+\.\d+) p95_ms=(\d+\.\d+) signature=([0-9a-f]{16})"
)


def execute(binary):
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    output = subprocess.run([binary], check=True, text=True, stdout=subprocess.PIPE).stdout
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    rows = {}
    for line in output.splitlines():
        match = ROW.fullmatch(line)
        assert match, line
        count, median, p95, signature = match.groups()
        median, p95 = float(median), float(p95)
        assert 0 <= median <= p95
        assert count not in rows
        rows[count] = {"median_ms": median, "p95_ms": p95, "signature": signature}
    assert set(rows) == {"planar", "rational", "dense"}
    return {
        "cpu_seconds": sum(
            [after.ru_utime - before.ru_utime, after.ru_stime - before.ru_stime]
        ),
        # Linux child max RSS is cumulative for this process. The caller runs
        # each binary in an isolated Python child so the maximum is per binary.
        "peak_rss_kib": after.ru_maxrss,
        "rows": rows,
    }


if __name__ == "__main__":
    if sys.argv[1] == "--once":
        print(json.dumps(execute(sys.argv[2]), sort_keys=True))
    else:
        pairs = []
        for _ in range(2):
            pair = [
                json.loads(subprocess.check_output([sys.executable, __file__, "--once", binary], text=True))
                for binary in sys.argv[1:3]
            ]
            assert all(
                pair[0]["rows"][count]["signature"] == pair[1]["rows"][count]["signature"]
                for count in pair[0]["rows"]
            ), pair
            assert pair[0]["cpu_seconds"] > 0 and pair[1]["cpu_seconds"] > 0
            pairs.append({"baseline": pair[0], "candidate": pair[1]})
        print(json.dumps({"scope": "native curved open-trim tessellation workload", "pairs": pairs}, indent=2))
