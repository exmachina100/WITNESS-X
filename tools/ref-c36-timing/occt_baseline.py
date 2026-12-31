"""Add timers around the unchanged frozen C36 comparator's actual callable entry points."""
import sys
import time
import io
import hashlib
from OCP.BinTools import BinTools
from pathlib import Path
source = Path(sys.argv.pop(1)).resolve()
sys.path.insert(0, str(source / "tools"))
import occt_matched_curved_boolean as m
start_case = None
after_operation = None
case_name = None
current_shape = None
current_hash = None
output = Path(sys.argv[1])
read_orig = m.read
run_case_orig = m.run_case

def record(kind, name, value):
    print(f"PERF {kind} {name} {value}", file=sys.stderr, flush=True)

def timed_read(root, name):
    start = time.perf_counter_ns()
    out = read_orig(root, name)
    record("operand_setup" if name.endswith(("-a.stp", "-b.stp")) else "native_result_read", name, time.perf_counter_ns() - start)
    return out

def make_timed(factory):
    def construct(*args):
        start = time.perf_counter_ns()
        inner = factory(*args)
        class Adapter:
            def IsDone(self):
                return inner.IsDone()
            def Shape(self):
                global after_operation,current_shape,current_hash
                result = inner.Shape()
                end = time.perf_counter_ns()
                after_operation = end
                record("operation", case_name, end - start)
                current_shape=result
                buf=io.BytesIO(); BinTools.Write_s(result,buf)
                content=buf.getvalue(); assert content
                current_hash=hashlib.sha256(content).hexdigest()
                (output / ("validated-brep-"+case_name+".bin")).write_bytes(content)
                print("BREP",case_name,current_hash,len(content),file=sys.stderr,flush=True)
                return result
        return Adapter()
    return construct

def timed_case(root, row, native_samples, operands):
    global start_case, after_operation, case_name,current_shape,current_hash
    case_name = row["file"]
    after_operation = None
    start_case = time.perf_counter_ns()
    out = run_case_orig(root, row, native_samples, operands)
    end = time.perf_counter_ns()
    assert after_operation is not None
    buf=io.BytesIO(); BinTools.Write_s(current_shape,buf)
    assert hashlib.sha256(buf.getvalue()).hexdigest()==current_hash,"post-validation B-rep changed"
    record("validation_export", case_name, end - after_operation)
    record("full_case_excluding_operand_setup", case_name, end - start_case)
    return out

m.read = timed_read
m.run_case = timed_case
m.OPERATIONS = {k:make_timed(v) for k,v in m.OPERATIONS.items()}
m.main()
