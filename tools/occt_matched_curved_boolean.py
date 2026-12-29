"""Actual matched OCCT curved Boolean modeling, separate from STEP readback.

Same original WITNESS X operand STEP files feed the external Boolean.
The native result is a separately imported comparison shape, never used
as an operand by the independent reference operation.
"""
import csv
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import OCP
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.BRepTools import BRepTools
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader, STEPControl_Writer, STEPControl_AsIs
from OCP.TopAbs import TopAbs_IN, TopAbs_OUT, TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt, gp_Pnt2d
from occt_graph_slab_reference import diagnostics, point_gap, shapes

GAP_MM = 0.001
REL_VOL = 1e-9
CLASS_TOL = 1e-7
KINDS = (TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX)
OPERATIONS = {"union": BRepAlgoAPI_Fuse, "intersection": BRepAlgoAPI_Common, "difference": BRepAlgoAPI_Cut}


def inspect(shape):
    if shape.IsNull():
        raise ValueError("null shape")
    topology = [shapes(shape, k) for k in KINDS]
    inventory = list(map(len, topology))
    valid = bool(BRepCheck_Analyzer(shape).IsValid())
    closed = len(topology[1]) == 1 and bool(BRep_Tool.IsClosed_s(topology[1][0]))
    props = GProp_GProps()
    error = BRepGProp.VolumeProperties_s(shape, props, 1e-10, True, False)
    volume = props.Mass()
    if inventory[:2] != [1, 1] or not valid or not closed or not math.isfinite(volume) or volume <= 0 or not math.isfinite(error):
        raise ValueError(f"not a closed positive valid body: inventory={inventory}, valid={valid}, closed={closed}, volume={volume}")
    return dict(inventory=inventory, valid=valid, closed=closed, volume_mm3=volume,
                integration_error=error), topology


def read(root, name):
    reader = STEPControl_Reader()
    if reader.ReadFile(str(root / name)) != IFSelect_RetDone:
        raise ValueError(f"STEP input read failed: {name}")
    load = diagnostics(reader, "PrintCheckLoad")
    if not reader.TransferRoots():
        raise ValueError(f"STEP input transfer failed: {name}")
    transfer = diagnostics(reader, "PrintCheckTransfer")
    shape = reader.OneShape()
    report, topology = inspect(shape)
    report.update(load_diagnostics=load, transfer_diagnostics=transfer)
    if load or transfer:
        raise ValueError(f"STEP read diagnostics for {name}: {load}:{transfer}")
    return shape, report, topology


def gap_to_faces(point, faces):
    # A vertex inside the opposing solid could report zero to the solid
    # itself; require distance to its actual trimmed boundary faces instead.
    return min(point_gap(point, face) for face in faces)


def reference_stations(faces):
    groups = []
    for raw in faces:
        face = TopoDS.Face_s(raw)
        uv = BRepTools.UVBounds_s(face)
        if not all(map(math.isfinite, uv)) or uv[0] >= uv[1] or uv[2] >= uv[3]:
            raise ValueError("invalid actual OCCT trimmed-face parameter bounds")
        support = BRepAdaptor_Surface(face)
        group = []
        for i, j in itertools.product(range(7), repeat=2):
            u = uv[0] + (uv[1]-uv[0])*(i+0.41)/7
            v = uv[2] + (uv[3]-uv[2])*(j+0.63)/7
            classifier = BRepClass_FaceClassifier(face, gp_Pnt2d(u, v), CLASS_TOL)
            if classifier.State() != TopAbs_IN:
                continue
            p = support.Value(u, v)
            q = (p.X(), p.Y(), p.Z())
            if not all(map(math.isfinite, q)):
                raise ValueError("nonfinite OCCT actual trimmed-face station")
            group.append(q)
        if len(group) < 8:
            raise ValueError("insufficient admitted actual OCCT face stations")
        groups.append(group)
    return groups


def independent_classification(row, native_solid, ref_solid, a_solid, b_solid):
    axes = [int(row[k]) for k in ("world_x", "world_y", "world_z")]
    axis = int(row["axis"])
    op = row["operation"]
    records = []
    # This independent expression follows the analytic source definition:
    # curved lower z = along^2/8; top A/B = lower + 2 +/- (cross-1)/2.
    # The grid includes interior, exterior, opposite sides of the section,
    # and points above/below both exact curved source surfaces.
    for x, y, dh in itertools.product((-0.31, 0.23, 0.79, 1.21, 1.77, 2.27),
                                       (-0.31, 0.23, 0.79, 1.21, 1.77, 2.27),
                                       (-0.3, 0.25, 1.25, 1.65, 1.9, 2.03, 2.25, 2.7)):
        cross, along = (x, y) if axis == 0 else (y, x)
        low = along*along/8
        za, zb = 2+(cross-1)/2, 2-(cross-1)/2
        if min(abs(dh), abs(dh-za), abs(dh-zb)) <= 0.02:
            continue
        footprint = 0 < x < 2 and 0 < y < 2
        inside_a = footprint and 0 < dh < za
        inside_b = footprint and 0 < dh < zb
        expected = {"union": inside_a or inside_b, "intersection": inside_a and inside_b,
                    "difference": inside_a and not inside_b}[op]
        world = [0., 0., 0.]
        for k, q in zip(axes, (x, y, low+dh)):
            world[k] = q
        def inside(solid):
            state = BRepClass3d_SolidClassifier(TopoDS.Solid_s(solid), gp_Pnt(*world), CLASS_TOL).State()
            if state not in (TopAbs_IN, TopAbs_OUT):
                raise ValueError(f"off-boundary analytic point hit ambiguous OCCT classification: {world}")
            return state == TopAbs_IN
        observed = [inside(a_solid), inside(b_solid), inside(native_solid), inside(ref_solid)]
        if observed != [inside_a, inside_b, expected, expected]:
            raise ValueError(f"analytic classification mismatch {op}: {world}, actual {observed}")
        records.append(expected)
    if not records or not any(records) or all(records):
        raise ValueError("missing inside/outside analytic coverage")
    return dict(stations=len(records), inside=sum(records), outside=len(records)-sum(records))


def run_case(root, row, native_samples, operands):
    a, a_report, a_top = operands[row["operand_a"]]
    b, b_report, b_top = operands[row["operand_b"]]
    native, native_report, native_top = read(root, row["file"])
    expected_inventory = [1, 1, *[int(row[k]) for k in ("native_faces", "native_edges", "native_vertices")]]
    if native_report["inventory"] != expected_inventory:
        raise ValueError("native output STEP failed to retain original inventory")
    exact, lo, hi = [float(row[k]) for k in ("analytic_volume_mm3", "volume_min_mm3", "volume_max_mm3")]
    if not 0 < lo <= exact <= hi:
        raise ValueError("native output original analytic volume interval failed")
    if abs(a_report["volume_mm3"]-8.) > REL_VOL*8 or abs(b_report["volume_mm3"]-8.) > REL_VOL*8:
        raise ValueError("actual imported curved operand volumes differ from independent analytic 8 mm³")
    # ACTUAL independent curved Boolean, using only the original A/B STEP
    # input shapes; no native result is passed into the reference operation.
    algorithm = OPERATIONS[row["operation"]](a, b)
    if not algorithm.IsDone():
        raise ValueError("actual independent OCCT Boolean failed")
    reference = algorithm.Shape()
    ref_report, ref_top = inspect(reference)
    native_error = abs(native_report["volume_mm3"]-exact)
    ref_error = abs(ref_report["volume_mm3"]-exact)
    if max(native_error, ref_error) / exact > REL_VOL:
        raise ValueError(f"analytic volume mismatch: native={native_error}, OCCT={ref_error}")
    if len(native_samples) != expected_inventory[2]:
        raise ValueError("missing original native face station groups")
    ng = [list(g.values()) for g in native_samples.values()]
    if any(len(g) < 8 for g in ng):
        raise ValueError("too few original native stations")
    rg = reference_stations(ref_top[2])
    forward = max(gap_to_faces(p, ref_top[2]) for group in ng for p in group)
    reverse = max(gap_to_faces(p, native_top[2]) for group in rg for p in group)
    if max(forward, reverse) > GAP_MM:
        raise ValueError(f"bidirectional actual trimmed-boundary gap {forward}, {reverse}")
    classification = independent_classification(row, native_top[0][0], ref_top[0][0], a_top[0][0], b_top[0][0])
    # Preserve actual external operation result as an independent output
    # artifact; comparisons above used the in-memory Boolean B-rep, not
    # this subsequent STEP writer or another import.
    reference_file = "occt-" + row["file"]
    writer = STEPControl_Writer()
    if (writer.Transfer(reference, STEPControl_AsIs) != IFSelect_RetDone
            or writer.Write(str(root / reference_file)) != IFSelect_RetDone):
        raise ValueError("could not preserve actual external Boolean result STEP")
    reference_stations_file = "occt-" + row["file"].replace(".stp", "-stations.csv")
    with (root / reference_stations_file).open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["face", "station", "x", "y", "z"])
        for face, group in enumerate(rg):
            for i, p in enumerate(group):
                writer.writerow([face, i, *p])
    return dict(file=row["file"], axis=int(row["axis"]), operation=row["operation"],
                reference_file=reference_file, reference_stations_file=reference_stations_file,
                operand_a=row["operand_a"], operand_b=row["operand_b"], native=native_report,
                reference=ref_report, analytic_volume_mm3=exact,
                native_volume_error_mm3=native_error, reference_volume_error_mm3=ref_error,
                native_to_reference_gap_mm=forward, reference_to_native_gap_mm=reverse,
                native_stations=sum(map(len, ng)), reference_stations=sum(map(len, rg)),
                native_stations_per_face=list(map(len, ng)), reference_stations_per_face=list(map(len, rg)),
                analytic_classification=classification)


def main():
    root = Path(sys.argv[1])
    with (root / "manifest.csv").open() as f:
        manifest = list(csv.DictReader(f))
    groups = defaultdict(lambda: defaultdict(dict))
    with (root / "native-samples.csv").open() as f:
        for r in csv.DictReader(f):
            s = groups[r["file"]][r["face"]]
            i = int(r["station"])
            p = tuple(float(r[k]) for k in ("x", "y", "z"))
            if i in s or not all(map(math.isfinite, p)):
                raise ValueError("duplicate/nonfinite original source station")
            s[i] = p
    if (len(manifest) != 6 or {(int(r["axis"]), r["operation"]) for r in manifest}
            != set(itertools.product((0,1), OPERATIONS)) or set(groups) != {r["file"] for r in manifest}):
        raise ValueError("incomplete six-case actual Boolean manifest")
    for by_face in groups.values():
        for samples in by_face.values():
            if set(samples) != set(range(len(samples))):
                raise ValueError("noncontiguous actual source station inventory")
    names = {r[k] for r in manifest for k in ("operand_a","operand_b")}
    if len(names) != 4:
        raise ValueError("expected four original native operand files")
    operands = {name: read(root, name) for name in sorted(names)}
    results = []
    for row in manifest:
        try:
            results.append(run_case(root, row, groups[row["file"]], operands))
        except Exception as exc:
            results.append(dict(file=row["file"], operation=row["operation"], error=str(exc)))
    ok = [r for r in results if "error" not in r]
    reference_outputs = {r[k] for r in ok for k in ("reference_file", "reference_stations_file")}
    hashes = {name: hashlib.sha256((root/name).read_bytes()).hexdigest()
              for name in sorted(names | set(groups) | reference_outputs | {"manifest.csv","native-samples.csv"})}
    summary = dict(version=OCP.__version__, cases=len(results), accepted=len(ok), actual_independent_operations_passed=len(ok),
                   source_stations=sum(r["native_stations"] for r in ok), reverse_stations=sum(r["reference_stations"] for r in ok),
                   analytic_classification_stations=sum(r["analytic_classification"]["stations"] for r in ok),
                   max_forward_gap_mm=max((r["native_to_reference_gap_mm"] for r in ok), default=None),
                   max_reverse_gap_mm=max((r["reference_to_native_gap_mm"] for r in ok), default=None),
                   max_native_volume_error_mm3=max((r["native_volume_error_mm3"] for r in ok), default=None),
                   max_reference_volume_error_mm3=max((r["reference_volume_error_mm3"] for r in ok), default=None))
    report = dict(summary=summary, operand_readback={name: o[1] for name,o in operands.items()},
                  cases=results, input_output_sha256=hashes)
    (root/"occt-matched-curved-boolean-results.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(summary, indent=2))
    if len(ok) != len(manifest):
        raise SystemExit(json.dumps([r for r in results if "error" in r], indent=2))
    print("MATCHED-CURVED-BOOLEAN-OCCT001 PASS")


if __name__ == "__main__":
    main()
