"""Independent OCCT 7.8.1.1 STEP presentation evidence; no kernel runtime link."""
import argparse
import json
import re
import OCP
from pathlib import Path
from OCP.XCAFDoc import XCAFDoc_DocumentTool, XCAFDoc_ColorGen, XCAFDoc_ColorSurf
from OCP.STEPCAFControl import STEPCAFControl_Reader, STEPCAFControl_Writer
from OCP.TDocStd import TDocStd_Document
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDF import TDF_LabelSequence,TDF_Label
from OCP.Quantity import Quantity_Color, Quantity_TOC_RGB, Quantity_TOC_sRGB
from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID, TopAbs_EDGE, TopAbs_VERTEX
from OCP.TopExp import TopExp_Explorer, TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.Interface import Interface_Static
from OCP.IFSelect import IFSelect_RetDone

def doc():
    d=TDocStd_Document(TCollection_ExtendedString("XmlXCAF"))
    return d,XCAFDoc_DocumentTool.ShapeTool_s(d.Main()),XCAFDoc_DocumentTool.ColorTool_s(d.Main()),XCAFDoc_DocumentTool.LayerTool_s(d.Main())

def shapes(s,k):
    e=TopExp_Explorer(s,k)
    while e.More():
        yield e.Current();e.Next()

def colors(c,s):
    out={}
    for name,t in [('gen',XCAFDoc_ColorGen),('surf',XCAFDoc_ColorSurf)]:
        rgb=Quantity_Color()
        if c.GetColor(s,t,rgb):
            out[name]={'linear':list(rgb.Values(Quantity_TOC_RGB)),'srgb':list(rgb.Values(Quantity_TOC_sRGB))}
    return out

def layers(l,s):
    if s.IsNull(): return []
    seq=TDF_LabelSequence();l.GetLayers(s,seq)
    out=[]
    for i in range(1,seq.Length()+1):
        n=TCollection_ExtendedString(); assert l.GetLayer(seq.Value(i),n);out.append(n.ToExtString())
    return sorted(out)

def topo(s):
    r=[]
    for kind in [TopAbs_SOLID,TopAbs_FACE,TopAbs_EDGE,TopAbs_VERTEX]:
        m=TopTools_IndexedMapOfShape();TopExp.MapShapes_s(s,kind,m);r.append(m.Extent())
    return r

def read(path):
    d,st,ct,lt=doc()
    reader=STEPCAFControl_Reader();reader.SetColorMode(True);reader.SetLayerMode(True)
    assert reader.ReadFile(str(path))==IFSelect_RetDone
    assert reader.Transfer(d)
    seq=TDF_LabelSequence();st.GetFreeShapes(seq)
    out=[]
    for i in range(1,seq.Length()+1):
        s=st.GetShape_s(seq.Value(i))
        p=GProp_GProps();BRepGProp.VolumeProperties_s(s,p,1e-10)
        a=GProp_GProps();BRepGProp.SurfaceProperties_s(s,a,1e-10)
        fs=[]
        for f in shapes(s,TopAbs_FACE):
            x=GProp_GProps();BRepGProp.SurfaceProperties_s(f,x,1e-10)
            center=x.CentreOfMass()
            sub=TDF_Label();st.FindSubShape(seq.Value(i),f,sub)
            fs.append(dict(center=[center.X(),center.Y(),center.Z()],colors=colors(ct,f),layers=layers(lt,sub)))
        out.append(dict(topology=topo(s),valid=BRepCheck_Analyzer(s).IsValid(),volume=p.Mass(),area=a.Mass(),colors=colors(ct,s),layers=layers(lt,seq.Value(i)),faces=fs))
    return out

def write(schema,path):
    d,st,ct,lt=doc()
    s=BRepPrimAPI_MakeBox(20.,12.,7.).Shape();label=st.AddShape(s,False)
    faces=list(shapes(s,TopAbs_FACE))
    f0=st.AddSubShape(label,faces[0]); f1=st.AddSubShape(label,faces[1])
    ct.SetColor(label,Quantity_Color(.72,.74,.78,Quantity_TOC_sRGB),XCAFDoc_ColorSurf)
    ct.SetColor(f0,Quantity_Color(.85,.12,.15,Quantity_TOC_sRGB),XCAFDoc_ColorSurf)
    ct.SetColor(f1,Quantity_Color(.18,.20,.24,Quantity_TOC_sRGB),XCAFDoc_ColorSurf)
    lt.SetLayer(label,TCollection_ExtendedString("BODY"))
    lt.SetLayer(f0,TCollection_ExtendedString("EXTERIOR"))
    from OCP.STEPCAFControl import STEPCAFControl_Controller
    STEPCAFControl_Controller.Init_s()
    assert Interface_Static.SetCVal_s("write.step.schema",schema)
    w=STEPCAFControl_Writer();w.SetColorMode(True);w.SetLayerMode(True)
    from OCP.StepData import StepData_ConfParameters
    p=StepData_ConfParameters();p.InitFromStatic(); print("schema control",Interface_Static.CVal_s("write.step.schema"))
    assert w.Transfer(d,p)
    assert w.Write(str(path))==IFSelect_RetDone


def verify_case(path, native=False):
    data = read(path)
    assert len(data) == 1, data
    d = data[0]
    assert d["valid"] and d["topology"] == [1,6,12,8], d
    def check_color(obj, rgb):
        actual = obj["colors"]["surf"]["srgb"]
        assert max(abs(a-b) for a,b in zip(actual,rgb)) < 2e-8, (actual,rgb)
    check_color(d,[.72,.74,.78])
    faces=d["faces"]
    if native:
        low=min(faces,key=lambda f:f["center"][2])
        high=max(faces,key=lambda f:f["center"][2])
        walls=[f for f in faces if f is not low and f is not high]
        assert d["layers"]==["BODY_IN_WHITE"]
        assert high["layers"]==["CLASS_A_EXTERIOR"]
        assert low["layers"]==[]
        assert len(walls)==4 and all(w["layers"]==["BODY_IN_WHITE"] and not w["colors"] for w in walls)
        check_color(high,[.85,.12,.15]);check_color(low,[.18,.20,.24])
    else:
        f0=min(faces,key=lambda f:f["center"][0])
        f1=max(faces,key=lambda f:f["center"][0])
        assert d["layers"]==["BODY"]
        assert f0["layers"]==["EXTERIOR"] and f1["layers"]==[]
        check_color(f0,[.85,.12,.15]);check_color(f1,[.18,.20,.24])
        assert abs(d["volume"]-1680)<1e-8 and abs(d["area"]-928)<1e-8
    return d

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--native",type=Path)
    parser.add_argument("--native-log",type=Path,help="native source mass properties from the Rust test")
    parser.add_argument("--generate",type=Path,help="generate independent AP214/AP242 analytic box files")
    args=parser.parse_args()
    if args.generate:
        args.generate.mkdir(parents=True,exist_ok=True)
        for schema in ["AP214IS","AP242DIS"]:
            p=args.generate/f"{schema}.step"
            write(schema,p)
            verify_case(p)
    else:
        assert args.native
        report={"occt_version":OCP.__version__,"native_export":verify_case(args.native,True),
                "external_ap214":verify_case(Path("fixtures/occt-xde-presentation-ap214.step")),
                "external_ap242":verify_case(Path("fixtures/occt-xde-presentation-ap242.step"))}
        if args.native_log:
            match = re.search(r"native mass V=([0-9.]+) A=([0-9.]+)", args.native_log.read_text())
            assert match, "missing native mass evidence"
            volume, area = map(float, match.groups())
            actual = report["native_export"]
            vg, ag = abs(volume-actual["volume"]), abs(area-actual["area"])
            report["native_source_mass"] = {"volume_mm3":volume,"area_mm2":area,
                                            "volume_gap_mm3":vg,"area_gap_mm2":ag}
            assert vg <= 1e-5 and ag <= 1e-4, report["native_source_mass"]
        print(json.dumps(report,indent=2,allow_nan=False))
