#!/usr/bin/env python3
"""Reproduce scoped Class-A/exchange correctness with stock OCP + independent math.
No native build, no performance comparison, no WX-K100 metric mutation.
All output lives in a new explicitly supplied directory, not the source tree.
"""
import argparse,hashlib,json,os,shutil,subprocess,sys
from importlib.metadata import version
from pathlib import Path
HERE=Path(__file__).resolve().parent
GROUPS={
 "panel-stock":"panel_stock.py",
 "panel-same-law":"panel_same_law.py",
 "top001":"top001_stock.py",
 "cont001":"cont001.py",
 "exchange001":"exchange001.py",
 "exchange002":"exchange002.py",
 "exchange003-004":"exchange_solid.py",
 "exchange005-007":"pcurve_compare.py",
 "mix001-non-equivalent":"mixed_compare.py",
}
PINNED={"cadquery-ocp":"7.8.1.1.post1","numpy":"2.3.5","vtk":"9.3.1"}
def sha(x):return hashlib.sha256(x).hexdigest()
def git_read(repo,*args):
 return subprocess.run(["git","--no-optional-locks","-C",str(repo),*args],capture_output=True)
def fixture_readbacks(repo,declared):
 assert len(declared["files"])==17,"frozen source roster mismatch"
 fixtures={}
 for name,h in declared["files"].items():
  b=(repo/name).read_bytes();assert sha(b)==h,f"frozen source mismatch: {name}";fixtures[name]=b
 return fixtures
def permitted_status(repo,raw):
 # Only exact additive lab source files absent from HEAD can be dirty.
 # Never silently claim a clean native checkout if unrelated files changed.
 allowed={str(Path("tools/occt_class_a_exchange_lab")/p.name) for p in HERE.iterdir() if p.is_file() and p.suffix in (".py",".md",".json",".txt")}
 records=[];seen=set()
 for record in raw.split(b"\0"):
  if not record:continue
  assert len(record)>=4 and record[2:3]==b" ","malformed git status"
  status=record[:2].decode("ascii");name=os.fsdecode(record[3:])
  assert status in ("??","A ","AM"),f"unpermitted checkout change: {status} {name}"
  assert name in allowed,f"unpermitted checkout change: {status} {name}"
  assert name not in seen,f"duplicate status path: {name}";seen.add(name)
  absent=git_read(repo,"ls-tree","-z","HEAD","--",name)
  assert absent.returncode==0 and not absent.stdout,f"not an additive source path: {name}"
  assert sha((repo/name).read_bytes())==sha((HERE/Path(name).name).read_bytes()),f"lab overlay bytes differ: {name}"
  records.append({"status":status,"path":name})
 return records
def source_provenance(repo,declared):
 base=declared["base"]
 base_tree=declared["tree"]
 readback=dict(kind="fixture_readback_hashes_only",verified_fixture_count=len(declared["files"]),benchmark_checkout_verified=False,git_head=None,git_tree=None,base_ancestry=None,git_status=None)
 try:root=git_read(repo,"rev-parse","--show-toplevel")
 except FileNotFoundError:
  assert not (repo/".git").exists(),"git unavailable for checkout verification"
  return dict(readback,reason="git executable unavailable; source readbacks only")
 if root.returncode:
  assert not (repo/".git").exists(),"git checkout present but cannot verify root"
  return dict(readback,reason="no git checkout at source root; source readbacks only")
 if Path(os.fsdecode(root.stdout.strip())).resolve()!=repo:
  return dict(readback,reason="source directory is not git worktree root; source readbacks only")
 def rev(spec):
  q=git_read(repo,"rev-parse","--verify",spec)
  assert q.returncode==0,f"cannot verify git {spec}"
  return q.stdout.decode().strip()
 head,tree=rev("HEAD"),rev("HEAD^{tree}")
 base_available=git_read(repo,"cat-file","-e",base+"^{commit}").returncode==0
 if base_available:
  assert rev(base+"^{tree}")==base_tree,"exact reference tree mismatch"
  ancestry=git_read(repo,"merge-base","--is-ancestor",base,"HEAD")
  assert ancestry.returncode==0,"checkout is not a proven descendant of original accepted commit"
  ancestor=True
 else:ancestor=None
 status=git_read(repo,"status","--porcelain=v1","-z","--untracked-files=all","--ignore-submodules=none")
 assert status.returncode==0,"cannot verify checkout cleanliness"
 changes=permitted_status(repo,status.stdout)
 if head==base:assert tree==base_tree,"exact accepted checkout tree mismatch"
 return dict(readback,kind=(("exact_base_checkout_with_permitted_lab_overlay" if changes else "exact_base_checkout") if head==base else "descendant_checkout_with_frozen_inputs") if ancestor else "git_checkout_ancestry_unverified_fixture_readbacks_only",
             git_head=head,git_tree=tree,base_ancestry=ancestor,git_status={"clean":not changes,"only_permitted_additive_lab_changes":True,"changes":changes,"scope":"tracked and nonignored untracked files"},
             benchmark_checkout_verified=bool(ancestor and head==base and tree==base_tree and not changes),
             reason="frozen source hashes plus git identity and cleanliness checks; descendant or additive checkout is not the exact historical benchmark run")
def main():
 if not __debug__:raise SystemExit("assertions must be enabled")
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument("--repo",type=Path,default=HERE.parents[1])
 p.add_argument("--out",type=Path,required=True,help="new empty/nonexistent output directory outside checkout")
 p.add_argument("--group",action="append",choices=GROUPS,help="repeat; default all except explicitly non-equivalent MIX001")
 a=p.parse_args();repo=a.repo.resolve();out=a.out.resolve()
 assert not out.is_relative_to(repo),"output must be outside source checkout"
 if out.exists():assert out.is_dir() and not any(out.iterdir()),"refuse to overwrite output"
 declared=json.loads((HERE/"frozen-inputs.json").read_text())
 fixtures=fixture_readbacks(repo,declared)
 provenance=source_provenance(repo,declared)
 actual={k:version(k) for k in PINNED};assert actual==PINNED,(actual,PINNED)
 from OCP import __version__ as ocp
 assert ocp=="7.8.1.1"
 out.mkdir(parents=True,exist_ok=True)
 for name in GROUPS.values():shutil.copy2(HERE/name,out/name)
 (out/"step").mkdir()
 # Exact original literal bytes: no substitute fixture or native export claim.
 for n,name in ((5,"wx_k100_step_rational_pcurve"),(6,"wx_k100_step_multispan_pcurve")):
  t=fixtures[f"examples/{name}.rs"];start=t.index(b"ISO-10303-21;HEADER")
  end=t.index(b"END-ISO-10303-21;",start)+len(b"END-ISO-10303-21;")
  (out/f"ex00{n}.stp").write_bytes(t[start:end])
 (out/"ex007.stp").write_bytes(fixtures["tests/fixtures/mixed_shell.stp"])
 groups=a.group or [g for g in GROUPS if g!="mix001-non-equivalent"]
 manifest=dict(base=declared["base"],source_provenance=provenance,source_rechecked_after_run=False,frozen_source_hashes=declared["files"],pinned=actual,ocp=ocp,groups={},scope="correctness diagnostics; neither timing nor formal score")
 for group in groups:
  log=out/f"{group}.log";cmd=[sys.executable,str(out/GROUPS[group])]
  with log.open("wb") as f:r=subprocess.run(cmd,cwd=out,stdout=f,stderr=subprocess.STDOUT,env={**os.environ,"PYTHONDONTWRITEBYTECODE":"1","PYTHONOPTIMIZE":"0"})
  manifest["groups"][group]={"process_exit":r.returncode,"log_sha256":sha(log.read_bytes()),"meaning":"diagnostic execution only; read category/scope and raw results, not formal PASS"}
  (out/"run-manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
  if r.returncode:raise SystemExit(f"{group}: exit {r.returncode}; see {log}")
 fixture_readbacks(repo,declared)
 assert source_provenance(repo,declared)==provenance,"source checkout changed during replay"
 manifest["source_rechecked_after_run"]=True
 manifest["output_sha256"]={str(f.relative_to(out)):sha(f.read_bytes()) for f in sorted(out.rglob("*")) if f.is_file() and f.name!="run-manifest.json"}
 (out/"run-manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
 print("Executed groups:",", ".join(groups),"; scoped evidence only")
if __name__=="__main__":main()
