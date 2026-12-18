"""Run and evaluate the declared native 2Q3Z five-seed benchmark."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
import time
import tomllib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule, RDKitMolCreate

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/common"))
from path_privacy import redact_paths
sys.path.insert(0, str(ROOT / "scripts/docking"))
from peptide_geometry import rotatable_amides


def save_json(path, value):
    path.write_text(redact_paths(json.dumps(value, indent=2)) + "\n")


def symmetry_rmsd(first, second, permutations, ligand_indices):
    """Symmetry correction only: never translate or rotate either pose."""
    differences = first[permutations[:, ligand_indices]] - second[ligand_indices]
    return float(np.sqrt(np.mean(np.sum(differences*differences,axis=2),axis=1)).min())


def analysis_context(preparation_dir, settings):
    native = Chem.SDMolSupplier(str(preparation_dir / "native_adduct_bound.sdf"), removeHs=False)[0]
    start = Chem.SDMolSupplier(str(preparation_dir / "native_adduct_start.sdf"), removeHs=False)[0]
    if native is None or start is None: raise ValueError("Missing valid native adduct SDF")
    native = Chem.RemoveHs(native); start = Chem.RemoveHs(start)
    with (preparation_dir / "native_atom_mapping.csv").open() as handle:
        mapping = list(csv.DictReader(handle))
    ligand_indices = np.array([int(row["rdkit_index"]) for row in mapping if row["role"] == "ligand"])
    if len(ligand_indices) != settings["ligand_heavy_atoms"]:
        raise ValueError("Native ligand atom mapping does not match the declared metric")
    matches = native.GetSubstructMatches(native, uniquify=False, useChirality=True, maxMatches=10001)
    if not matches or len(matches) == 10001: raise ValueError("Ambiguous/truncated symmetry mapping")
    indices = {(row["chain"],int(row["resno"]),row["atom_name"]):int(row["rdkit_index"]) for row in mapping}
    from rdkit.Chem.rdMolTransforms import GetDihedralDeg
    peptide_ids=[]
    for carbon,oxygen,nitrogen in native.GetSubstructMatches(Chem.MolFromSmarts('[#6](=[#8])-[#7]')):
        left=next((a.GetIdx() for a in native.GetAtomWithIdx(carbon).GetNeighbors() if a.GetIdx() not in (oxygen,nitrogen)),None)
        right=next((a.GetIdx() for a in native.GetAtomWithIdx(nitrogen).GetNeighbors() if a.GetIdx()!=carbon),None)
        if left is not None and right is not None:peptide_ids.append([left,carbon,nitrogen,right])
    anchor_indices={row['atom_name']:int(row['rdkit_index']) for row in mapping if row['role']!='ligand'}
    sulfur=anchor_indices['SG'];ligand_set=set(ligand_indices)
    linked=[a.GetIdx() for a in native.GetAtomWithIdx(sulfur).GetNeighbors() if a.GetIdx() in ligand_set]
    if len(linked)!=1:raise ValueError('Expected exactly one covalent sulfur-to-ligand bond')
    stereocenters=Chem.FindMolChiralCenters(native,includeUnassigned=True)
    if any(code=='?' for _,code in stereocenters):raise ValueError('Native product stereochemistry is unspecified')
    manifest_path=preparation_dir/'preparation.json'
    target=json.loads(manifest_path.read_text()).get('target',preparation_dir.name) if manifest_path.exists() else preparation_dir.name
    return {'target':target,'peptide_ids':peptide_ids,
        'fixed_amides':not rotatable_amides(preparation_dir/'adduct_flex.pdbqt'),
        'start_omega':[GetDihedralDeg(start.GetConformer(),*ids) for ids in peptide_ids],
        'native':native,'reference':native.GetConformer().GetPositions(),
        'ligand_indices':ligand_indices,'permutations':np.array(matches,dtype=int),
        'anchors':[anchor_indices['CA'],anchor_indices['CB']],
        'sg':sulfur,'ce':linked[0],
        'chiral_centers':[i for i,code in stereocenters],
        'chiral_expected':{i:code for i,code in stereocenters},
        'start_bond_length':float(np.linalg.norm(start.GetConformer().GetPositions()[sulfur]-start.GetConformer().GetPositions()[linked[0]]))}



def rank_distinct_poses(coordinates, energies, context, cutoff):
    ranked = sorted(range(len(energies)),key=lambda i:(energies[i],i))
    representatives = []
    for i in ranked:
        if all(symmetry_rmsd(coordinates[i],coordinates[j],context["permutations"],context["ligand_indices"])
               >= cutoff for j in representatives):
            representatives.append(i)
    return ranked,representatives


def verify_benchmark_inputs(state):
    # The preparation manifest gains benchmark-history fields after execution;
    # every actual coordinate, mapping, grid, and engine input must stay identical.
    mutable_manifest = state["configuration"]["preparation_dir"] + "/preparation.json"
    for name,expected in state["input_sha256"].items():
        if name == mutable_manifest: continue
        actual = hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
        if actual != expected: raise ValueError("Benchmark input changed: " + name)


def analyze_seed(seed, dlg_path, context, settings, pose_dir):
    parsed = PDBQTMolecule.from_file(str(dlg_path), is_dlg=True)
    reconstructed = RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)
    if len(reconstructed) != 1 or reconstructed[0] is None:
        raise ValueError("Expected exactly one reconstructed tethered adduct")
    molecule = Chem.RemoveHs(reconstructed[0])
    match = molecule.GetSubstructMatch(context["native"], useChirality=True)
    if len(match) != context["native"].GetNumAtoms() or molecule.GetNumAtoms() != len(match):
        raise ValueError("Docked chemical graph differs from the prepared native adduct")
    energies = parsed._pose_data["free_energies"]
    conformers = list(molecule.GetConformers())
    if len(energies) != len(conformers) or not conformers:
        raise ValueError("Docking poses and reported energies do not correspond")
    coordinates = []
    rows = []
    for i, (conformer, energy) in enumerate(zip(conformers,energies)):
        coords = conformer.GetPositions()[list(match)]
        if not np.isfinite(coords).all() or not math.isfinite(float(energy)):
            raise ValueError("Non-finite docked coordinates or energy")
        if max(np.linalg.norm(coords[a]-context["reference"][a]) for a in context["anchors"]) > 0.01:
            raise ValueError("The fixed Cys277 CA/CB anchors moved")
        bond_length = float(np.linalg.norm(coords[context["sg"]]-coords[context["ce"]]))
        if abs(bond_length-context["start_bond_length"]) > 0.03:
            raise ValueError("Docking changed the covalent thioether bond geometry")
        geometry = Chem.Mol(molecule)
        Chem.AssignStereochemistryFrom3D(geometry, confId=conformer.GetId(), replaceExistingTags=True)
        if any(geometry.GetAtomWithIdx(match[index]).GetProp("_CIPCode") != context["chiral_expected"][index]
               for index in context["chiral_centers"]):
            raise ValueError("Docking changed native inhibitor stereochemistry")
        if context["fixed_amides"]:
            from rdkit.Chem.rdMolTransforms import GetDihedralDeg
            angles = [GetDihedralDeg(conformer, *[match[index] for index in ids]) for ids in context["peptide_ids"]]
            if any(abs((angle-start+180)%360-180) > 1.0 for angle,start in zip(angles,context["start_omega"])):
                raise ValueError("Docking changed a rigid peptide bond dihedral")
        rmsd = symmetry_rmsd(coords,context["reference"],context["permutations"],context["ligand_indices"])
        coordinates.append(coords)
        rows.append({"seed":seed,"pose_index":i+1,"docking_score_kcal_mol":float(energy),
            "ligand_rmsd_angstrom":rmsd,"distinct_rank":"","within_2A":rmsd <= settings["rmsd_threshold_angstrom"]})
    ranked,representatives = rank_distinct_poses(coordinates,
        [row["docking_score_kcal_mol"] for row in rows],context,settings["distinct_pose_rmsd_angstrom"])
    for rank,index in enumerate(representatives,start=1): rows[index]["distinct_rank"] = rank
    chosen = representatives[:settings["top_poses"]]
    writer = Chem.SDWriter(str(pose_dir / f"seed_{seed}_top5.sdf"))
    for rank, i in enumerate(chosen,start=1):
        pose = Chem.Mol(context["native"])
        pose.RemoveAllConformers()
        conf = Chem.Conformer(pose.GetNumAtoms())
        for index,position in enumerate(coordinates[i]): conf.SetAtomPosition(index,position)
        pose.AddConformer(conf)
        pose.SetProp("_Name",f"{context['target']} seed {seed} distinct rank {rank}")
        for key,value in rows[i].items(): pose.SetProp(key,str(value))
        writer.write(pose)
    writer.close()
    best_top = min(rows[i]["ligand_rmsd_angstrom"] for i in chosen)
    summary = {"seed":seed,"poses":len(rows),"distinct_poses":len(representatives),
        "top_ranked_rmsd_angstrom":rows[ranked[0]]["ligand_rmsd_angstrom"],
        "best_top5_rmsd_angstrom":best_top,
        "best_any_pose_rmsd_angstrom":min(row["ligand_rmsd_angstrom"] for row in rows),
        "passed":best_top <= settings["rmsd_threshold_angstrom"],"error":""}
    return rows,summary


def write_csv(path, rows):
    if not rows: return
    with path.open("w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def evaluate(directory, state):
    verify_benchmark_inputs(state)
    config=state["configuration"]
    prep=ROOT / config["preparation_dir"]
    context=analysis_context(prep,config["evaluation"])
    (directory/"poses").mkdir(exist_ok=True)
    all_rows=[]; summaries=[]
    for seed in config["seeds"]:
        execution=next(row for row in state["executions"] if row["seed"]==seed)
        try:
            if execution["exit_code"] != 0: raise ValueError(execution.get("error","Docking execution failed"))
            rows,summary=analyze_seed(seed,directory/"raw"/f"seed_{seed}.dlg",context,config["evaluation"],directory/"poses")
            all_rows.extend(rows)
        except Exception as error:
            summary={"seed":seed,"poses":0,"distinct_poses":0,"top_ranked_rmsd_angstrom":"",
                "best_top5_rmsd_angstrom":"","best_any_pose_rmsd_angstrom":"","passed":False,
                "error":redact_paths(type(error).__name__+": "+str(error))}
        summaries.append(summary)
    write_csv(directory/"pose_metrics.csv",all_rows)
    write_csv(directory/"seed_metrics.csv",summaries)
    success=sum(row["passed"] for row in summaries)
    state["analysis_script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    state.update({"status":"complete" if not any(row["error"] for row in summaries) else "execution_or_analysis_error",
        "successful_seeds":success,"passed":success >= config["evaluation"]["minimum_successful_seeds"],
        "seed_results":summaries,"symmetry_mappings":len(context["permutations"]),
        "metric":f"Symmetry-corrected {config['evaluation']['ligand_heavy_atoms']}-inhibitor-heavy-atom RMSD in the fixed receptor frame; no pose superposition",
        "ranking":"Ascending AutoDock-GPU reported estimated docking energy, greedy ligand-only 2-A distinct-pose clustering",
        "limitations":"Native tethered pose recovery only; not reaction kinetics, candidate potency, or a warhead-transfer validation"})
    save_json(directory/"benchmark.json",state)
    preparation=json.loads((prep/"preparation.json").read_text())
    preparation.update({"redocking_performed":True,"latest_benchmark":str((directory/"benchmark.json").relative_to(ROOT)),
        "native_pose_recovery_passed":state["passed"]})
    save_json(prep/"preparation.json",preparation)
    print(redact_paths(json.dumps({"results":str(directory.relative_to(ROOT)),"status":state["status"],
        "successful_seeds":success,"passed":state["passed"],"seed_results":summaries},indent=2)),flush=True)
    return 0 if state["status"]=="complete" else 1


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--analyze-only",type=Path)
    parser.add_argument("--preparation-dir", type=Path, help="Use an isolated preparation variant")
    parser.add_argument("--output-base", type=Path, help="Save a diagnostic control separately")
    args=parser.parse_args()
    if args.analyze_only:
        directory=args.analyze_only.resolve()
        return evaluate(directory,json.loads((directory/"benchmark.json").read_text()))
    with (ROOT/"runs/redocking.toml").open("rb") as handle: config=tomllib.load(handle)
    if args.preparation_dir: config["preparation_dir"] = str(args.preparation_dir)
    if args.output_base: config["output_base"] = str(args.output_base)
    prep=ROOT/config["preparation_dir"]
    prepared=json.loads((prep/"preparation.json").read_text())
    if not prepared["ready"]: raise ValueError("Native preparation is not ready")
    config["evaluation"]["ligand_heavy_atoms"]=prepared["adduct"]["ligand_heavy_atoms"]
    if rotatable_amides(prep/"adduct_flex.pdbqt"):
        raise ValueError("Prepared adduct contains rotatable amides; regenerate inputs with explicit amide rigidification")
    directory=ROOT/config["output_base"]/datetime.now(timezone.utc).strftime("%Y-%m-%d_%H-%M-%S.%fZ")
    (directory/"raw").mkdir(parents=True)
    inputs=[prep/"preparation.json",prep/"native_adduct_bound.sdf",prep/"native_adduct_start.sdf",
        prep/"adduct_flex.pdbqt",prep/"receptor_rigid.pdbqt",prep/"native_atom_mapping.csv"]
    inputs+=sorted((prep/"grids").glob("*.map"))+sorted((prep/"grids").glob("*.maps.fld"))
    inputs+=[ROOT/"tools/AutoDock-GPU/bin/autodock_gpu"]
    state={"started_at_utc":datetime.now(timezone.utc).isoformat(),"status":"running",
        "configuration":config,"input_sha256":{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        "executions":[], "model_assumptions":prepared["protonation_model"],
        "execution_script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    save_json(directory/"benchmark.json",state)
    search=config["search"]
    for seed in config["seeds"]:
        # Specify all three RNG integers; do not fill missing seeds from PID/time.
        rng=f"{seed},{seed+1000},{seed+2000}"
        command=[str(ROOT/"tools/AutoDock-GPU/bin/autodock_gpu"),"--flexres",str(prep/"adduct_flex.pdbqt"),
            "--ffile",str(prep/"grids/receptor_rigid.maps.fld"),"--nrun",str(search["runs_per_seed"]),
            "--nev",str(search["max_evaluations"]),"--ngen",str(search["max_generations"]),
            "--psize",str(search["population_size"]),"--lsit",str(search["local_search_iterations"]),
            "--heuristics",str(int(search["heuristics"])),"--autostop",str(int(search["autostop"])),
            "--seed",rng,"--resnam",str(directory/"raw"/f"seed_{seed}")]
        print(f"Running seed {seed}: {search['runs_per_seed']} LGA searches...",flush=True)
        started=time.monotonic()
        try:
            result=subprocess.run(command,cwd=ROOT,capture_output=True,text=True,timeout=1200)
            log=redact_paths(result.stdout+result.stderr)
            (directory/"raw"/f"seed_{seed}.log").write_text(log)
            item={"seed":seed,"rng":rng,"exit_code":result.returncode,
                "elapsed_seconds":round(time.monotonic()-started,3),"command":redact_paths(" ".join(command))}
        except subprocess.TimeoutExpired:
            item={"seed":seed,"rng":rng,"exit_code":-1,"error":"Docking exceeded the 1200-second per-seed limit"}
        state["executions"].append(item)
        save_json(directory/"benchmark.json",state)
        # Keep raw engine files local and redact any user paths they contain.
        for path in (directory/"raw").glob(f"seed_{seed}.*"):
            if path.suffix in (".dlg",".xml",".log"): path.write_text(redact_paths(path.read_text()))
        print(f"Finished seed {seed}; exit {item['exit_code']}",flush=True)
    return evaluate(directory,state)


if __name__ == "__main__":
    sys.exit(main())
