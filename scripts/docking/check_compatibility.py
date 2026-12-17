"""Run small preparation and OpenCL checks, without screening TG2 candidates."""
import importlib
import importlib.metadata
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/common"))
from path_privacy import redact_paths

OUT = ROOT / "tools/docking/compatibility"
OUT.mkdir(parents=True, exist_ok=True)
report = {"tested_at_utc": datetime.now(timezone.utc).isoformat(),
          "scope": "Toolchain compatibility only; TG2 covalent redocking is pending.",
          "environment": ".conda/docking", "checks": []}


def run(name, command, cwd):
    start = time.monotonic()
    result = subprocess.run(command, cwd=cwd, capture_output=True, text=True, timeout=180)
    text = redact_paths(result.stdout + result.stderr)
    (OUT / (name + ".log")).write_text(text)
    if result.returncode:
        raise RuntimeError(f"{name} failed with exit {result.returncode}; see {name}.log")
    report["checks"].append({"name": name, "passed": True,
        "elapsed_seconds": round(time.monotonic() - start, 3)})
    return text


def main():
    run("package_dependencies", [sys.executable, "-m", "pip", "check"], ROOT)
    for module in ("meeko", "rdkit", "gemmi", "prody", "mmtbx", "molscrub"):
        importlib.import_module(module)
    report["versions"] = {name: importlib.metadata.version(name) for name in
        ("meeko", "rdkit", "gemmi", "prody", "cctbx-base", "molscrub", "numpy", "scipy", "setuptools")}
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    with tempfile.TemporaryDirectory(prefix="tg2scout-docking-") as directory:
        scratch = Path(directory)
        help_text = run("meeko_ligand_cli", ["mk_prepare_ligand.py", "--help"], scratch)
        assert "--tether_smarts" in help_text and "--receptor" in help_text
        run("meeko_receptor_cli", ["mk_prepare_receptor.py", "--help"], scratch)

        # Construct an ordinary small ligand and verify RDKit -> Meeko PDBQT.
        ligand = Chem.AddHs(Chem.MolFromSmiles("CCO"))
        assert AllChem.EmbedMolecule(ligand, randomSeed=11) == 0
        setup = MoleculePreparation().prepare(ligand)[0]
        pdbqt, success, error = PDBQTWriterLegacy.write_string(setup)
        assert success, error
        assert "ATOM" in pdbqt and "ROOT" in pdbqt
        report["checks"].append({"name": "rdkit_meeko_ligand", "passed": True})

        run("molscrub", ["scrub.py", "CCO", "-o", "ethanol.sdf",
            "--skip_tautomer", "--skip_acidbase"], scratch)
        molecules = [mol for mol in Chem.SDMolSupplier(str(scratch / "ethanol.sdf"), removeHs=False)
                     if mol is not None]
        assert molecules and molecules[0].GetNumConformers() > 0

        # Synthetic two-alanine peptide: test hydrogen addition independently of TG2.
        peptide = Chem.AddHs(Chem.MolFromSequence("AA"))
        assert AllChem.EmbedMolecule(peptide, randomSeed=11) == 0
        AllChem.MMFFOptimizeMolecule(peptide)
        heavy = Chem.RemoveHs(peptide)
        block = "CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1           1\n"
        block += Chem.MolToPDBBlock(heavy)
        (scratch / "dipeptide.pdb").write_text(block)
        run("reduce2", ["mmtbx.reduce2", "dipeptide.pdb", "approach=add",
                       "add_flip_movers=True", "output.filename=dipeptideH.pdb"], scratch)
        hydrogenated = scratch / "dipeptideH.pdb"
        assert hydrogenated.is_file(), "Reduce2 did not produce the hydrogenated PDB"
        lines = hydrogenated.read_text().splitlines()
        hydrogen_count = sum(line[76:78].strip() == "H" for line in lines
                            if line.startswith(("ATOM  ", "HETATM")))
        assert hydrogen_count > 0, "Reduce2 output contains no hydrogens"
        report["reduce2_added_hydrogens"] = hydrogen_count

        run("meeko_receptor_preparation", ["mk_prepare_receptor.py", "-i", str(hydrogenated),
            "-o", "dipeptide", "-p", "-g", "--box_center", "0", "0", "0",
            "--box_size", "16", "16", "16"], scratch)
        assert list(scratch.glob("dipeptide*.pdbqt"))
        assert list(scratch.glob("dipeptide*.gpf"))

        # Rebuild maps from the official 1STP fixture rather than only loading saved maps.
        fixture = ROOT / "tools/AutoDock-GPU/smoke-input"
        for name in ("1stp.gpf", "1stp_protein.pdbqt", "1stp_ligand.pdbqt"):
            shutil.copy2(fixture / name, scratch / name)
        run("autogrid", ["autogrid4", "-p", "1stp.gpf", "-l", "autogrid.glg"], scratch)
        grid_log = redact_paths((scratch / "autogrid.glg").read_text())
        (OUT / "autogrid.log").write_text(grid_log)
        assert (scratch / "1stp_protein.maps.fld").is_file()
        assert len(list(scratch.glob("1stp_protein.*.map"))) == 8

        command = [str(ROOT / "tools/AutoDock-GPU/bin/autodock_gpu"),
            "--ffile", "1stp_protein.maps.fld", "--lfile", "1stp_ligand.pdbqt",
            "--nrun", "1", "--heuristics", "0", "--autostop", "0",
            "--nev", "20000", "--ngen", "100", "--seed", "11,23,37", "--resnam", "smoke"]
        text = run("autodock_gpu", command, scratch)
        device = re.search(r"OpenCL device:\s*(.+)", text)
        assert device and "Apple" in device.group(1), "Expected an Apple OpenCL GPU"
        report["opencl_device"] = device.group(1).strip()
        dlg = (scratch / "smoke.dlg").read_text()
        energy = re.search(r"Estimated Free Energy of Binding\s*=\s*([-+\d.eE]+)", dlg)
        assert energy and math.isfinite(float(energy.group(1))), "No finite docking energy"
        report["smoke_energy_kcal_mol"] = float(energy.group(1))
        report["smoke_energy_note"] = "Compatibility workload only, not a converged affinity estimate."
        (OUT / "autodock_gpu.dlg").write_text(redact_paths(dlg))
        report["checks"].append({"name": "finite_gpu_docking_output", "passed": True})
    report["passed"] = True


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        report["passed"] = False
        report["error"] = redact_paths(type(error).__name__ + ": " + str(error))
    (OUT / "report.json").write_text(redact_paths(json.dumps(report, indent=2)) + "\n")
    print(redact_paths(json.dumps(report, indent=2)))
    sys.exit(0 if report["passed"] else 1)
