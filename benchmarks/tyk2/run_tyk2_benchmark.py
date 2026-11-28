#!/usr/bin/env python3
"""Automated Schrödinger JACS TYK2 Head-to-Head Benchmark for RustFEP.

Compares on a 4-ligand, 5-edge double-triangle subset (2 closed thermodynamic cycles,
3.11 kcal/mol dynamic range) from schrodinger/public_binding_free_energy_benchmark:
  - Arm A (Baseline) : Uniform 20-window GROMACS (fixed schedule, fixed window length)
  - Arm B (RustFEP)  : Closed-loop RustFEP (pilot -> Fisher-Rao optimal non-uniform λ
                       -> adaptive early stopping & bottleneck extension)
  - Reference        : Experimental ΔG and official Schrödinger FEP+ 21-4 predictions

Pipeline:
  1. `prep`   : GAFF2 + AM1-BCC via acpype/antechamber, PMX atomMapping + ligandHybrid,
                AMBER99SB-ILDN TYK2 protein via pdb2gmx, solvate + 0.15 M NaCl ions.
  2. `run`    : Execute Arm A and Arm B via `rustfep run` on selected edges (water + complex).
  3. `report` : Run `rustfep network` cycle-closure MLE and generate comparison tables
                vs Experiment and Schrödinger FEP+ 21-4.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass

ROOT = pathlib.Path(__file__).resolve().parents[2]
INPUT_DIR = ROOT / "benchmarks" / "tyk2" / "inputs"
REF_DIR = ROOT / "benchmarks" / "tyk2" / "fepplus_ref"
WORK_DIR = ROOT / "results" / "tyk2_benchmark"
RUSTFEP_BIN = ROOT / "target" / "release" / "rustfep"

PMX_BIN = "/home/edwardb/miniforge3/envs/PMX/bin/pmx"
ACPYPE_BIN = "/home/edwardb/miniforge3/envs/universal/bin/acpype"
AMBERPREP_BIN = "/mnt/7b616197-a2a7-4736-bd58-c500d1a8c523/Software/amberprep/bin"
GMX_BIN = shutil.which("gmx") or "/usr/local/gromacs/bin/gmx"

# 4-ligand, 5-edge double-triangle diamond (2 closed thermodynamic cycles, neutral ligands)
PILOT_LIGANDS = ["ejm_44", "ejm_42", "ejm_55", "ejm_54"]
PILOT_EDGES = [
    ("ejm_44", "ejm_42"),
    ("ejm_44", "ejm_55"),
    ("ejm_42", "ejm_54"),
    ("ejm_42", "ejm_55"),
    ("ejm_55", "ejm_54"),
]


def env_with_amber() -> dict[str, str]:
    env = os.environ.copy()
    env["PATH"] = f"{AMBERPREP_BIN}:{env.get('PATH', '')}"
    return env


def run_cmd(cmd: list[str], cwd: pathlib.Path, *, env=None, stdin_text: str | None = None, label: str = ""):
    r = subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env,
        input=stdin_text,
        capture_output=True,
        text=True,
    )
    if r.returncode != 0:
        tail = (r.stderr or r.stdout)[-2500:]
        raise RuntimeError(f"Command failed ({label or cmd[0]}):\n{' '.join(cmd)}\n{tail}")
    return r


def extract_ligands(lig_dir: pathlib.Path) -> dict[str, dict]:
    """Extract our target ligands from tyk2_ligands.sdf into individual PDB & SDF files."""
    from rdkit import Chem

    lig_dir.mkdir(parents=True, exist_ok=True)
    suppl = Chem.SDMolSupplier(str(INPUT_DIR / "tyk2_ligands.sdf"), removeHs=False)
    meta: dict[str, dict] = {}
    for mol in suppl:
        if mol is None:
            continue
        name = mol.GetProp("_Name")
        if name not in PILOT_LIGANDS:
            continue
        d = lig_dir / name
        d.mkdir(parents=True, exist_ok=True)
        # Ensure residue name is LIG on every atom for clean PMX/GROMACS handling
        for atom in mol.GetAtoms():
            info = atom.GetPDBResidueInfo()
            if info is None:
                info = Chem.AtomPDBResidueInfo()
            info.SetResidueName("LIG")
            info.SetResidueNumber(1)
            info.SetIsHeteroAtom(True)
            atom.SetPDBResidueInfo(info)
        sdf_path = d / f"{name}.sdf"
        w = Chem.SDWriter(str(sdf_path))
        w.write(mol)
        w.close()
        meta[name] = {
            "exp_dg": float(mol.GetProp("r_exp_dg")),
            "charge": int(Chem.GetFormalCharge(mol)),
            "n_atoms": int(mol.GetNumAtoms()),
            "sdf": str(sdf_path),
        }
    return meta


def parameterize_ligand_gaff2(name: str, lig_dir: pathlib.Path, charge: int) -> tuple[pathlib.Path, pathlib.Path]:
    """Parameterize one ligand with GAFF2 + AM1-BCC using acpype + antechamber."""
    d = lig_dir / name
    acpype_dir = d / f"{name}.acpype"
    gmx_itp = acpype_dir / f"{name}_GMX.itp"
    gmx_gro = acpype_dir / f"{name}_GMX.gro"
    if not (gmx_itp.is_file() and gmx_gro.is_file()):
        print(f"  [acpype] Parameterizing {name} (GAFF2 + AM1-BCC, q={charge})...", flush=True)
        run_cmd(
            [
                ACPYPE_BIN,
                "-i",
                f"{name}.sdf",
                "-b",
                name,
                "-c",
                "bcc",
                "-n",
                str(charge),
                "-a",
                "gaff2",
            ],
            cwd=d,
            env=env_with_amber(),
            label=f"acpype {name}",
        )

    # Convert acpype GRO to PDB with residue name LIG for PMX (preserving exact acpype atom names!)
    clean_pdb = d / f"{name}_clean.pdb"
    clean_itp = d / f"{name}_clean.itp"
    run_cmd(
        [GMX_BIN, "-quiet", "editconf", "-f", str(gmx_gro), "-o", str(clean_pdb)],
        cwd=d,
        label=f"editconf {name}",
    )
    # Standardize residue name to LIG in both PDB and ITP so PMX matches cleanly
    pdb_lines = []
    for line in clean_pdb.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            line = line[:17] + "LIG" + line[20:]
        pdb_lines.append(line)
    clean_pdb.write_text("\n".join(pdb_lines) + "\n")

    itp_text = gmx_itp.read_text()
    # Replace molecule name and residue column with LIG
    out_lines = []
    sec = ""
    for raw in itp_text.splitlines():
        st = raw.strip()
        if st.startswith("[") and "]" in st:
            sec = st[1 : st.index("]")].strip().lower()
            out_lines.append(raw)
            continue
        if sec == "moleculetype" and st and not st.startswith(";"):
            toks = st.split()
            out_lines.append(f"LIG {toks[1] if len(toks) > 1 else '3'}")
            continue
        if sec == "atoms" and st and not st.startswith(";"):
            toks = st.split()
            if len(toks) >= 8:
                toks[3] = "LIG"
                out_lines.append(" ".join(toks))
                continue
        out_lines.append(raw)
    clean_itp.write_text("\n".join(out_lines) + "\n")
    return clean_pdb, clean_itp


def prepare_protein(prot_dir: pathlib.Path) -> tuple[pathlib.Path, pathlib.Path]:
    """Prepare TYK2 protein once with AMBER99SB-ILDN + TIP3P."""
    prot_dir.mkdir(parents=True, exist_ok=True)
    prot_gro = prot_dir / "protein.gro"
    prot_top = prot_dir / "protein.top"
    if prot_gro.is_file() and prot_top.is_file():
        return prot_gro, prot_top

    print("  [pdb2gmx] Preparing TYK2 protein (AMBER99SB-ILDN + TIP3P)...", flush=True)
    # Strip HETATM UNK terminal caps and ANISOU lines; let pdb2gmx cap standard termini cleanly
    clean_pdb = prot_dir / "tyk2_clean.pdb"
    kept = []
    for line in (INPUT_DIR / "tyk2_protein.pdb").read_text().splitlines():
        if line.startswith(("ATOM  ", "TER", "END")):
            kept.append(line)
    clean_pdb.write_text("\n".join(kept) + "\n")

    run_cmd(
        [
            GMX_BIN,
            "-quiet",
            "pdb2gmx",
            "-f",
            str(clean_pdb),
            "-o",
            str(prot_gro),
            "-p",
            str(prot_top),
            "-i",
            str(prot_dir / "posre_protein.itp"),
            "-ff",
            "amber99sb-ildn",
            "-water",
            "tip3p",
            "-ignh",
        ],
        cwd=prot_dir,
        label="pdb2gmx TYK2",
    )
    return prot_gro, prot_top


def split_atomtypes_from_itp(itp_text: str) -> tuple[str, str]:
    """Separate [ atomtypes ] from the rest of an ITP so atomtypes live cleanly at topol.top top."""
    at_lines = []
    body_lines = []
    in_at = False
    for raw in itp_text.splitlines():
        st = raw.strip()
        if st.startswith("[") and "]" in st:
            sec = st[1 : st.index("]")].strip().lower()
            in_at = sec == "atomtypes"
            if in_at:
                at_lines.append(raw)
            else:
                body_lines.append(raw)
            continue
        if in_at:
            at_lines.append(raw)
        else:
            body_lines.append(raw)
    return "\n".join(at_lines) + "\n", "\n".join(body_lines) + "\n"


def deduplicate_atomtypes(*blocks: str) -> str:
    seen = set()
    lines = ["[ atomtypes ]"]
    for blk in blocks:
        for raw in blk.splitlines():
            st = raw.strip()
            if not st or st.startswith(";") or st.startswith("["):
                continue
            name = st.split()[0]
            if name not in seen:
                seen.add(name)
                lines.append(raw)
    return "\n".join(lines) + "\n"


def build_edge_hybrid(
    lig_a: str,
    lig_b: str,
    lig_dir: pathlib.Path,
    prot_dir: pathlib.Path,
    edge_dir: pathlib.Path,
):
    """Build PMX hybrid ligand + solvated water & complex GROMACS systems for edge lig_a -> lig_b."""
    edge_dir.mkdir(parents=True, exist_ok=True)
    water_done = edge_dir / "water" / "start.gro"
    complex_done = edge_dir / "complex" / "start.gro"
    if water_done.is_file() and complex_done.is_file():
        return

    print(f"  [pmx] Building hybrid edge {lig_a} -> {lig_b}...", flush=True)
    pmx_dir = edge_dir / "pmx"
    pmx_dir.mkdir(parents=True, exist_ok=True)

    pdb1 = lig_dir / lig_a / f"{lig_a}_clean.pdb"
    itp1 = lig_dir / lig_a / f"{lig_a}_clean.itp"
    pdb2 = lig_dir / lig_b / f"{lig_b}_clean.pdb"
    itp2 = lig_dir / lig_b / f"{lig_b}_clean.itp"

    # Separate [ atomtypes ] from lig1 & lig2 ITPs for clean PMX ligandHybrid ingestion
    at1, body1 = split_atomtypes_from_itp(itp1.read_text())
    at2, body2 = split_atomtypes_from_itp(itp2.read_text())
    (pmx_dir / "lig1.itp").write_text(itp1.read_text())
    (pmx_dir / "lig2.itp").write_text(itp2.read_text())

    # 1. PMX atom mapping (MCS + 3D alignment on aligned Schrödinger coordinates)
    run_cmd(
        [
            PMX_BIN,
            "atomMapping",
            "-i1",
            str(pdb1),
            "-i2",
            str(pdb2),
            "-o1",
            "pairs1.dat",
            "-o2",
            "pairs2.dat",
            "-score",
            "score.dat",
            "-log",
            "mapping.log",
        ],
        cwd=pmx_dir,
        label=f"pmx atomMapping {lig_a}->{lig_b}",
    )

    # 2. PMX hybrid topology & coordinates
    run_cmd(
        [
            PMX_BIN,
            "ligandHybrid",
            "-i1",
            str(pdb1),
            "-i2",
            str(pdb2),
            "-itp1",
            "lig1.itp",
            "-itp2",
            "lig2.itp",
            "-pairs",
            "pairs1.dat",
            "-oA",
            "mergedA.pdb",
            "-oB",
            "mergedB.pdb",
            "-oitp",
            "merged.itp",
            "-offitp",
            "ffmerged.itp",
            "-log",
            "hybrid.log",
            "--scDUMm",
            "1.0",
            "--scDUMa",
            "1.0",
            "--scDUMd",
            "1.0",
        ],
        cwd=pmx_dir,
        label=f"pmx ligandHybrid {lig_a}->{lig_b}",
    )

    # Build clean merged atomtypes (deduplicated across lig1, lig2, ffmerged) + ligand body ITP
    ffmerged_txt = (pmx_dir / "ffmerged.itp").read_text() if (pmx_dir / "ffmerged.itp").is_file() else ""
    merged_at, merged_body = split_atomtypes_from_itp((pmx_dir / "merged.itp").read_text())
    all_at = deduplicate_atomtypes(at1, at2, ffmerged_txt, merged_at)
    (pmx_dir / "hybrid_atomtypes.itp").write_text(all_at)
    (pmx_dir / "hybrid_lig.itp").write_text(merged_body)

    # Convert mergedA.pdb -> hybrid_lig.gro
    run_cmd(
        [GMX_BIN, "-quiet", "editconf", "-f", "mergedA.pdb", "-o", "hybrid_lig.gro"],
        cwd=pmx_dir,
        label="editconf hybrid_lig",
    )

    # Helper to solvate, add 0.15 M NaCl ions, and run brief steepest-descent EM
    ions_mdp = "integrator = steep\nnsteps = 500\nemtol = 1000.0\ncutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 0.9\nrvdw = 0.9\n"

    # ---- LEG 1: WATER ----
    wdir = edge_dir / "water"
    wdir.mkdir(parents=True, exist_ok=True)
    (wdir / "ions.mdp").write_text(ions_mdp)
    wtop = wdir / "topol.top"
    wtop.write_text(
        f"""#include "amber99sb-ildn.ff/forcefield.itp"
#include "{(pmx_dir / 'hybrid_atomtypes.itp').resolve()}"
#include "{(pmx_dir / 'hybrid_lig.itp').resolve()}"
#include "amber99sb-ildn.ff/tip3p.itp"
#include "amber99sb-ildn.ff/ions.itp"

[ system ]
TYK2 hybrid ligand {lig_a}->{lig_b} in water

[ molecules ]
LIG 1
"""
    )
    run_cmd(
        [GMX_BIN, "-quiet", "editconf", "-f", str(pmx_dir / "hybrid_lig.gro"), "-o", "box.gro", "-bt", "dodecahedron", "-d", "1.2"],
        cwd=wdir,
        label="editconf water box",
    )
    run_cmd(
        [GMX_BIN, "-quiet", "solvate", "-cp", "box.gro", "-cs", "spc216.gro", "-o", "solv.gro", "-p", "topol.top"],
        cwd=wdir,
        label="solvate water",
    )
    run_cmd(
        [GMX_BIN, "-quiet", "grompp", "-f", "ions.mdp", "-c", "solv.gro", "-p", "topol.top", "-o", "ions.tpr", "-maxwarn", "1"],
        cwd=wdir,
        label="grompp water ions",
    )
    run_cmd(
        [GMX_BIN, "-quiet", "genion", "-s", "ions.tpr", "-o", "start.gro", "-p", "topol.top", "-pname", "NA", "-nname", "CL", "-neutral", "-conc", "0.15"],
        cwd=wdir,
        stdin_text="SOL\n",
        label="genion water",
    )

    # ---- LEG 2: COMPLEX ----
    cdir = edge_dir / "complex"
    cdir.mkdir(parents=True, exist_ok=True)
    (cdir / "ions.mdp").write_text(ions_mdp)

    # Merge protein.gro + hybrid_lig.gro cleanly into complex_raw.gro
    prot_gro_lines = (prot_dir / "protein.gro").read_text().splitlines()
    lig_gro_lines = (pmx_dir / "hybrid_lig.gro").read_text().splitlines()
    n_prot = int(prot_gro_lines[1].strip())
    n_lig = int(lig_gro_lines[1].strip())
    merged_gro = [
        f"TYK2 complex {lig_a}->{lig_b}",
        f"{n_prot + n_lig:5d}",
        *prot_gro_lines[2 : 2 + n_prot],
        *lig_gro_lines[2 : 2 + n_lig],
        prot_gro_lines[2 + n_prot],
    ]
    (cdir / "complex_raw.gro").write_text("\n".join(merged_gro) + "\n")

    # Convert protein.top into protein.itp (strip forcefield, tip3p, ions, [system], [molecules])
    prot_itp = cdir / "protein.itp"
    pitp_lines = []
    skip_section = False
    for raw in (prot_dir / "protein.top").read_text().splitlines():
        st = raw.strip()
        if st.startswith("#include") and any(k in st for k in ("forcefield.itp", "tip3p.itp", "ions.itp")):
            continue
        if st.startswith("#include") and "posre_protein.itp" in st:
            pitp_lines.append(f'#include "{(prot_dir / "posre_protein.itp").resolve()}"')
            continue
        if st.startswith("[") and "]" in st:
            sec = st[1 : st.index("]")].strip().lower()
            skip_section = sec in ("system", "molecules")
        if not skip_section:
            pitp_lines.append(raw)
    prot_itp.write_text("\n".join(pitp_lines) + "\n")

    ctop = cdir / "topol.top"
    ctop.write_text(
        f"""#include "amber99sb-ildn.ff/forcefield.itp"
#include "{(pmx_dir / 'hybrid_atomtypes.itp').resolve()}"
#include "{prot_itp.resolve()}"
#include "{(pmx_dir / 'hybrid_lig.itp').resolve()}"
#include "amber99sb-ildn.ff/tip3p.itp"
#include "amber99sb-ildn.ff/ions.itp"

[ system ]
TYK2 complex {lig_a}->{lig_b}

[ molecules ]
Protein_chain_A 1
LIG 1
"""
    )
    run_cmd(
        [GMX_BIN, "-quiet", "editconf", "-f", "complex_raw.gro", "-o", "box.gro", "-bt", "dodecahedron", "-d", "1.0"],
        cwd=cdir,
        label="editconf complex box",
    )
    run_cmd(
        [GMX_BIN, "-quiet", "solvate", "-cp", "box.gro", "-cs", "spc216.gro", "-o", "solv.gro", "-p", "topol.top"],
        cwd=cdir,
        label="solvate complex",
    )
    run_cmd(
        [GMX_BIN, "-quiet", "grompp", "-f", "ions.mdp", "-c", "solv.gro", "-p", "topol.top", "-o", "ions.tpr", "-maxwarn", "1"],
        cwd=cdir,
        label="grompp complex ions",
    )
    run_cmd(
        [GMX_BIN, "-quiet", "genion", "-s", "ions.tpr", "-o", "start.gro", "-p", "topol.top", "-pname", "NA", "-nname", "CL", "-neutral", "-conc", "0.15"],
        cwd=cdir,
        stdin_text="SOL\n",
        label="genion complex",
    )


def run_leg_arm(
    leg_dir: pathlib.Path,
    out_dir: pathlib.Path,
    arm: str,
    args,
) -> dict:
    """Run one leg (water or complex) under Arm A (uniform 20-win) or Arm B (RustFEP adaptive)."""
    res_json = out_dir / "rustfep_result.json"
    meta_json = out_dir / "bench_meta.json"
    if res_json.is_file() and meta_json.is_file() and not args.force:
        print(f"    [skip cached] {out_dir.relative_to(ROOT)}", flush=True)
        return json.loads(meta_json.read_text())

    top = leg_dir / "topol.top"
    gro = leg_dir / "start.gro"
    t0 = time.perf_counter()

    cmd = [
        str(RUSTFEP_BIN),
        "run",
        "--top",
        str(top),
        "--gro",
        str(gro),
        "--workdir",
        str(out_dir),
        "--constraints",
        "h-bonds",
        "--sc-function",
        "gapsys",
        "--minimise-steps",
        str(args.em_steps),
        "--nvt-ps",
        str(args.nvt_ps),
        "--npt-ps",
        str(args.npt_ps),
        "--nstdhdl",
        str(args.nstdhdl),
        "--ntomp",
        str(args.ntomp),
        "--bootstrap",
        "50",
        "--accept-complete-on-crash",
        "--retries",
        "2",
    ]
    if args.nb:
        cmd += ["--nb", args.nb]
    if args.pme:
        cmd += ["--pme", args.pme]
    if args.gpu_id is not None:
        cmd += ["--gpu-id", str(args.gpu_id)]

    if arm == "uniform":
        cmd += [
            "--mode",
            "serial",
            "--fixed-k",
            str(args.uniform_k),
            "--production-ps",
            str(args.prod_ps),
        ]
    elif arm == "rustfep":
        cmd += [
            "--mode",
            "adaptive",
            "--pilot-windows",
            str(args.pilot_k),
            "--pilot-ps",
            str(args.pilot_ps),
            "--target-overlap",
            str(args.target_overlap),
            "--chunk-ps",
            str(args.chunk_ps),
            "--max-production-ps",
            str(args.prod_ps),
            "--target-sigma",
            str(args.target_sigma),
            "--min-neff",
            str(args.min_neff),
        ]
    else:
        raise ValueError(arm)

    print(f"    [{arm}] Launching: {' '.join(cmd[-12:])}", flush=True)
    run_cmd(cmd, cwd=ROOT, label=f"rustfep {arm} {leg_dir.name}")
    wall_s = time.perf_counter() - t0

    data = json.loads(res_json.read_text())
    # Sum total simulated production ns (including pilot for Arm B!)
    prod_ns = sum(w["final_time_ps"] for w in data["window_diagnostics"]) / 1000.0
    pilot_ns = (args.pilot_k * args.pilot_ps / 1000.0) if arm == "rustfep" else 0.0
    meta = {
        "arm": arm,
        "leg": leg_dir.name,
        "n_windows": data["n_windows"],
        "dg_kcal": data["mbar"]["delta_g_kcal"],
        "analytic_sem_kcal": data["mbar"]["analytical_sem_kcal"],
        "bootstrap_sem_kcal": data["mbar"]["bootstrap_sem_kcal"],
        "min_overlap": data["mbar"]["min_adjacent_overlap"],
        "prod_ns": prod_ns,
        "pilot_ns": pilot_ns,
        "total_md_ns": prod_ns + pilot_ns,
        "wall_seconds": wall_s,
    }
    meta_json.write_text(json.dumps(meta, indent=2))
    return meta


def _stats(preds: list[float], refs: list[float]) -> dict:
    n = len(preds)
    if n == 0:
        return {"n": 0, "rmse": float("nan"), "mue": float("nan"), "r": float("nan")}
    errs = [p - r for p, r in zip(preds, refs)]
    rmse = math.sqrt(sum(e * e for e in errs) / n)
    mue = sum(abs(e) for e in errs) / n
    mp = sum(preds) / n
    mr = sum(refs) / n
    num = sum((p - mp) * (r - mr) for p, r in zip(preds, refs))
    den = math.sqrt(sum((p - mp) ** 2 for p in preds) * sum((r - mr) ** 2 for r in refs))
    r_val = num / den if den > 1e-12 else float("nan")
    return {"n": n, "rmse": rmse, "mue": mue, "r": r_val}


def generate_report(edges_filter: list[tuple[str, str]]):
    """Aggregate completed Arm A & Arm B edges, run `rustfep network` cycle closure, compare vs Exp & FEP+ 21-4."""
    fep_edges = {}
    with (REF_DIR / "tyk2_edge_predictions.csv").open() as f:
        for row in csv.DictReader(f):
            fep_edges[(row["Lig 1"], row["Lig 2"])] = {
                "exp_ddg": float(row["Exp. ddG (kcal/mol)"]),
                "fep_ddg": float(row["Bennett ddG (kcal/mol)"]),
                "fep_ccc_ddg": float(row["CCC ddG (kcal/mol)"]),
            }

    fep_ligs = {}
    with (REF_DIR / "tyk2_ligand_predictions.csv").open() as f:
        for row in csv.DictReader(f):
            fep_ligs[row["Ligand name"]] = {
                "exp_dg": float(row["Exp. dG (kcal/mol)"]),
                "fep_dg": float(row["Pred. dG (kcal/mol)"]),
                "fep_err": float(row["Pred. dG std. error (kcal/mol)"]),
            }

    summary = {"edges": [], "arms": {}, "metrics": {}}
    arm_edges_for_net = {"uniform": [], "rustfep": []}

    for a, b in edges_filter:
        ename = f"{a}_to_{b}"
        ref = fep_edges.get((a, b), {})
        rec = {"edge": ename, "lig_a": a, "lig_b": b, **ref}
        for arm in ("uniform", "rustfep"):
            w_meta = WORK_DIR / "runs" / ename / arm / "water" / "bench_meta.json"
            c_meta = WORK_DIR / "runs" / ename / arm / "complex" / "bench_meta.json"
            if w_meta.is_file() and c_meta.is_file():
                wm = json.loads(w_meta.read_text())
                cm = json.loads(c_meta.read_text())
                ddg = cm["dg_kcal"] - wm["dg_kcal"]
                sig = math.hypot(
                    cm.get("bootstrap_sem_kcal") or cm["analytic_sem_kcal"],
                    wm.get("bootstrap_sem_kcal") or wm["analytic_sem_kcal"],
                )
                rec[arm] = {
                    "ddg_kcal": ddg,
                    "sigma_kcal": sig,
                    "complex_dg": cm["dg_kcal"],
                    "water_dg": wm["dg_kcal"],
                    "complex_ns": cm["total_md_ns"],
                    "water_ns": wm["total_md_ns"],
                    "total_ns": cm["total_md_ns"] + wm["total_md_ns"],
                    "wall_seconds": cm["wall_seconds"] + wm["wall_seconds"],
                    "complex_windows": cm["n_windows"],
                    "water_windows": wm["n_windows"],
                    "complex_min_overlap": cm["min_overlap"],
                    "water_min_overlap": wm["min_overlap"],
                }
                arm_edges_for_net[arm].append(
                    {"ligand_a": a, "ligand_b": b, "ddg_kcal": ddg, "sigma_kcal": max(sig, 0.05)}
                )
        summary["edges"].append(rec)

    # Run `rustfep network` cycle-closure MLE on each arm
    for arm, elist in arm_edges_for_net.items():
        if not elist:
            continue
        ej = WORK_DIR / f"network_{arm}_edges.json"
        oj = WORK_DIR / f"network_{arm}_mle.json"
        ej.write_text(json.dumps(elist, indent=2))
        run_cmd(
            [str(RUSTFEP_BIN), "network", str(ej), "--anchor", "ejm_42=-9.78", "--json", str(oj)],
            cwd=ROOT,
            label=f"rustfep network {arm}",
        )
        summary["arms"][arm] = json.loads(oj.read_text())

    # Compute aggregate accuracy and GPU-hour metrics
    tot_u_ns = sum(r["uniform"]["total_ns"] for r in summary["edges"] if "uniform" in r)
    tot_rf_ns = sum(r["rustfep"]["total_ns"] for r in summary["edges"] if "rustfep" in r)
    tot_u_h = sum(r["uniform"]["wall_seconds"] for r in summary["edges"] if "uniform" in r) / 3600.0
    tot_rf_h = sum(r["rustfep"]["wall_seconds"] for r in summary["edges"] if "rustfep" in r) / 3600.0

    for arm in ("uniform", "rustfep"):
        paired = [(r[arm]["ddg_kcal"], r["exp_ddg"]) for r in summary["edges"] if arm in r and "exp_ddg" in r]
        if paired:
            summary["metrics"][f"{arm}_edges_vs_exp"] = _stats([p for p, _ in paired], [e for _, e in paired])
    fep_paired = [(r["fep_ddg"], r["exp_ddg"]) for r in summary["edges"] if "fep_ddg" in r and "exp_ddg" in r]
    if fep_paired:
        summary["metrics"]["fepplus_edges_vs_exp"] = _stats([p for p, _ in fep_paired], [e for _, e in fep_paired])

    both_paired = [
        (r["rustfep"]["ddg_kcal"], r["uniform"]["ddg_kcal"])
        for r in summary["edges"]
        if "rustfep" in r and "uniform" in r
    ]
    if both_paired:
        summary["metrics"]["rustfep_vs_uniform_edges"] = _stats([p for p, _ in both_paired], [u for _, u in both_paired])

    summary["metrics"]["totals"] = {
        "uniform_total_ns": tot_u_ns,
        "rustfep_total_ns": tot_rf_ns,
        "md_savings_pct": (1.0 - tot_rf_ns / tot_u_ns) * 100.0 if tot_u_ns > 0 else 0.0,
        "uniform_wall_hours": tot_u_h,
        "rustfep_wall_hours": tot_rf_h,
        "wall_savings_pct": (1.0 - tot_rf_h / tot_u_h) * 100.0 if tot_u_h > 0 else 0.0,
    }

    out_json = ROOT / "benchmarks" / "tyk2" / "results_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))

    # Render publication-ready Markdown report
    md = [
        "# Schrödinger JACS TYK2 Benchmark — RustFEP Closed-Loop vs. Uniform GROMACS vs. FEP+ 21-4",
        "",
        "Controlled head-to-head benchmark on the 4-ligand, 5-edge double-triangle cluster (`ejm_44`, `ejm_42`, `ejm_55`, `ejm_54`; 2 closed thermodynamic cycles, `3.11 kcal/mol` experimental dynamic range) from [`schrodinger/public_binding_free_energy_benchmark`](https://github.com/schrodinger/public_binding_free_energy_benchmark).",
        "",
        "* **Force field & setup:** AMBER99SB-ILDN (TYK2) + GAFF2/AM1-BCC (`acpype`) + PMX hybrid topologies + TIP3P + 0.15 M NaCl + Gapsys soft-core in GROMACS 2024.4.",
        "* **Arm A (Baseline):** Standard uniform 20-window GROMACS (500 ps/window).",
        "* **Arm B (RustFEP Closed-Loop):** Coarse 8-window × 50 ps pilot → Controller #1 Fisher–Rao optimal non-uniform $\\lambda$-schedule → Controller #2 adaptive early stopping & bottleneck extension (`150 ps` chunks up to `500 ps`).",
        "",
        "## Edge-Level ΔΔG Comparison (kcal/mol)",
        "",
        "| Edge | Exp ΔΔG | FEP+ 21-4 | Uniform 20-win (MD ns / win) | RustFEP Adaptive (MD ns / win) | MD Savings |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for r in summary["edges"]:
        exp_s = f"{r['exp_ddg']:+.2f}" if "exp_ddg" in r else "-"
        fep_s = f"{r['fep_ddg']:+.2f}" if "fep_ddg" in r else "-"
        u = r.get("uniform")
        rf = r.get("rustfep")
        u_s = f"{u['ddg_kcal']:+.2f} ± {u['sigma_kcal']:.2f} ({u['total_ns']:.1f} ns / {u['complex_windows']}w)" if u else "pending"
        rf_s = f"{rf['ddg_kcal']:+.2f} ± {rf['sigma_kcal']:.2f} ({rf['total_ns']:.1f} ns / {rf['complex_windows']}w)" if rf else "pending"
        sav_s = f"**{(1.0 - rf['total_ns'] / u['total_ns']) * 100:.1f}%**" if (u and rf and u["total_ns"] > 0) else "-"
        md.append(f"| `{r['edge']}` | {exp_s} | {fep_s} | {u_s} | {rf_s} | {sav_s} |")

    if tot_u_ns > 0 and tot_rf_ns > 0:
        md += [
            "",
            "## Aggregate Accuracy & GPU Efficiency",
            "",
            "| Method | Edge RMSE vs Exp | Edge MUE vs Exp | Total MD (ns) | Wall-Clock GPU Hours | Savings vs Uniform |",
            "|---|---:|---:|---:|---:|---:|",
        ]
        if "fepplus_edges_vs_exp" in summary["metrics"]:
            s = summary["metrics"]["fepplus_edges_vs_exp"]
            md.append(f"| Schrödinger FEP+ 21-4 (ref) | {s['rmse']:.2f} kcal/mol | {s['mue']:.2f} kcal/mol | — | — | — |")
        if "uniform_edges_vs_exp" in summary["metrics"]:
            s = summary["metrics"]["uniform_edges_vs_exp"]
            md.append(f"| Uniform 20-win GROMACS | {s['rmse']:.2f} kcal/mol | {s['mue']:.2f} kcal/mol | {tot_u_ns:.1f} ns | {tot_u_h:.2f} h | baseline |")
        if "rustfep_edges_vs_exp" in summary["metrics"]:
            s = summary["metrics"]["rustfep_edges_vs_exp"]
            md.append(
                f"| **RustFEP Closed-Loop** | **{s['rmse']:.2f} kcal/mol** | **{s['mue']:.2f} kcal/mol** | **{tot_rf_ns:.1f} ns** | **{tot_rf_h:.2f} h** | **{(1.0 - tot_rf_ns / tot_u_ns)*100:.1f}% MD / {(1.0 - tot_rf_h / tot_u_h)*100:.1f}% GPU-h** |"
            )
        if "rustfep_vs_uniform_edges" in summary["metrics"]:
            s = summary["metrics"]["rustfep_vs_uniform_edges"]
            md.append(f"\n* **RustFEP vs. Uniform 20-win agreement:** RMSE = `{s['rmse']:.2f} kcal/mol`, MUE = `{s['mue']:.2f} kcal/mol`, Pearson r = `{s['r']:.3f}`.")

    # Per-ligand MLE table & Cycle Closures
    for arm_label, arm_key in [("RustFEP Closed-Loop", "rustfep"), ("Uniform 20-win GROMACS", "uniform")]:
        net = summary["arms"].get(arm_key)
        if not net:
            continue
        md += [
            "",
            f"## Per-Ligand Weighted MLE ΔG & Cycle Closure ({arm_label})",
            "",
            "| Ligand | Exp ΔG | FEP+ 21-4 | Pred MLE ΔG ± σ (kcal/mol) | Error vs Exp |",
            "|---|---:|---:|---:|---:|",
        ]
        preds_l, exps_l = [], []
        for l in net["ligands"]:
            lname = l["ligand"]
            exp_g = fep_ligs.get(lname, {}).get("exp_dg", float("nan"))
            fep_g = fep_ligs.get(lname, {}).get("fep_dg", float("nan"))
            err = l["dg_kcal"] - exp_g
            if math.isfinite(exp_g):
                preds_l.append(l["dg_kcal"])
                exps_l.append(exp_g)
            md.append(f"| `{lname}` | {exp_g:+.2f} | {fep_g:+.2f} | {l['dg_kcal']:+.2f} ± {l['sigma_kcal']:.2f} | {err:+.2f} |")
        if preds_l:
            ls = _stats(preds_l, exps_l)
            md.append(f"\n* **Ligand RMSE vs Exp:** `{ls['rmse']:.2f} kcal/mol` | **MUE:** `{ls['mue']:.2f} kcal/mol` | **Pearson r:** `{ls['r']:.3f}`")
        if net.get("cycles"):
            md += ["", "**Thermodynamic Cycle Closures:**", ""]
            for c in net["cycles"]:
                flag = "BROKEN" if c["broken"] else "CLOSED"
                md.append(
                    f"- `[{flag}]` `{' -> '.join(c['ligands'])}`: error = `{c['closure_error_kcal']:+.3f} ± {c['propagated_sigma_kcal']:.3f} kcal/mol` (z = `{c['z_score']:+.2f}`)"
                )

    out_md = ROOT / "benchmarks" / "tyk2" / "RESULTS.md"
    out_md.write_text("\n".join(md) + "\n")
    print("\n".join(md))
    print(f"\nWrote {out_md} and {out_json}")


def main() -> int:
    p = argparse.ArgumentParser(description="Schrödinger JACS TYK2 Benchmark for RustFEP")
    p.add_argument("action", choices=["prep", "run", "report", "all"])
    p.add_argument("--edges", nargs="*", help="Subset of edges like ejm_44_to_ejm_42 (default: all 5)")
    p.add_argument("--arms", nargs="+", default=["uniform", "rustfep"], choices=["uniform", "rustfep"])
    p.add_argument("--uniform-k", type=int, default=20)
    p.add_argument("--pilot-k", type=int, default=8)
    p.add_argument("--pilot-ps", type=float, default=50.0)
    p.add_argument("--target-overlap", type=float, default=0.15)
    p.add_argument("--chunk-ps", type=float, default=250.0)
    p.add_argument("--prod-ps", type=float, default=1000.0)
    p.add_argument("--target-sigma", type=float, default=0.20)
    p.add_argument("--min-neff", type=float, default=20.0)
    p.add_argument("--em-steps", type=int, default=500)
    p.add_argument("--nvt-ps", type=float, default=20.0)
    p.add_argument("--npt-ps", type=float, default=20.0)
    p.add_argument("--nstdhdl", type=int, default=100)
    p.add_argument("--ntomp", type=int, default=8)
    p.add_argument("--nb", default="gpu")
    p.add_argument("--pme", default="cpu")
    p.add_argument("--gpu-id", default="0")
    p.add_argument("--force", action="store_true")
    args = p.parse_args()

    edges = PILOT_EDGES
    if args.edges:
        wanted = set(args.edges)
        edges = [(a, b) for a, b in PILOT_EDGES if f"{a}_to_{b}" in wanted]

    lig_dir = WORK_DIR / "ligands"
    prot_dir = WORK_DIR / "protein"
    edges_dir = WORK_DIR / "edges"

    if args.action in ("prep", "all"):
        print("=== [1/3] PREPARING TYK2 LIGANDS (GAFF2+AM1-BCC), PROTEIN, AND PMX HYBRID EDGES ===", flush=True)
        meta = extract_ligands(lig_dir)
        for name, info in meta.items():
            parameterize_ligand_gaff2(name, lig_dir, info["charge"])
        prepare_protein(prot_dir)
        for a, b in edges:
            build_edge_hybrid(a, b, lig_dir, prot_dir, edges_dir / f"{a}_to_{b}")
        print("=== PREP COMPLETE ===", flush=True)

    if args.action in ("run", "all"):
        print("=== [2/3] RUNNING HEAD-TO-HEAD BENCHMARK ARMS ===", flush=True)
        for a, b in edges:
            ename = f"{a}_to_{b}"
            print(f"\n>>> Edge {ename}", flush=True)
            for arm in args.arms:
                for leg in ("water", "complex"):
                    run_leg_arm(
                        edges_dir / ename / leg,
                        WORK_DIR / "runs" / ename / arm / leg,
                        arm,
                        args,
                    )

    if args.action in ("report", "all"):
        print("\n=== [3/3] GENERATING BENCHMARK REPORT ===", flush=True)
        generate_report(edges)

    return 0


if __name__ == "__main__":
    sys.exit(main())
