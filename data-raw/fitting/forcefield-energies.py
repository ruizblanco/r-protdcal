"""Force-field energies of the fitting chains (decision D073).

The thesis fitted k_LJ, k_el and k_tor to the van der Waals, electrostatic
and torsion energies of GROMOS96 43B1, computed in Swiss-PdbViewer (annex 6).
This script recomputes those targets with an open force field, Amber ff14SB
as distributed with OpenMM, for the chain files written by
check-structures.R:

1. Each chain is split where the backbone is broken (C(i)-N(i+1) above
   2 A), so that no peptide bond is made across a gap; each piece gets its
   own termini.
2. PDBFixer adds missing heavy atoms of the residues present (no missing
   residues are built) and the hydrogens at pH 7.
3. In vacuum, without cutoff and with a dielectric constant of 1, as the
   thesis's GROMOS energies: the hydrogens are minimized with the heavy atoms
   fixed, then every atom with the heavy atoms restrained to their deposited
   positions (4184 kJ/(mol nm^2), 10 kcal/(mol A^2)), which relieves the
   clashes a force field finds in deposited coordinates; `heavy_rmsd` (A)
   says how far the heavy atoms moved.
4. Energies, without the restraints:
   - torsion: the dihedral terms (PeriodicTorsionForce, proper and improper)
     as sum k cos(n phi - delta), that is without the constant k of each term,
     which depends only on the number of dihedrals; `torsion_backbone` is
     the part of the proper dihedrals about the N-CA and CA-C bonds (the
     backbone angles phi and psi, which the R engine's DGtor describes);
   - lj and coulomb: the Lennard-Jones and Coulomb terms of the
     NonbondedForce (all pairs, 1-4 pairs scaled as the force field
     defines); Lennard-Jones is the nonbonded energy with every charge set to
     zero, Coulomb the rest.

Run from the package root in the development environment, activated (numpy
needs the environment's libraries on the path; a bare call of its python.exe
crashes in LAPACK):
  conda run -n protdcal-dev python data-raw/fitting/forcefield-energies.py [processes] [file ...]
Without entries, every chain of a row with fit = TRUE in CD-2 to CD-5 is
calculated. Writes data-raw/fitting/structures/forcefield-energies.csv
(kJ/mol), resuming from the rows already there.
"""

import csv
import math
import multiprocessing
import os
import sys
import tempfile

# Every OpenMM calculation on the CPU, PDBFixer's placement of missing atoms
# included, so that the values do not depend on the machine's GPU.
os.environ["OPENMM_DEFAULT_PLATFORM"] = "CPU"

ROOT = os.path.join("data-raw", "fitting", "structures")
OUT = os.path.join(ROOT, "forcefield-energies.csv")
FIELDS = ["file", "residues", "pieces", "atoms", "heavy_rmsd", "torsion", "torsion_backbone", "lj", "coulomb",
          "potential", "error"]


def split_at_gaps(path):
    """PDB text of the chain with a new chain identifier after every gap."""
    atoms = [l for l in open(path) if l.startswith("ATOM  ")]
    residues = []
    for l in atoms:
        key = l[21:27]
        if not residues or residues[-1][0] != key:
            residues.append((key, []))
        residues[-1][1].append(l)

    def coord(res, name):
        for l in res[1]:
            if l[12:16].strip() == name:
                return float(l[30:38]), float(l[38:46]), float(l[46:54])
        return None

    ids = "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789abcdefghijklmnopqrstuvwxyz"
    piece = 0
    out = []
    for i, res in enumerate(residues):
        if i > 0:
            c, n = coord(residues[i - 1], "C"), coord(res, "N")
            if c is None or n is None or math.dist(c, n) > 2.0:
                piece += 1
                out.append("TER\n")
        for l in res[1]:
            out.append(l[:21] + ids[piece % len(ids)] + l[22:])
    out.append("END\n")
    return "".join(out), piece + 1, len(residues)


def energies(entry):
    """Energies of the chain file <entry>.pdb (the `file` column of entries.csv)."""
    import openmm
    from openmm import app, unit
    from pdbfixer import PDBFixer

    path = os.path.join(ROOT, "chains", entry + ".pdb")
    text, pieces, residues = split_at_gaps(path)
    with tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False) as f:
        f.write(text)
        tmp = f.name
    try:
        fixer = PDBFixer(filename=tmp)
        fixer.findMissingResidues()
        fixer.missingResidues = {}
        fixer.findNonstandardResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0)
        ff = app.ForceField("amber14-all.xml")
        system = ff.createSystem(fixer.topology, nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
        import numpy as np
        for k, force in enumerate(system.getForces()):
            force.setForceGroup(min(k, 30))
        atoms = list(fixer.topology.atoms())
        heavy = [i for i, a in enumerate(atoms) if a.element is not None and a.element.symbol != "H"]
        start = np.array(fixer.positions.value_in_unit(unit.nanometer))
        restraint = openmm.CustomExternalForce("0.5*kr*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        restraint.addGlobalParameter("kr", 0.0)
        for name in ("x0", "y0", "z0"):
            restraint.addPerParticleParameter(name)
        for i in heavy:
            restraint.addParticle(i, start[i].tolist())
        restraint.setForceGroup(31)
        system.addForce(restraint)
        masses = {i: system.getParticleMass(i) for i in heavy}
        for i in heavy:
            system.setParticleMass(i, 0)
        platform = openmm.Platform.getPlatformByName("CPU")
        context = openmm.Context(system, openmm.VerletIntegrator(0.001), platform, {"Threads": "1"})
        context.setPositions(fixer.positions)
        openmm.LocalEnergyMinimizer.minimize(context, 10.0, 2000)
        positions = context.getState(getPositions=True).getPositions()
        for i in heavy:
            system.setParticleMass(i, masses[i])
        context = openmm.Context(system, openmm.VerletIntegrator(0.001), platform, {"Threads": "1"})
        context.setPositions(positions)
        context.setParameter("kr", 4184.0)
        openmm.LocalEnergyMinimizer.minimize(context, 10.0, 5000)
        xyz = np.array(context.getState(getPositions=True).getPositions().value_in_unit(unit.nanometer))
        heavy_rmsd = 10 * float(np.sqrt(np.mean(np.sum((xyz[heavy] - start[heavy]) ** 2, axis=1))))

        def group_energy(k):
            s = context.getState(getEnergy=True, groups={min(k, 30)})
            return s.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

        def dihedral(p):
            b1, b2, b3 = p[1] - p[0], p[2] - p[1], p[3] - p[2]
            n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
            m1 = np.cross(n1, b2 / np.linalg.norm(b2))
            return math.atan2(float(np.dot(m1, n2)), float(np.dot(n1, n2)))

        forces = system.getForces()
        bonded = {frozenset((b[0].index, b[1].index)) for b in fixer.topology.bonds()}
        backbone_axes = ({"N", "CA"}, {"CA", "C"})
        torsion = torsion_backbone = 0.0
        for f in forces:
            if not isinstance(f, openmm.PeriodicTorsionForce):
                continue
            for t in range(f.getNumTorsions()):
                a, b, c, d, n, delta, kt = f.getTorsionParameters(t)
                kt = kt.value_in_unit(unit.kilojoule_per_mole)
                e = kt * math.cos(n * dihedral(xyz[[a, b, c, d]]) - delta.value_in_unit(unit.radian))
                torsion += e
                if (frozenset((b, c)) in bonded and atoms[b].residue == atoms[c].residue
                        and {atoms[b].name, atoms[c].name} in backbone_axes):
                    torsion_backbone += e
        k_nb = [k for k, f in enumerate(forces) if isinstance(f, openmm.NonbondedForce)][0]
        nb = forces[k_nb]
        total_nb = group_energy(k_nb)
        potential = sum(group_energy(k) for k in range(len(forces) - 1))
        for i in range(nb.getNumParticles()):
            q, sigma, eps = nb.getParticleParameters(i)
            nb.setParticleParameters(i, 0.0, sigma, eps)
        for i in range(nb.getNumExceptions()):
            a, b, qq, sigma, eps = nb.getExceptionParameters(i)
            nb.setExceptionParameters(i, a, b, 0.0, sigma, eps)
        nb.updateParametersInContext(context)
        lj = group_energy(k_nb)
        return dict(file=entry, residues=residues, pieces=pieces, atoms=system.getNumParticles(),
                    heavy_rmsd=round(heavy_rmsd, 4), torsion=round(torsion, 4),
                    torsion_backbone=round(torsion_backbone, 4), lj=round(lj, 4), coulomb=round(total_nb - lj, 4),
                    potential=round(potential, 4), error="")
    except Exception as e:  # reported in the table, the run goes on
        return dict(file=entry, residues=residues, pieces=pieces, atoms="", heavy_rmsd="", torsion="",
                    torsion_backbone="", lj="", coulomb="", potential="", error=str(e).replace("\n", " ")[:300])
    finally:
        os.unlink(tmp)


def main():
    processes = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    entries = sys.argv[2:]
    if not entries:
        rows = list(csv.DictReader(open(os.path.join(ROOT, "entries.csv"))))
        entries = sorted({r["file"] for r in rows if r["dataset"] != "CD-1" and r["fit"] == "TRUE"})
    done = set()
    if os.path.exists(OUT):
        done = {r["file"] for r in csv.DictReader(open(OUT)) if not r["error"]}
    todo = [e for e in entries if e not in done and os.path.exists(os.path.join(ROOT, "chains", e + ".pdb"))]
    keep = [r for r in csv.DictReader(open(OUT))] if os.path.exists(OUT) else []
    keep = [r for r in keep if r["file"] in done]
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS)
        w.writeheader()
        w.writerows(keep)
        f.flush()
        with multiprocessing.Pool(processes) as pool:
            for k, r in enumerate(pool.imap_unordered(energies, todo), 1):
                w.writerow(r)
                f.flush()
                print(f"{k}/{len(todo)} {r['file']} {r['error'][:80]}", flush=True)


if __name__ == "__main__":
    main()
