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
   residues are built; random seed 1, so that runs repeat) and the
   hydrogens at pH 7.
3. In vacuum, without cutoff and with a dielectric constant of 1, as the
   thesis's GROMOS energies: the hydrogens and the added heavy atoms are
   minimized with the deposited heavy atoms fixed, then every atom with the
   deposited heavy atoms restrained to their positions (4184 kJ/(mol nm^2),
   10 kcal/(mol A^2)), which relieves the clashes a force field finds in
   deposited coordinates; `heavy_rmsd` (A) says how far the deposited heavy
   atoms moved.
4. Energies, without the restraints:
   - torsion: the dihedral terms (PeriodicTorsionForce, proper and improper)
     as sum k cos(n phi - delta), that is without the constant k of each term,
     which depends only on the number of dihedrals; `torsion_backbone` is
     the part of the proper dihedrals about the N-CA and CA-C bonds (the
     backbone angles phi and psi, which the R engine's DGtor describes);
   - lj and coulomb: the Lennard-Jones and Coulomb terms of the
     NonbondedForce (all pairs, 1-4 pairs scaled as the force field
     defines); Lennard-Jones is the nonbonded energy with every charge set to
     zero, Coulomb the rest;
   - electrostatic interaction between residues that are not neighbours in
     the chain (|i - j| >= 2), the pairs the R engine's DGel counts (its
     C-alpha distance of at least 4 A leaves out a residue and its
     neighbours, 3.8 A apart): coulomb_nonlocal, the Coulomb energy of the
     atom pairs of such residues in vacuum; gb_nonlocal, the response of the
     solvent to the same pairs in the generalized Born implicit solvent of
     Amber (GBn2, implicit/gbn2.xml; solute dielectric 1, solvent 78.5, no
     salt; same coordinates); coulomb_gb = coulomb_nonlocal + gb_nonlocal,
     their interaction in water, screened by the solvent. gb_self (the Born
     solvation of every charge on its own) and gb_nonpolar (the surface
     term) are the other terms of the GB force; they depend on the burial of
     each atom, not on its partners.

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
          "coulomb_nonlocal", "gb_nonlocal", "coulomb_gb", "gb_self", "gb_nonpolar", "potential", "error"]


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
        fixer.addMissingAtoms(seed=1)
        fixer.addMissingHydrogens(7.0)
        ff = app.ForceField("amber14-all.xml")
        system = ff.createSystem(fixer.topology, nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
        import numpy as np
        for k, force in enumerate(system.getForces()):
            force.setForceGroup(min(k, 30))
        atoms = list(fixer.topology.atoms())
        # Heavy atoms of the deposited file (chain piece, residue number and
        # insertion code, atom name); PDBFixer keeps the residue identifiers.
        deposited = {(l[21], l[22:27].strip(), l[12:16].strip()) for l in text.splitlines() if l.startswith("ATOM  ")}
        heavy = [i for i, a in enumerate(atoms) if a.element is not None and a.element.symbol != "H"
                 and (a.residue.chain.id, (a.residue.id + a.residue.insertionCode).strip(), a.name) in deposited]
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
        coulomb = total_nb - lj

        # Generalized Born (GBn2) on the same coordinates.
        gsystem = app.ForceField("amber14-all.xml", "implicit/gbn2.xml").createSystem(
            fixer.topology, nonbondedMethod=app.NoCutoff, constraints=None)
        gforces = gsystem.getForces()
        for k, force in enumerate(gforces):
            force.setForceGroup(min(k, 30))
        k_gb = [k for k, f in enumerate(gforces) if isinstance(f, openmm.CustomGBForce)][0]
        gb = gforces[k_gb]
        terms = [gb.getEnergyTermParameters(j) for j in range(gb.getNumEnergyTerms())]
        pair_type = openmm.CustomGBForce.ParticlePairNoExclusions
        role = ["pair" if t == pair_type and "charge1" in e else "self" if "charge^2" in e else "nonpolar"
                for e, t in terms]
        gxyz = [openmm.Vec3(*p) for p in xyz.tolist()] * unit.nanometer
        # Residue of every atom; the pairs within a residue and between
        # neighbouring residues are excluded from the pair term.
        res_of = np.array([a.residue.index for a in atoms])
        members = {}
        for i, r in enumerate(res_of):
            members.setdefault(int(r), []).append(i)
        for r in sorted(members):
            own, after = members[r], members.get(r + 1, [])
            for x in range(len(own)):
                for y in own[x + 1:] + after:
                    gb.addExclusion(own[x], y)

        def gb_term(name):
            # The GB force with only the terms of one role, the pair term
            # over the non-excluded pairs (a new context: expressions cannot
            # be changed in an existing one).
            for j, (e, t) in enumerate(terms):
                kind = openmm.CustomGBForce.ParticlePair if role[j] == "pair" else t
                gb.setEnergyTermParameters(j, e if role[j] == name else "0", kind)
            c = openmm.Context(gsystem, openmm.VerletIntegrator(0.001), platform, {"Threads": "1"})
            c.setPositions(gxyz)
            s = c.getState(getEnergy=True, groups={min(k_gb, 30)})
            return s.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

        gb_self, gb_nonlocal, gb_nonpolar = gb_term("self"), gb_term("pair"), gb_term("nonpolar")
        # Coulomb energy of the same pairs in vacuum, row by row.
        at = [gb.getPerParticleParameterName(j) for j in range(gb.getNumPerParticleParameters())].index("charge")
        charge = np.array([gb.getParticleParameters(i)[at] for i in range(gb.getNumParticles())])
        coulomb_nonlocal = 0.0
        for i in range(len(xyz) - 1):
            j = np.arange(i + 1, len(xyz))
            j = j[np.abs(res_of[j] - res_of[i]) >= 2]
            if len(j):
                d = np.sqrt(np.sum((xyz[j] - xyz[i]) ** 2, axis=1))
                coulomb_nonlocal += float(138.935485 * charge[i] * np.sum(charge[j] / d))
        return dict(file=entry, residues=residues, pieces=pieces, atoms=system.getNumParticles(),
                    heavy_rmsd=round(heavy_rmsd, 4), torsion=round(torsion, 4),
                    torsion_backbone=round(torsion_backbone, 4), lj=round(lj, 4), coulomb=round(coulomb, 4),
                    coulomb_nonlocal=round(coulomb_nonlocal, 4), gb_nonlocal=round(gb_nonlocal, 4),
                    coulomb_gb=round(coulomb_nonlocal + gb_nonlocal, 4), gb_self=round(gb_self, 4),
                    gb_nonpolar=round(gb_nonpolar, 4), potential=round(potential, 4), error="")
    except Exception as e:  # reported in the table, the run goes on
        return dict(file=entry, residues=residues, pieces=pieces, atoms="", heavy_rmsd="", torsion="",
                    torsion_backbone="", lj="", coulomb="", coulomb_nonlocal="", gb_nonlocal="", coulomb_gb="", gb_self="",
                    gb_nonpolar="", potential="",
                    error=str(e).replace("\n", " ")[:300])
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
        # Rows without the generalized Born columns predate them: recalculated.
        done = {r["file"] for r in csv.DictReader(open(OUT)) if not r["error"] and r.get("coulomb_gb")}
    todo = [e for e in entries if e not in done and os.path.exists(os.path.join(ROOT, "chains", e + ".pdb"))]
    keep = [r for r in csv.DictReader(open(OUT))] if os.path.exists(OUT) else []
    keep = [{k: r.get(k, "") for k in FIELDS} for r in keep if r["file"] in done]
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
