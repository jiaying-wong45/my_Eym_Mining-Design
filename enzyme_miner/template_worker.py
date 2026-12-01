"""Run PDBFixer using the optional OpenMM Python environment."""

import sys
from pathlib import Path

import numpy as np
from openmm import (
    Context, CustomExternalForce, CustomNonbondedForce, HarmonicAngleForce, HarmonicBondForce,
    LocalEnergyMinimizer, Platform, System, VerletIntegrator, unit,
)
from openmm.app import Modeller, PDBFile
from pdbfixer import PDBFixer

BACKBONE = ("N", "CA", "C", "O")
RESIDUES = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    strict=True,
))


def build_backbone(fixer, anchors):
    # Use the pinned PDBFixer worker's initial loop placement, then refine only the backbone.
    topology, positions, _, _ = fixer._addAtomsToTopology(True, False)
    model = Modeller(topology, positions)
    model.delete(atom for atom in topology.atoms() if atom.name not in BACKBONE)
    coordinates = model.positions.value_in_unit(unit.nanometer)
    original = set(anchors)
    relaxed = {position for position in range(1, model.topology.getNumResidues() + 1)
               if any(neighbor not in original for neighbor in range(position - 2, position + 3))}
    system = System()
    bonds, angles = HarmonicBondForce(), HarmonicAngleForce()
    restraints = CustomExternalForce("k*((x-x0)^2+(y-y0)^2+(z-z0)^2)/2")
    for parameter in ("k", "x0", "y0", "z0"):
        restraints.addPerParticleParameter(parameter)
    repulsion = CustomNonbondedForce("0.5*5000*step(0.26-r)*(0.26-r)^2")
    repulsion.setNonbondedMethod(CustomNonbondedForce.CutoffNonPeriodic)
    repulsion.setCutoffDistance(0.26)
    for residue in model.topology.residues():
        position = int(residue.id)
        for atom in residue.atoms():
            system.addParticle(12.0)
            repulsion.addParticle([])
            strength = 80.0 if position not in original else 2000.0 if position in relaxed else 16000.0
            restraints.addParticle(atom.index, [strength, *coordinates[atom.index]])
    for atom1, atom2 in model.topology.bonds():
        repulsion.addExclusion(atom1.index, atom2.index)
    previous = None
    for residue in model.topology.residues():
        n, ca, c, o = (next(atom.index for atom in residue.atoms() if atom.name == name) for name in BACKBONE)
        bonds.addBond(n, ca, 0.146, 400000.0)
        bonds.addBond(ca, c, 0.152, 400000.0)
        bonds.addBond(c, o, 0.123, 400000.0)
        angles.addAngle(n, ca, c, np.radians(111.0), 500.0)
        angles.addAngle(ca, c, o, np.radians(121.0), 500.0)
        if previous is not None:
            prev_ca, prev_c = previous
            bonds.addBond(prev_c, n, 0.133, 500000.0)
            if int(residue.id) in relaxed:
                bonds.addBond(prev_ca, ca, 0.380, 12000.0)
            angles.addAngle(prev_ca, prev_c, n, np.radians(116.0), 500.0)
            angles.addAngle(prev_c, n, ca, np.radians(122.0), 500.0)
        previous = ca, c
    for force in (bonds, angles, restraints, repulsion):
        system.addForce(force)
    integrator = VerletIntegrator(0.001)
    context = Context(system, integrator, Platform.getPlatformByName("CPU"))
    context.setPositions(model.positions)
    LocalEnergyMinimizer.minimize(context, tolerance=8.0, maxIterations=500)
    return model.topology, context.getState(getPositions=True).getPositions()


def main():
    source, output = map(Path, sys.argv[1:3])
    backbone_only = sys.argv[3:] == ["--backbone-only"]
    sequence = sys.stdin.read().strip()
    fixer = PDBFixer(filename=str(source), platform=Platform.getPlatformByName("CPU"))
    positions = [int(residue.id) for residue in fixer.topology.residues()]
    boundaries = [0, *positions, len(sequence) + 1]
    fixer.missingResidues = {
        (0, index): [RESIDUES[residue] for residue in sequence[left:right - 1]]
        for index, (left, right) in enumerate(zip(boundaries, boundaries[1:])) if right - left > 1
    }
    fixer.findMissingAtoms()
    if backbone_only:
        topology, positions = build_backbone(fixer, positions)
    else:
        fixer.addMissingAtoms(seed=2026)
        topology, positions = fixer.topology, fixer.positions
    residues = list(topology.residues())
    if [residue.name for residue in residues] != [RESIDUES[residue] for residue in sequence]:
        raise ValueError("Reconstructed residues differ from the target sequence")
    coordinates = np.asarray(positions.value_in_unit(unit.angstrom))
    indices = [atom.index for atom in topology.atoms() if atom.name == "CA"]
    ca_distances = np.linalg.norm(np.diff(coordinates[indices], axis=0), axis=1)
    if (len(indices) != len(sequence) or not np.isfinite(coordinates).all()
            or not np.all((ca_distances > 2.5) & (ca_distances < 4.8))):
        raise SystemExit(3)
    if backbone_only:
        nitrogens = [atom.index for atom in topology.atoms() if atom.name == "N"]
        carbons = [atom.index for atom in topology.atoms() if atom.name == "C"]
        peptide_distances = np.linalg.norm(coordinates[nitrogens[1:]] - coordinates[carbons[:-1]], axis=1)
        if not np.all((peptide_distances > 1.18) & (peptide_distances < 1.55)):
            raise SystemExit(3)
    with output.open("w", encoding="ascii") as handle:
        PDBFile.writeFile(topology, positions, handle)


if __name__ == "__main__":
    main()
