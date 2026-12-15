"""Exact proton groups from the legacy CDK nmrshiftdb2 SDF export.

Spectrum indices are ZERO based and refer to the original atom table, including
any explicit H atoms. Multiple shifts on a heavy atom form a multiset: the
export does not establish a stereospecific assignment to its individual H's.
"""
import hashlib
import math
import re
from collections import Counter, defaultdict

from rdkit import Chem
from rdkit.Chem import inchi

REVISION = 1


def iter_sdf_blocks(path):
    with open(path, encoding="utf-8", errors="replace") as stream:
        lines = []
        for line in stream:
            if line.strip() == "$$$$":
                if lines:
                    yield "".join(lines)
                lines = []
            else:
                lines.append(line)
        if any(line.strip() for line in lines):
            yield "".join(lines)


def sdf_fields(block):
    """Read fields without letting an empty value consume the next header."""
    fields = []
    name, value = None, []
    for line in block.splitlines():
        match = re.match(r"^>\s*<([^>]+)>", line)
        if match or not line.strip():
            if name is not None:
                fields.append((name, "\n".join(value).strip()))
            name, value = (match.group(1), []) if match else (None, [])
        elif name is not None:
            value.append(line)
    if name is not None:
        fields.append((name, "\n".join(value).strip()))
    return fields


def parse_nmrshiftdb_mol(block):
    """Preserve atom order, charge, isotope and stereo; repair CDK valence only.

    This export writes the existing bond valence in V2000 columns 49-51
    (e.g. 1 for a terminal methyl carbon). RDKit consequently creates radicals
    instead of adding implicit H. Restore default valence perception for this
    specific legacy exporter. Do not rebuild the graph manually or remove H:
    either operation would lose chemistry or invalidate spectrum atom indices.
    """
    end = block.find("M  END")
    if end < 0:
        raise ValueError("Missing M  END")
    lines = block[:end + 6].splitlines()
    if len(lines) < 4:
        raise ValueError("Incomplete MOL header")
    if ("V2000" in lines[3] and lines[1].strip() == "CDKD"
            and lines[2].strip().startswith("nmrshiftdb2")):
        n_atoms = int(lines[3][:3])
        if len(lines) < n_atoms + 4:
            raise ValueError("Incomplete atom table")
        for i in range(4, 4 + n_atoms):
            if len(lines[i]) < 51:
                raise ValueError("Truncated CDK atom line")
            lines[i] = lines[i][:48] + "  0" + lines[i][51:]
    mol = Chem.MolFromMolBlock(
        "\n".join(lines) + "\n", sanitize=True, removeHs=False, strictParsing=False
    )
    if mol is None:
        raise ValueError("Invalid molecular structure")
    # Exact proton grouping requires a graph with removable H.
    # Do not silently mis-map molecules for which that assumption is false.
    if any(a.GetAtomicNum() == 1 and a.GetIsotope() for a in mol.GetAtoms()):
        raise ValueError("Isotopic H is unsupported by the group symmetry class")
    return mol



def proton_group_keys(mol):
    """Stable, stereo-aware symmetry classes scoped to the exact molecular graph.

    The graph digest also prevents tautomeric structures sharing a standard
    InChIKey from being assigned each other's proton groups.
    """
    tagged = Chem.Mol(mol)
    for atom in tagged.GetAtoms():
        atom.SetIntProp("_nmr_original_index", atom.GetIdx())
    heavy = Chem.RemoveHs(tagged)
    if any(a.GetAtomicNum() == 1 for a in heavy.GetAtoms()):
        raise ValueError("Nonremovable H is unsupported for exact proton groups")
    Chem.AssignStereochemistry(heavy, cleanIt=True, force=True)
    smiles = Chem.MolToSmiles(heavy, canonical=True, isomericSmiles=True)
    graph = hashlib.sha256(smiles.encode("utf-8")).hexdigest()
    ranks = Chem.CanonicalRankAtoms(heavy, breakTies=False, includeChirality=True)
    return {a.GetIntProp("_nmr_original_index"): f"nmrshiftdb:{graph}:{ranks[a.GetIdx()]}"
            for a in heavy.GetAtoms()}


def proton_group_keys_no_stereo(mol):
    """Stereo-agnostic variant of proton_group_keys — used as fallback when the
    NMRShiftDB molecule was stored without stereo wedge bonds.

    Enantiomers have identical 1H shifts in achiral solvents, so this fallback
    is physically correct. The key format is the same (nmrshiftdb:{hash}:{rank})
    but the hash and ranks are computed from stereo-stripped canonical SMILES.
    """
    tagged = Chem.Mol(mol)
    for atom in tagged.GetAtoms():
        atom.SetIntProp("_nmr_original_index", atom.GetIdx())
    heavy = Chem.RemoveHs(tagged)
    if any(a.GetAtomicNum() == 1 for a in heavy.GetAtoms()):
        raise ValueError("Nonremovable H is unsupported for exact proton groups")
    Chem.RemoveStereochemistry(heavy)
    smiles = Chem.MolToSmiles(heavy, canonical=True, isomericSmiles=False)
    graph = hashlib.sha256(smiles.encode("utf-8")).hexdigest()
    ranks = Chem.CanonicalRankAtoms(heavy, breakTies=False, includeChirality=False)
    return {a.GetIntProp("_nmr_original_index"): f"nmrshiftdb:{graph}:{ranks[a.GetIdx()]}"
            for a in heavy.GetAtoms()}

def spectrum_groups(mol, spectrum, stats):
    """Return complete symmetry buckets for ONE spectrum.

    A single value on a heavy atom represents its H group. Explicit-H entries
    must instead cover every attached H. Conflicting, partial and overfull
    assignments are omitted, never averaged or overwritten.
    """
    mol_h = Chem.AddHs(mol)
    keys = proton_group_keys(mol_h)
    heavy_values, explicit_values = defaultdict(list), defaultdict(dict)
    invalid = set()
    for entry in spectrum.split("|"):
        if not entry.strip():
            continue
        parts = entry.split(";")
        try:
            index = int(parts[2])
            if not 0 <= index < mol.GetNumAtoms():
                raise ValueError("Atom index outside original SDF")
            atom = mol_h.GetAtomWithIdx(index)
            if atom.GetAtomicNum() == 1:
                parents = [a.GetIdx() for a in atom.GetNeighbors() if a.GetAtomicNum() > 1]
                if len(parents) != 1:
                    raise ValueError("H has no unique parent")
                parent = parents[0]
            else:
                parent = index
        except (ValueError, IndexError):
            # An unmappable entry could belong to any group in this spectrum.
            stats["invalid_spectra"] += 1
            return {}
        try:
            shift = float(parts[0])
            if not math.isfinite(shift) or not -5.0 <= shift <= 14.0:
                raise ValueError("Invalid 1H shift")
        except ValueError:
            invalid.add(parent)
            stats["invalid_shifts"] += 1
            continue
        if atom.GetAtomicNum() == 1:
            explicit_values[parent].setdefault(index, []).append(shift)
        else:
            heavy_values[parent].append(shift)

    instances = defaultdict(list)
    assignments = {}
    for atom in mol_h.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        parent = atom.GetIdx()
        hydrogens = [a.GetIdx() for a in atom.GetNeighbors() if a.GetAtomicNum() == 1]
        if not hydrogens:
            continue
        key = keys[parent]
        instances[key].append(parent)
        values = heavy_values.get(parent, [])
        explicit = explicit_values.get(parent, {})
        if parent in invalid or (values and explicit):
            stats["inconsistent_groups"] += 1
            continue
        if explicit:
            if set(explicit) != set(hydrogens) or any(len(v) != 1 for v in explicit.values()):
                stats["incomplete_explicit_groups"] += 1
                continue
            values = [explicit[h][0] for h in hydrogens]
        elif len(values) == 1:
            values = values * len(hydrogens)
        if not values:
            continue
        if len(values) != len(hydrogens):
            stats["inconsistent_groups"] += 1
            continue
        assignments[parent] = {"n_h": len(hydrogens), "shifts": sorted(values)}

    result = {}
    for key, parents in instances.items():
        # Preserve multiplicity of equivalent sites. A partial symmetric bucket
        # cannot safely be mapped onto an arbitrary subset of query atoms.
        if all(parent in assignments for parent in parents):
            result[key] = [dict(assignments[parent], source_atom_index=parent)
                           for parent in parents]
        elif any(parent in assignments for parent in parents):
            stats["incomplete_symmetric_buckets"] += 1
    return result


def populate_exact_1h_groups(path, target, normalize_solvent, progress=None):
    """Add NMRShiftDB groups, retaining existing BMRB buckets.

    For repeated spectra, keep the first complete bucket in SDF/spectrum order.
    Never append repeated experiments as additional equivalent atoms. Source
    provenance on every record makes the selected experiment reviewable.
    """
    stats = Counter()
    examples = []
    source_hash = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            source_hash.update(chunk)
    for number, block in enumerate(iter_sdf_blocks(path), 1):
        stats["molecules_scanned"] += 1
        fields = sdf_fields(block)
        spectra = [(int(match.group(1)), value) for name, value in fields
                   if (match := re.fullmatch(r"Spectrum 1H (\d+)", name)) and value]
        if not spectra:
            continue
        stats["molecules_with_1h"] += 1
        props = dict(fields)
        source_id = props.get("nmrshiftdb2 ID", str(number))
        try:
            mol = parse_nmrshiftdb_mol(block)
            key = inchi.MolToInchiKey(Chem.RemoveHs(mol))
            if not key:
                raise ValueError("No InChIKey")
        except Exception as exc:
            stats["unreadable_molecules"] += 1
            if len(examples) < 10:
                examples.append({"id": source_id, "reason": str(exc)})
            continue
        solvent_map = {int(i): normalize_solvent(value.strip())
                       for i, value in re.findall(
                           r"(?:^|\s)(\d+):(.*?)(?=\s+\d+:|$)",
                           props.get("Solvent", ""), re.S)}
        added_molecule = False
        for spectrum_id, spectrum in sorted(spectra):
            stats["spectra_processed"] += 1
            solvent = solvent_map.get(spectrum_id, normalize_solvent("Unknown"))
            try:
                buckets = spectrum_groups(mol, spectrum, stats)
            except Exception as exc:
                stats["unreadable_spectra"] += 1
                if len(examples) < 10:
                    examples.append({"id": source_id, "spectrum": spectrum_id, "reason": str(exc)})
                continue
            if not buckets:
                continue
            destination = target.setdefault(key, {}).setdefault(solvent, {})
            for heavy_key, records in buckets.items():
                if heavy_key in destination:
                    stats["existing_buckets_preserved"] += 1
                    continue
                for record in records:
                    record.update(source="nmrshiftdb2", source_id=source_id,
                                  spectrum_index=spectrum_id)
                destination[heavy_key] = records
                stats["buckets_added"] += 1
                stats["groups_added"] += len(records)
                stats["protons_added"] += sum(r["n_h"] for r in records)
                if solvent != "Unreported":
                    stats["groups_with_reported_solvent_added"] += len(records)
                added_molecule = True
        stats["source_molecules_contributing"] += added_molecule
        if progress and stats["molecules_with_1h"] % 2000 == 0:
            progress(dict(stats))
    return {"revision": REVISION, "source_sha256": source_hash.hexdigest(),
            "counts": dict(stats), "skipped_examples": examples}
