"""Compare Rust CIP assignments with RDKit, using both enantiomers."""
import json
import os
import subprocess
import tempfile
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem, rdCIPLabeler

CASES = [
    'F[C@](Cl)(Br)I', 'C[C@@H](O)C(=O)O', 'N[C@@H](CS)C(O)=O',
    'C[C@H](F)O', 'C[C@@H](O)[C@H](F)Cl', 'NC(=O)[C@H](O)C#N',
    'Cl[C@H](C=C)CC', 'N[C@H](C#C)C(=C)C', 'OC[C@@H](O)[C@H](O)CO',
    'CC[C@H](C)C(=O)O','C[C@H](F)C1CCCC1','C[C@H]1CCCCO1',
    'C[C@H](Cc1ccccc1)c1ccccc1','O[C@@H](C1CC1)C1CCC1',
    'OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O',
    'O=C(O)[C@@H](N)Cc1ccccc1','CO[C@@H](C(=O)O)C1CC1',
    'OC[C@@H]1O[C@H](O[C@]2(CO)O[C@H](CO)[C@H](O)[C@H]2O)[C@@H](O)[C@H](O)[C@H]1O',
    'CC(O)C','CC(C)C(O)(C)C','C1CCCCC1',
]


def compare(mol, file):
    for a in mol.GetAtoms():
        a.ClearProp('_CIPCode')
    Chem.AssignStereochemistryFrom3D(mol)
    rdCIPLabeler.AssignCIPLabels(mol)
    expected = {a.GetIdx(): a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}
    Chem.MolToMolFile(mol, str(file))
    result = subprocess.run([os.environ.get('ARIADNE_STUDIO_BIN', 'ariadne-studio'),
        'run', str(file), '-c', 'rsa -explicit', '--json'], check=True, stdout=subprocess.PIPE)
    rows = json.loads(result.stdout)['payload']
    actual = {r['site']: r['stereo'] for r in rows}
    return expected, actual


def sucrose(res):
    # Independent path from the Olex2 sample header to a Cartesian XYZ
    # cloud, then RDKit connectivity perception, with no Studio bond list.
    import gemmi
    from rdkit.Chem import rdDetermineBonds
    labs, lines = [], []
    for line in res.read_text().splitlines():
        cols = line.split()
        if not cols:
            continue
        if cols[0].upper() == 'CELL':
            cell = gemmi.UnitCell(*map(float, cols[2:8]))
        elif cols[0].upper() == 'SFAC':
            elements = cols[1:]
        elif cols[0].upper() in ('HKLF', 'END'):
            break
        elif (len(cols) >= 7 and cols[0][0] in 'COH' and cols[0][1:2].isdigit()
              and cols[1].isdigit()):
            x = cell.orthogonalize(gemmi.Fractional(*map(float, cols[2:5])))
            lines.append(f'{elements[int(cols[1])-1]} {x.x} {x.y} {x.z}')
            labs.append(cols[0])
    mol = Chem.MolFromXYZBlock(f"{len(lines)}\nsucrose\n"+'\n'.join(lines)+'\n')
    rdDetermineBonds.DetermineBonds(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    rdCIPLabeler.AssignCIPLabels(mol)
    expected = {labs[a.GetIdx()]: a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}
    rows = json.loads(subprocess.check_output([os.environ.get('ARIADNE_STUDIO_BIN', 'ariadne-studio'),
                        'run', str(res), '-c', 'rsa', '--json']))['payload']
    actual = {r['atom']: r['stereo'] for r in rows}
    print('sucrose', expected)
    assert len(expected) == 9 and expected == actual, actual


def main():
    import argparse
    cli = argparse.ArgumentParser()
    cli.add_argument('--sucrose-res', type=Path)
    args = cli.parse_args()
    if args.sucrose_res:
        sucrose(args.sucrose_res)
    issues, count = 0, 0
    with tempfile.TemporaryDirectory() as temp:
        for i, case in enumerate(CASES):
            mol = Chem.AddHs(Chem.MolFromSmiles(case))
            assert AllChem.EmbedMolecule(mol, randomSeed=13+i) == 0
            AllChem.UFFOptimizeMolecule(mol)
            for hand in range(2):
                expected, actual = compare(mol, Path(temp)/'comparison.mol')
                count += len(expected)
                if actual != expected:
                    print(case, hand, 'RDKit', expected, 'Studio', actual)
                    issues += 1
                c = mol.GetConformer()
                for j, (x, y, z) in enumerate(c.GetPositions()):
                    c.SetAtomPosition(j, (-x, y, z))
    print(f'{2*len(CASES)} molecules, {count} assignments, {issues} disagreements')
    assert issues == 0


if __name__ == '__main__':
    main()
