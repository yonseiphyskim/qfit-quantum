"""CCD topology and exact-coordinate MOL2 conversion used in the benchmark."""
from pathlib import Path
import hashlib
import gemmi
from rdkit import Chem
from openbabel import openbabel as ob

def make_mol2(atoms,resname,key,ccd_file,allow_4m9_oxt=False):
 p=Path(ccd_file)
 block=gemmi.cif.read_file(str(p)).sole_block();a=list(block.find('_chem_comp_atom.',['atom_id','type_symbol','charge']));bb=list(block.find('_chem_comp_bond.',['atom_id_1','atom_id_2','value_order']))
 heavy=[(gemmi.cif.as_string(x[0]),str(x[1]).title(),int(x[2])) for x in a if str(x[1]) not in ('H','D')]
 if gemmi.cif.as_string(block.find_value('_chem_comp.id')) != resname:raise ValueError('CCD residue identity mismatch')
 if {x[0] for x in heavy}!=set(atoms):
  missing={x[0] for x in heavy}-set(atoms);extra=set(atoms)-{x[0] for x in heavy}
  leaving={gemmi.cif.as_string(x[0]) for x in block.find('_chem_comp_atom.',['atom_id','pdbx_leaving_atom_flag']) if str(x[1])=='Y'}
  if not(allow_4m9_oxt and resname=='4M9' and missing=={'OXT'} and not extra and missing<=leaving):
   raise ValueError('CCD vs final PDB atom names mismatch: '+resname)
  heavy=[x for x in heavy if x[0] in atoms]
 rw=Chem.RWMol();idx={}
 for name,el,charge in heavy:
  at=Chem.Atom(el);at.SetFormalCharge(charge);idx[name]=rw.AddAtom(at)
 orders={'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE,'AROM':Chem.BondType.AROMATIC}
 for row in bb:
  x,y=gemmi.cif.as_string(row[0]),gemmi.cif.as_string(row[1]);order=str(row[2])
  if x in idx and y in idx:rw.AddBond(idx[x],idx[y],orders[order])
 mol=rw.GetMol();Chem.SanitizeMol(mol);conf=Chem.Conformer(len(heavy))
 for name,i in idx.items():conf.SetAtomPosition(i,tuple(float(atoms[name][j:j+8]) for j in [30,38,46]))
 mol.AddConformer(conf);conv=ob.OBConversion();conv.SetInAndOutFormats('mol','mol2');om=ob.OBMol()
 if not conv.ReadString(om,Chem.MolToMolBlock(mol)):raise ValueError('OpenBabel mol read failed')
 s=conv.WriteString(om);lines=[];in_atoms=False;rename=False
 for l in s.splitlines():
  if rename:l=key;rename=False
  if l=='@<TRIPOS>MOLECULE':rename=True
  if l.startswith('@<TRIPOS>'):in_atoms=l=='@<TRIPOS>ATOM';lines.append(l);continue
  if in_atoms and l.strip():
   x=l.split();i=int(x[0])-1;name=heavy[i][0];x[1]=name
   if max(abs(float(x[2+j])-float(atoms[name][pos:pos+8])) for j,pos in enumerate([30,38,46]))>1e-6:raise ValueError('OpenBabel reordered/changed coordinates')
   l=' '.join(x)
  lines.append(l)
 return '\n'.join(lines)+'\n',p,{'method':'RCSB CCD heavy-atom graph -> RDKit mol -> OpenBabel MOL2; no H added, no geometry optimization','ccd_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'smiles':Chem.MolToSmiles(Chem.RemoveHs(mol),isomericSmiles=False)}
