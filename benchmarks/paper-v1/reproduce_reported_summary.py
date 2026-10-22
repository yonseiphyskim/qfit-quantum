#!/usr/bin/env python3
"""Reproduce reported-table arithmetic, NOT the validity of the old metrics."""
import csv,json
from pathlib import Path

def summarize(path):
    with Path(path).open() as handle:
        rows=list(csv.DictReader(handle))
    return {'status':'reported_table_only; known incompatible metric aggregations',
            'n':len(rows),
            'reported_RSCC_improved':sum(float(r['Qfit-quantum RSCC'])>float(r['Qfit-ligand RSCC']) for r in rows),
            'reported_strain_lower':sum(float(r['Qfit-quantum strain'])<float(r['qFit-ligand Strain']) for r in rows),
            'reported_EDIAm_lower':sum(float(r['Qfit-quantum EDIAm'])<float(r['Qfit-ligand EDIAm']) for r in rows),
            'matched_conformer_counts':sum(r['Qfit-quantum Number of Conformers']==r['Qfit-ligand Number of Conformers'] for r in rows),
            'quantum_conformer_count_le3':sum(float(r['Qfit-quantum Number of Conformers'])<=3 for r in rows)}

if __name__=='__main__':
    print(json.dumps(summarize(Path(__file__).with_name('reported_xray83.csv')),indent=2))
