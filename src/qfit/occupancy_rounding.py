"""Minimal repair of PDB-precision occupancy excess after redistribution."""
from decimal import Decimal

def repair_values(original, retained, cutoff):
    q={a:Decimal(str(v)) for a,v in retained.items()}
    total=sum(q.values())
    if total==Decimal('1'):return q,[]
    # This repair is only for precision-scale excess, never an arbitrary
    # renormalization of an incomplete or invalid ligand model.
    if total<1 or total-1>Decimal('0.005')*len(q)+Decimal('0.000001'):
        raise ValueError('Occupancy deviation is not a small rounding excess')
    source={a:Decimal(str(original[a])) for a in q}
    denom=sum(source.values());ideal={a:v/denom for a,v in source.items()}
    corrections=[]
    while sum(q.values())>1:
        eligible=[a for a in q if q[a]-Decimal('.01')>=Decimal(str(cutoff))]
        if not eligible:raise ValueError('Rounding repair would cross occupancy cutoff')
        # Greatest positive rounding residual yields the least squared error
        # after reducing one hundredth. Altloc order resolves exact ties.
        a=min(eligible,key=lambda a:(-(q[a]-ideal[a]),a))
        old=q[a];q[a]-=Decimal('.01')
        corrections.append({'altloc':a,'from':float(old),'to':float(q[a]),'ideal_before_rounding':float(ideal[a])})
    if sum(q.values())!=1:raise ValueError('Occupancies do not lie on the PDB 0.01 grid')
    return q,corrections
