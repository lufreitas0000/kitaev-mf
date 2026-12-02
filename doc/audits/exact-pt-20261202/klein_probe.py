"""Physical-spin Klein operator identities and magnetic-seed domain witnesses."""

import json
import numpy as np
from scipy import sparse
from scipy.linalg import eigvalsh

from parity_probe import word
from kitaev_mf.domain.lattice import make_honeycomb_supercell,make_honeycomb_4site_rectangular
from kitaev_mf.services.phase_stability import (
    klein_sublattice_labels,make_magnetic_order_seed,classify_magnetic_order,
    verify_klein_duality_invariance,
)

LABELS=('I','X','Y','Z')


def graph_colors(cell):
    colors={0:0}
    changed=True
    while changed:
        changed=False
        for bond in cell.bonds:
            a,b,g=bond.sublattice_i,bond.sublattice_j,bond.bond_type
            if a in colors and b not in colors:
                colors[b]=colors[a]^g; changed=True
            elif b in colors and a not in colors:
                colors[a]=colors[b]^g; changed=True
            elif a in colors and b in colors and (colors[a]^colors[b])!=g:
                return None,{'site_i':a,'site_j':b,'bond_type':g}
    assert len(colors)==cell.num_sublattices
    return tuple(LABELS[colors[i]] for i in range(cell.num_sublattices)),None


def hamiltonian(cell,k,j):
    n=cell.num_sublattices
    h=sparse.csr_matrix((1<<n,1<<n),dtype=complex)
    for bond in cell.bonds:
        for axis in range(3):
            coefficient=j[bond.bond_type-1]+(k[bond.bond_type-1] if axis==bond.bond_type-1 else 0.)
            h+=coefficient*word(n,((bond.sublattice_i,'xyz'[axis]),(bond.sublattice_j,'xyz'[axis])))
    return h


def audit():
    cell=make_honeycomb_supercell(2,2)
    colors,error=graph_colors(cell)
    assert error is None and colors==klein_sublattice_labels(cell)[0]
    factors=tuple((i,label.lower()) for i,label in enumerate(colors) if label!='I')
    unitary=word(8,factors)
    assert (unitary@unitary-sparse.eye(256)).nnz==0
    exact_cases=[]
    for k,j in (([-1.]*3,[.375]*3),([-.75]*3,[-.25]*3),([-2.]*3,[1.]*3),
                 ([-1.,-.75,-1.25],[.25,-.125,.375])):
        h=hamiltonian(cell,k,j)
        kd=[ka+2*ja for ka,ja in zip(k,j)]
        jd=[-ja for ja in j]
        dual=hamiltonian(cell,kd,jd)
        difference=unitary@h@unitary-dual
        difference.eliminate_zeros()
        assert difference.nnz==0
        original_spectrum=eigvalsh(h.toarray())
        dual_spectrum=eigvalsh(dual.toarray())
        spectral_error=float(np.max(abs(original_spectrum-dual_spectrum)))
        assert spectral_error<1e-11
        exact_cases.append({'K':k,'J':j,'dual_K':kd,'dual_J':jd,
                            'exact_operator_nonzero_difference_entries':difference.nnz,
                            'full_256_level_spectrum_max_error':spectral_error,
                            'ground_count':int(np.sum(abs(original_spectrum-original_spectrum[0])<1e-9))})
    incompatible=[]
    for n1,n2 in ((2,3),(3,2),(3,3)):
        graph=make_honeycomb_supercell(n1,n2)
        _,conflict=graph_colors(graph)
        assert conflict is not None
        try:
            klein_sublattice_labels(graph)
        except ValueError as error:
            incompatible.append({'shape':[n1,n2],'graph_conflict':conflict,'API_rejection':str(error)})
        else:
            raise AssertionError('Incompatible periodic Klein coloring accepted')
    seed_cases=[]
    for graph in (make_honeycomb_4site_rectangular(),cell):
        for axis in ('x','y','z'):
            for order in ('fm','neel','stripy','zigzag'):
                state=make_magnetic_order_seed(graph,order,axis=axis)
                observed=classify_magnetic_order(state,graph)
                magnetization=state.V[:,0,1:]
                signatures=[]
                for component in (1,2,3):
                    signatures.append(float(np.mean([np.dot(magnetization[b.sublattice_i],magnetization[b.sublattice_j])
                                                      for b in graph.bonds if b.bond_type==component])))
                assert np.max(abs(np.linalg.norm(magnetization,axis=1)-1))==0
                assert np.max(abs(state.V@state.V+np.eye(4)))==0
                seed_cases.append({'cell':graph.name,'axis':axis,'requested_order':order,'reported_order':observed,
                                   'independent_bond_signatures_xyz':signatures,
                                   'local_spin_magnetizations':magnetization.tolist()})
    rectangular=[]
    graph=make_honeycomb_4site_rectangular()
    for axis in ('x','y','z'):
        state=make_magnetic_order_seed(graph,'fm',axis=axis)
        report=verify_klein_duality_invariance(graph,-1.,-.25,state,k_grid_shape=(4,4))
        rectangular.append({'axis':axis,'energy_original_per_site':report.energy_orig_per_site,
                             'energy_transformed_per_site':report.energy_dual_per_site,
                             'energy_difference':report.energy_diff,'spectrum_error':report.max_spectral_diff,
                             'Oz_mixing_norm':report.oz_mixing_norm,'reported_original_order':report.order_orig,
                             'reported_transformed_order':report.order_dual})
    assert all(c['requested_order']==c['reported_order'] for c in seed_cases if c['cell']==cell.name)
    assert any(c['requested_order']!=c['reported_order'] for c in seed_cases if c['cell']==graph.name)
    return {'candidate_sha':'3439378d4738b66efa8f0056cd83353951ccb31b',
            'physical_8site_colors':colors,'physical_spin_operator_cases':exact_cases,
            'incompatible_periodic_cells':incompatible,'seed_order_cases':seed_cases,
            'rectangular_FM_duality_cases':rectangular,'numpy_version':np.__version__}


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
