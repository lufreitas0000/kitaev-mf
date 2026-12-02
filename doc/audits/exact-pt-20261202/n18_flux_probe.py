"""Measure every plaquette on an independently recovered N=18 spin ground subspace."""

import json
import numpy as np
from scipy.sparse.linalg import eigsh

from parity_probe import operators


def audit():
    h,plaquettes,_=operators(3,3)
    h=h.real.tocsr()
    parity=np.array([i.bit_count()%2 for i in range(h.shape[0])])
    found=[]; sector_records=[]
    for sector in (0,1):
        indices=np.flatnonzero(parity==sector)
        block=h[indices][:,indices].tocsr()
        values,vectors=eigsh(block,k=8,ncv=64,tol=1e-12,which='SA',
                              v0=np.random.default_rng(101).normal(size=len(indices)))
        order=np.argsort(values)
        values,vectors=values[order],vectors[:,order]
        count=int(np.sum(abs(values-values[0])<1e-8))
        basis=np.zeros((h.shape[0],count))
        basis[indices]=vectors[:,:count]
        found.append((values[:count],basis))
        sector_records.append({'global_Z_parity':sector,'ground_count':count,
                               'ground_energies':values[:count].tolist()})
    e0=min(float(e[0]) for e,_ in found)
    ground=np.column_stack([b[:,abs(e-e0)<1e-8] for e,b in found])
    assert ground.shape[1]==3
    assert np.linalg.norm(ground.T@ground-np.eye(3))<1e-10
    residual=float(np.linalg.norm(h@ground-e0*ground))
    assert residual<1e-9
    plaquette_records=[]
    for index,w in enumerate(plaquettes):
        block=ground.T@(w@ground)
        error=float(np.linalg.norm(w@ground-ground))
        assert error<1e-9
        plaquette_records.append({'x':index//3,'y':index%3,
                                  'restricted_eigenvalues':np.linalg.eigvalsh(block).tolist(),
                                  'W_minus_I_ground_action_norm':error})
    return {'candidate_sha':'3439378d4738b66efa8f0056cd83353951ccb31b',
            'N':18,'independent_ground_energy_per_site':e0/18,
            'ground_count':ground.shape[1],'ground_residual':residual,
            'global_Z_parity_sectors':sector_records,'plaquettes':plaquette_records,
            'conclusion':'all nine W_p act as +I on the complete recovered ground subspace',
            'numpy_version':np.__version__}


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
