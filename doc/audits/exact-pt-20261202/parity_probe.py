"""Full small-torus spin spectra versus parity-selected matter Fock spectra."""

import json
import hashlib
from pathlib import Path
import sys
import numpy as np
from scipy import sparse
from scipy.linalg import eigvalsh

from kitaev_mf.services.exact_pt_contracts import (
    FOUR_TWISTS, build_links_for_flux_mask, evaluate_torus_parity_sector,
    is_occupation_vector_physical, enumerate_exhaustive_torus_flux_sectors,
)


def word(n, factors):
    indices = np.arange(1<<n)
    flip = sum(1<<i for i,a in factors if a in 'xy')
    z = sum(1<<i for i,a in factors if a in 'yz')
    phases = (1j**(flip&z).bit_count())*np.array([(-1)**(int(k)&z).bit_count() for k in indices])
    return sparse.coo_matrix((phases,(indices^flip,indices)),shape=(1<<n,1<<n)).tocsr()


def operators(nx,ny):
    n=2*nx*ny
    def site(x,y,s):
        return 2*((x%nx)*ny+y%ny)+s
    h=sparse.csr_matrix((1<<n,1<<n),dtype=complex)
    plaquettes=[]
    for x in range(nx):
        for y in range(ny):
            for dx,dy,a in ((0,0,'z'),(1,0,'x'),(0,1,'y')):
                h-=word(n,((site(x,y,0),a),(site(x+dx,y+dy,1),a)))
            plaquettes.append(word(n,((site(x,y,0),'x'),(site(x,y,1),'y'),
                                      (site(x-1,y,0),'z'),(site(x-1,y+1,1),'x'),
                                      (site(x-1,y+1,0),'y'),(site(x,y+1,1),'z'))))
    eye=sparse.eye(1<<n,format='csr',dtype=complex)
    product=eye.copy()
    for w in plaquettes:
        assert (w@w-eye).nnz==0 and (w@h-h@w).nnz==0
        product=product@w
    assert (product-eye).nnz==0
    return h,plaquettes,eye


def spin_sector_spectrum(h,plaquettes,eye,mask):
    projector=eye.copy()
    for k,w in enumerate(plaquettes):
        projector=projector@(eye+(-1 if mask>>k&1 else 1)*w)*0.5
    projector=projector.tocsc()
    projector.eliminate_zeros()
    # Monomial stabilizer orbits have disjoint supports. One normalized nonzero
    # projector column per support supplies an orthonormal sector basis.
    visited=np.zeros(h.shape[0],dtype=bool)
    rows,cols,data=[],[],[]
    count=0
    for col in range(h.shape[0]):
        if visited[col]:
            continue
        start,end=projector.indptr[col:col+2]
        support=projector.indices[start:end]
        values=projector.data[start:end]
        visited[col]=True
        if len(support)==0:
            continue
        visited[support]=True
        rows.extend(support); cols.extend([count]*len(support))
        data.extend(values/np.linalg.norm(values))
        count+=1
    basis=sparse.coo_matrix((data,(rows,cols)),shape=(h.shape[0],count)).tocsr()
    assert count==round(projector.diagonal().sum().real)
    assert np.linalg.norm((basis.getH()@basis-sparse.eye(count)).data)<1e-12
    assert np.linalg.norm((projector@basis-basis).data)<1e-12
    block=(basis.getH()@h@basis).toarray()
    assert np.linalg.norm((h@basis-basis@sparse.csr_matrix(block)).data)<1e-10
    return eigvalsh(block),count


def matter_spectrum(nx,ny,u,bc):
    sec=evaluate_torus_parity_sector(nx,ny,u,bc)
    values=[]
    for bits in range(1<<(nx*ny)):
        occ=[(bits>>j)&1 for j in range(nx*ny)]
        if is_occupation_vector_physical(occ,sec):
            values.append(sec.e_vac+np.dot(occ,sec.singular_values))
    values=np.sort(values)
    assert len(values)==1<<(nx*ny-1)
    assert abs(values[0]-sec.e_phys)<1e-10
    assert np.sum(abs(values-values[0])<1e-9)==sec.gs_degeneracy
    return values


def audit(nx,ny):
    h,plaquettes,eye=operators(nx,ny)
    sectors=[]; all_spin=[]; all_matter=[]; gauge_errors=[]
    for mask in range(1<<(nx*ny)):
        if mask.bit_count()%2:
            continue
        spin,rank=spin_sector_spectrum(h,plaquettes,eye,mask)
        matter=[]
        for bc in FOUR_TWISTS:
            u=build_links_for_flux_mask(mask,nx,ny,bc_twist=bc)
            levels=matter_spectrum(nx,ny,u,bc)
            matter.extend(levels)
            if mask in (0,3):
                for sublattice in ('A','B'):
                    changed=u.copy()
                    if sublattice=='A':
                        changed[0,0,:]*=-1
                    else:
                        changed[0,0,0]*=-1; changed[-1,0,1]*=-1; changed[0,-1,2]*=-1
                    gauge_errors.append(float(np.max(np.abs(levels-matter_spectrum(nx,ny,changed,bc)))))
        matter=np.sort(matter)
        assert rank==len(matter)
        error=float(np.max(np.abs(spin-matter)))
        assert error<1e-10
        sectors.append({'flux_mask':mask,'vison_count':mask.bit_count(),'dimension':rank,
                        'spectrum_max_error':error,'ground_energy':float(spin[0]),
                        'ground_degeneracy':int(np.sum(abs(spin-spin[0])<1e-9))})
        all_spin.extend(spin); all_matter.extend(matter)
    spin=np.sort(all_spin); matter=np.sort(all_matter)
    assert len(spin)==h.shape[0] and max(gauge_errors)<1e-10
    summary=enumerate_exhaustive_torus_flux_sectors(nx,ny)
    g=int(np.sum(abs(spin-spin[0])<1e-9))
    assert abs(summary.e0_global-spin[0])<1e-10 and summary.g0_global==g
    assert abs(summary.first_gap-(spin[g]-spin[0]))<1e-10
    return {'nx':nx,'ny':ny,'N':2*nx*ny,'physical_dimension':len(spin),
            'full_spectrum_max_error':float(np.max(abs(spin-matter))),
            'max_single_site_gauge_spectrum_error':max(gauge_errors),
            'global_ground_energy':float(spin[0]),'global_ground_count':g,
            'spin_first_gap':float(spin[g]-spin[0]),'sector_cases':sectors}


def odd_torus_sign_control(reference_path):
    reference=json.loads(reference_path.read_text())
    assert reference['N']==18 and reference['independent_ground_count']==3
    levels={'current':[],'omit_odd_cell_factor':[]}
    for mask in range(1<<9):
        if mask.bit_count()%2:
            continue
        for bc in FOUR_TWISTS:
            u=build_links_for_flux_mask(mask,3,3,bc_twist=bc)
            sec=evaluate_torus_parity_sector(3,3,u,bc)
            for label,extra_sign in (('current',1),('omit_odd_cell_factor',-1)):
                if sec.n_zero_modes:
                    energy=sec.e_vac
                    degeneracy=1<<(sec.n_zero_modes-1)
                elif sec.svd_det_sign==extra_sign*sec.required_matter_parity:
                    energy=sec.e_vac
                    degeneracy=1
                else:
                    energy=sec.e_vac+sec.lowest_positive_mode
                    degeneracy=int(np.sum(abs(sec.singular_values-sec.lowest_positive_mode)<1e-9))
                levels[label].append((energy,degeneracy,mask,bc))
    result={}
    for label,values in levels.items():
        e=min(v[0] for v in values)
        g=sum(d for en,d,_,_ in values if abs(en-e)<1e-9)
        result[label]={'energy_per_site':e/18,'ground_count':g,
                       'ground_sectors':[{'flux_mask':mask,'vison_count':mask.bit_count(),
                                          'twist':list(bc),'degeneracy':d}
                                         for en,d,mask,bc in values if abs(en-e)<1e-9]}
    assert abs(result['current']['energy_per_site']-reference['independent_energy_per_site'])<1e-10
    assert result['current']['ground_count']==reference['independent_ground_count']
    # The negative control defeats a global-energy/count-only test, but has the
    # wrong flux preparation. Preserve this falsifier rather than expecting an
    # energy discrepancy that the actual enumeration does not produce.
    assert abs(result['current']['energy_per_site']-result['omit_odd_cell_factor']['energy_per_site'])<1e-10
    assert result['omit_odd_cell_factor']['ground_count']==3
    assert all(s['vison_count']==0 for s in result['current']['ground_sectors'])
    assert all(s['vison_count']==6 for s in result['omit_odd_cell_factor']['ground_sectors'])
    return {'comparison':result,'independent_spin_reference_candidate':reference['candidate_sha'],
            'independent_spin_reference_sha256':hashlib.sha256(reference_path.read_bytes()).hexdigest()}


if __name__=='__main__':
    print(json.dumps({'candidate_sha':'3439378d4738b66efa8f0056cd83353951ccb31b',
                      'cases':[audit(2,2),audit(2,3)],
                      'odd_torus_sign_control':odd_torus_sign_control(Path(sys.argv[1])),
                      'numpy_version':np.__version__},indent=2))
