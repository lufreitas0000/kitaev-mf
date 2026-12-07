"""Independent full-resolvent identities and a susceptibility provenance counterexample."""

from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from kitaev_mf.services.exact_pt_contracts import evaluate_compressed_feshbach_contract
from kitaev_mf.services.exact_pt_spin_oracles import load_kitaev_numerics_chi_anchors
from kitaev_mf.services.auxiliary_gap_analytic import build_issue30_error_budget


def schur_checks():
    rng = np.random.default_rng(20261202)
    cases = []
    for rp in (1,2,3):
        for in_gap in (False,True):
            rq, energy = 4, -2.0
            p = np.diag([1.]*rp+[0.]*rq)
            q = np.eye(rp+rq)-p
            raw = rng.normal(size=(rp,rp))+1j*rng.normal(size=(rp,rp))
            hp = (raw+raw.conj().T)/2
            hq = np.diag([-4.,0.7,2.,4.] if in_gap else [0.7,1.4,2.,4.])
            h0 = np.zeros((rp+rq,rp+rq),complex)
            h0[:rp,:rp], h0[rp:,rp:] = hp,hq
            raw = rng.normal(size=h0.shape)+1j*rng.normal(size=h0.shape)
            v = 0.03*(raw+raw.conj().T)
            result = evaluate_compressed_feshbach_contract(h0,p,energy,v_pert=v)
            # Full-space inverse followed by Q compression: independent reference.
            r = q@np.linalg.inv(energy*np.eye(rp+rq)-h0)@q
            h2 = (p@v@r@v@p)[:rp,:rp]
            h3 = (p@v@r@v@r@v@p)[:rp,:rp]
            error2 = float(np.max(np.abs(np.linalg.eigvalsh(result.h_eff_2)-np.linalg.eigvalsh(h2))))
            error3 = float(np.max(np.abs(np.linalg.eigvalsh(result.h_eff_3)-np.linalg.eigvalsh(h3))))
            full_g = np.linalg.inv(energy*np.eye(rp+rq)-h0-v)[:rp,:rp]
            compressed_g = np.linalg.inv(energy*np.eye(rp)-result.feshbach_exact_at_e)
            inverse_error = float(np.max(np.abs(np.linalg.eigvalsh(full_g)-np.linalg.eigvalsh(compressed_g))))
            shifted = evaluate_compressed_feshbach_contract(h0+7*np.eye(rp+rq),p,energy+7,v_pert=v)
            shift_error = float(np.max(np.abs(np.linalg.eigvalsh(shifted.feshbach_exact_at_e)-
                                              np.linalg.eigvalsh(result.feshbach_exact_at_e)-7)))
            assert max(error2,error3,inverse_error,shift_error) < 1e-12
            assert result.strictly_below_q == (not in_gap)
            cases.append({'rank_p':rp,'in_gap':in_gap,'second_order_eigenvalue_error':error2,
                          'third_order_eigenvalue_error':error3,'full_vs_compressed_inverse_error':inverse_error,
                          'energy_shift_error':shift_error,'neumann_ratio':result.neumann_ratio})
    # Nonzero coupling gives nonzero negative-semidefinite H2, not negative definiteness.
    p = np.diag([1.,1.,0.])
    h0 = np.diag([0.,0.,2.])
    v = np.array([[0.,0.,.2],[0.,0.,0.],[.2,0.,0.]])
    result = evaluate_compressed_feshbach_contract(h0,p,0.,v_pert=v,require_below_q=True)
    eigs = np.linalg.eigvalsh(result.h_eff_2)
    assert np.allclose(eigs,[-.02,0.],atol=1e-14,rtol=0.)
    return {'random_complex_block_cases':cases,'nonzero_coupling_H2_eigenvalues':eigs.tolist()}


def provenance_checks(source):
    original = source.read_bytes()
    original_hash = hashlib.sha256(original).hexdigest()
    baseline = load_kitaev_numerics_chi_anchors(source)
    assert baseline[0].source_sha256 == original_hash
    with TemporaryDirectory(prefix='qsl-anchor-audit-') as scratch:
        changed = Path(scratch)/source.name
        lines = original.decode().splitlines()
        noncomments = [i for i,line in enumerate(lines) if line.strip() and not line.startswith('#')]
        header = lines[noncomments[0]].split()
        row = lines[noncomments[1]].split()
        index = header.index('chi_iso_111')
        row[index] = str(2*float(row[index]))
        lines[noncomments[1]] = ' '.join(row)
        changed.write_text('\n'.join(lines)+'\n')
        changed_hash = hashlib.sha256(changed.read_bytes()).hexdigest()
        loaded = load_kitaev_numerics_chi_anchors(changed)
        budget = build_issue30_error_budget(chi_dat_path=changed)
        assert changed_hash != original_hash
        assert loaded[0].chi_iso_111 == 2*baseline[0].chi_iso_111
        assert loaded[0].source_sha256 == original_hash
        assert budget.susceptibility_rows[0].ed_chi_iso_pauli == loaded[0].chi_iso_111
        missing = Path(scratch)/'explicit-missing-input.dat'
        absent = load_kitaev_numerics_chi_anchors(missing)
        assert absent[0] == baseline[0]
        return {'canonical_actual_hash':original_hash,'modified_actual_hash':changed_hash,
                'modified_anchor_reported_hash':loaded[0].source_sha256,
                'canonical_chi_iso_N8':baseline[0].chi_iso_111,
                'modified_chi_iso_N8':loaded[0].chi_iso_111,
                'modified_budget_N8':asdict(budget.susceptibility_rows[0]),
                'explicit_missing_path_silently_returns_pinned_anchors':True}


if __name__ == '__main__':
    print(json.dumps({'candidate_sha':'3439378d4738b66efa8f0056cd83353951ccb31b',
                      'schur_checks':schur_checks(),
                      'provenance_checks':provenance_checks(Path(sys.argv[1])),
                      'numpy_version':np.__version__},indent=2))
