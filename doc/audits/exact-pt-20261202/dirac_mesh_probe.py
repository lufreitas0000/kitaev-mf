"""Record nonlinear response behavior on meshes containing exact zero-field Dirac modes."""

from dataclasses import asdict
import json

from kitaev_mf.services.auxiliary_gap_analytic import verify_hellmann_feynman_and_susceptibility_fd


cases=[]
for nk in (3,6,9):
    try:
        result=verify_hellmann_feynman_and_susceptibility_fd(nk=nk)
        cases.append({'nk':nk,'status':'returned','result':asdict(result)})
    except RuntimeError as error:
        cases.append({'nk':nk,'status':'nonlinear_solver_rejected','error':str(error)})
print(json.dumps({'candidate_sha':'3439378d4738b66efa8f0056cd83353951ccb31b',
                  'method':'existing nonlinear finite-difference diagnostic; no exceptions suppressed as successes',
                  'cases':cases},indent=2))
