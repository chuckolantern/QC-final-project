import numpy as np
from qc_clock.experiments.e12 import RAW_ROWS, _model_shift, _protocol_cov, wrap24, write_biological_data


def test_circular_peak_time_shifts_match_primary_table_values(tmp_path):
    _,rows=write_biological_data(tmp_path)
    got={(r['protocol'],int(r['day'])):(r['SCN_shift_h'],r['Liver_shift_h']) for r in rows}
    np.testing.assert_allclose(got[('delay6',1)],[5.489,-.686],atol=1e-12)
    np.testing.assert_allclose(got[('delay6',6)],[5.8003,7.7337],atol=1e-12)
    np.testing.assert_allclose(got[('advance6',1)],[-7.723,.1726],atol=1e-12)
    np.testing.assert_allclose(got[('advance6',6)],[-6.371,-5.01076],atol=1e-12)


def test_wrap24_and_quantum_phase_to_peak_time_sign_convention():
    np.testing.assert_allclose(wrap24([12.,-12.,16.277,-16.277]),[-12.,-12.,-7.723,7.723])
    assert _model_shift(np.pi/2,0.)==-6.
    assert _model_shift(-np.pi/2,0.)==6.


def test_baseline_sem_covariance_is_shared_within_tissue_only():
    cov=_protocol_cov([], 'delay6')
    assert cov.shape==(4,4)
    assert cov[0,1]==cov[1,0] and cov[2,3]==cov[3,2]
    assert cov[0,2]==cov[0,3]==cov[1,2]==cov[1,3]==0.
    assert cov[0,1]>0 and cov[2,3]>0


def test_raw_table_values_are_group_summaries_not_individual_animals():
    assert len(RAW_ROWS)==10
    assert next(r for r in RAW_ROWS if r[0]=='SCN' and r[1]=='baseline')[3:]==(30.804,.852,4,4)
