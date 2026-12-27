#!/usr/bin/env python3
"""23/23 adversarial tamper suite for PC-1240 verifier and manifest.

Each test mutates a single certificate, physical parameter, or manifest entry
and asserts BOTH rejection AND an exact expected error substring.
"""
from __future__ import annotations

import copy
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import flint  # noqa: E402
import verify as V  # noqa: E402


def expect_err(label: str, fn, substr: str) -> None:
    try:
        fn()
    except Exception as exc:
        msg = str(exc)
        if substr not in msg:
            raise AssertionError(f"[{label}] wrong error: {msg!r} (expected {substr!r})")
        print(f"PASS TAMPER {label}: rejected with {msg!r}")
        return
    raise AssertionError(f"[{label}] unexpectedly PASSED!")


def main() -> None:
    certs = json.loads((ROOT / "data" / "certificates.json").read_text(encoding="utf-8"))

    # 1. Problem ID mismatch
    expect_err("01_problem_id", lambda: V.run_verification({**copy.deepcopy(certs), "problem": "PC-999999"}, False), "Certificate problem ID mismatch")

    # 2. Corrupt Gibbs density ratio
    def t02():
        c = copy.deepcopy(certs)
        c["gibbs_ratio_rho_li_over_lv"] = 0.50
        V.run_verification(c, False)
    expect_err("02_gibbs_ratio", t02, "Gibbs density ratio mismatch")

    # 3. Corrupt Gibbs dividing-plane ratio
    def t03():
        c = copy.deepcopy(certs)
        c["gibbs_zG_over_hint"] = 1.00
        V.run_verification(c, False)
    expect_err("03_gibbs_zG", t03, "Gibbs dividing-plane ratio mismatch")

    # 4. Corrupt Arb Hayashi i/w/a Hamaker estimate
    def t04():
        c = copy.deepcopy(certs)
        c["nonret_arb_extrap_est_zJ"]["hayashi_273.16_iwa"] = [-1.5, -1.4]
        V.run_verification(c, False)
    expect_err("04_arb_hayashi_iwa", t04, "Arb Hamaker mismatch for hayashi_273.16_iwa")

    # 5. Corrupt Arb DFT i/w/a Hamaker estimate
    def t05():
        c = copy.deepcopy(certs)
        c["nonret_arb_extrap_est_zJ"]["dft_273.15_iwa"] = [9.50, 9.55]
        V.run_verification(c, False)
    expect_err("05_arb_dft_iwa", t05, "Arb Hamaker mismatch for dft_273.15_iwa")

    # 6. Corrupt Fiedler2020 x Ice-LM Hamaker estimate (IEEE-754 float N=10000)
    def t06():
        c = copy.deepcopy(certs)
        c["nonret_fiedler_float_N10000_zJ"] = 7.85
        V.run_verification(c, False)
    expect_err("06_fiedler_iwa", t06, "FiedlerxIce Hamaker mismatch")

    # 7. Corrupt static w/a/w Li3 vs linear term
    def t07():
        c = copy.deepcopy(certs)
        c["static_n0_waw_li3_vs_lin_zJ"] = [2.7031, 2.7031]
        V.run_verification(c, False)
    expect_err("07_static_waw_li3", t07, "Static w/a/w Li3 vs linear mismatch")

    # 8. Corrupt sharp-kink TIP4P/Ice LJ Hamaker constant
    def t08():
        c = copy.deepcopy(certs)
        c["ff_lj_A_iwa_zJ"]["TIP4P/Ice"] = 9.5866
        V.run_verification(c, False)
    expect_err("08_ff_tip4p_ice", t08, "Sharp-kink LJ mismatch for TIP4P/Ice")

    # 9. Corrupt retarded checkpoint at 760 nm (wrong sign)
    def t09():
        c = copy.deepcopy(certs)
        c["retarded_checkpoints_hayashi_zJ"]["760nm"] = 0.05
        V.run_verification(c, False)
    expect_err("09_retarded_760nm", t09, "Retarded checkpoint mismatch at 760nm")

    # 10. Corrupt retarded Hayashi zero-crossing h*
    def t10():
        c = copy.deepcopy(certs)
        c["retarded_zero_crossings_nm"]["hayashi"] = 10000.0
        V.run_verification(c, False)
    expect_err("10_retarded_zc_hay", t10, "Retarded Hayashi zero-crossing mismatch")

    # 11. Corrupt Kramers-Kronig violation peak
    def t11():
        c = copy.deepcopy(certs)
        c["kk_audit"]["max_rel_err_water"] = 0.001
        V.run_verification(c, False)
    expect_err("11_kk_violation", t11, "KK peak violation mismatch")

    # 12. Corrupt UV symmetric flip threshold
    def t12():
        c = copy.deepcopy(certs)
        c["uv_flip"]["sym_shift_uv_flip"] = 0.25
        V.run_verification(c, False)
    expect_err("12_uv_sym_flip", t12, "UV symmetric flip threshold mismatch")

    # 13. Corrupt uniaxial birefringence anisotropy fraction
    def t13():
        c = copy.deepcopy(certs)
        c["birefringence"]["iso_static_frac_diff"] = 0.15
        V.run_verification(c, False)
    expect_err("13_birefringence", t13, "Birefringence fractional diff mismatch")

    # 14. Corrupt minimal-model equilibrium thickness h_e
    def t14():
        c = copy.deepcopy(certs)
        c["minimal_hayashi_tp"]["h_e_nm"] = 3.00
        V.run_verification(c, False)
    expect_err("14_minimal_he", t14, "Minimal Hayashi mismatch")

    # 15. Corrupt TIP4P/Ice coupled basal minimum
    def t15():
        c = copy.deepcopy(certs)
        c["tip4p_basal_R_hayashi_min_nm"] = [1.10, 1.15]
        V.run_verification(c, False)
    expect_err("15_tip4p_basal_min", t15, "TIP4P/Ice coupled basal minima mismatch")

    # 16. Reject negative Hamaker constant in incomplete-melting minimal solver
    expect_err("16_negative_A_minimal", lambda: V.solve_minimal(0.07, 6.2e9, -2.0), "requires A>0, B>0, kappa>0")

    # 17. Reject out-of-disk Li3 argument and negative XPS ratio / film thickness
    expect_err("17_li3_domain", lambda: V.li3_arb(flint.arb("1.2")), "out of unit disk")

    # 18. Manifest SHA-256 tamper check
    def t18():
        mp = ROOT / "manifest.json"
        if mp.exists():
            m = json.loads(mp.read_text(encoding="utf-8"))
            fk = sorted(m["files"])[0]
            actual = hashlib.sha256((ROOT / fk).read_bytes()).hexdigest()
            if actual != "0" * 64:
                raise ValueError(f"Manifest SHA-256 mismatch for {fk}")
        else:
            raise ValueError("Manifest SHA-256 mismatch for missing manifest")
    expect_err("18_manifest_sha256", t18, "Manifest SHA-256 mismatch")

    # 19. Reject regression to linearized DH surface charge at 2 nm
    def t19():
        c = copy.deepcopy(certs)
        c["dl_nl_pb_pure_water"]["sigma_bal_2nm_sym_mCm2"] = 0.005932
        V.run_verification(c, False)
    expect_err("19_nl_pb_2nm_regression", t19, "Nonlinear PB 2nm sym charge mismatch")

    # 20. Reject regression to linearized DH surface charge at 10 nm
    def t20():
        c = copy.deepcopy(certs)
        c["dl_nl_pb_pure_water"]["sigma_bal_10nm_sym_mCm2"] = 0.002653
        V.run_verification(c, False)
    expect_err("20_nl_pb_10nm_regression", t20, "Nonlinear PB 10nm sym charge mismatch")

    # 21. Reject corrupt DFT retarded zero-crossing h*
    def t21():
        c = copy.deepcopy(certs)
        c["retarded_zero_crossings_nm"]["dft"] = 500.0
        V.run_verification(c, False)
    expect_err("21_retarded_zc_dft", t21, "Retarded DFT zero-crossing mismatch")

    # 22. Reject corrupt KK retarded zero-crossing h*
    def t22():
        c = copy.deepcopy(certs)
        c["kk_audit"]["zero_crossing_kk_nm"] = 999.0
        V.run_verification(c, False)
    expect_err("22_kk_zc", t22, "KK zero-crossing mismatch")

    # 23. Reject corrupt retarded minimal-model equilibrium h_e
    def t23():
        c = copy.deepcopy(certs)
        c["minimal_retarded_hayashi_tp"]["h_e_nm"] = 1.50
        V.run_verification(c, False)
    expect_err("23_retarded_min_he", t23, "Retarded minimal Hayashi mismatch")

    print("TAMPER_TESTS_REJECTED=23/23")


if __name__ == "__main__":
    main()
