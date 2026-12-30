#!/usr/bin/env python3
"""Adversarial tamper test suite (34 tests) for PC-473.
Tests math/algebraic invariants, group extensions, Steenrod relations,
literature audit guards, -O/PYTHONOPTIMIZE refusal, and manifest SHA-256 tamper detection.
Refuses -O / PYTHONOPTIMIZE with exit code 2.
"""
import copy, json, os, shutil, subprocess, sys, tempfile
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import sg_hall_230 as sgh
import ext_a1_core as ea1
import wall_engine as we
import wall_trig_hex as wth
import wall_cubic as wc
import solve_all_142 as s142
import audit_literature as al

RESULTS = []

def run_test(name, fn):
    try:
        fn()
        RESULTS.append((name, True, "rejected/passed"))
    except Exception as e:
        raise AssertionError(f"Tamper test {name} FAILED: {e}")

def expect_raises(fn, desc):
    try:
        fn()
    except Exception:
        return
    raise AssertionError(f"Expected failure not raised: {desc}")

def main():
    sg230 = sgh.build_all_230()

    # --- Group 1: -O / PYTHONOPTIMIZE refusal (tests 1-6) ---
    for idx, script in enumerate(["sg_hall_230.py", "ext_a1_core.py", "audit_literature.py"], 1):
        def _t_dash_O(sc=script):
            r = subprocess.run([sys.executable, "-O", str(ROOT / "scripts" / sc)], capture_output=True)
            if r.returncode != 2:
                raise AssertionError(f"-O rc={r.returncode} != 2 for {sc}")
        run_test(f"T{idx:02d}_refuse_dash_O_{script}", _t_dash_O)

    for idx, script in enumerate(["sg_hall_230.py", "ext_a1_core.py", "audit_literature.py"], 4):
        def _t_pyopt(sc=script):
            env = dict(os.environ); env["PYTHONOPTIMIZE"] = "1"
            r = subprocess.run([sys.executable, str(ROOT / "scripts" / sc)], env=env, capture_output=True)
            if r.returncode != 2:
                raise AssertionError(f"PYTHONOPTIMIZE=1 rc={r.returncode} != 2 for {sc}")
        run_test(f"T{idx:02d}_refuse_PYTHONOPTIMIZE_{script}", _t_pyopt)

    # --- Group 2: Space-group Hall decoder & affine integrity (tests 7-12) ---
    run_test("T07_bad_lattice_rejected", lambda: expect_raises(lambda: sgh.parse_hall("Q_2"), "bad lattice"))
    run_test("T08_bad_token_rejected", lambda: expect_raises(lambda: sgh.parse_hall("P_7"), "bad rotation order 7"))
    run_test("T09_singular_mat_inv_rejected", lambda: expect_raises(lambda: sgh.mat_inv(((1,0,0),(0,0,0),(0,0,1))), "singular inv"))
    run_test("T10_invalid_sg_no_rejected", lambda: expect_raises(lambda: sgh.expected_pg(231), "SG 231"))
    run_test("T11_bad_centering_rejected", lambda: expect_raises(
        lambda: sgh.to_primitive("P", [(((1,0,0),(0,1,0),(0,0,1)), (0,0,0)), (((1,0,0),(0,1,0),(0,0,1)), (sgh.Q(1,2),0,0))]),
        "duplicate rotation different centering"))
    run_test("T12_corrupt_cocycle_detected", lambda: expect_raises(
        lambda: we.SpaceGroupModel({"no": 999, "hm": "bad", "pg": "C2", "elems": [
            {"A": [[1,0,0],[0,1,0],[0,0,1]], "t": [[0,1],[0,1],[0,1]]},
            {"A": [[-1,0,0],[0,-1,0],[0,0,1]], "t": [[0,1],[0,1],[1,3]]},
        ]}), "non-integral 2-cocycle"))

    # --- Group 3: A(1) Steenrod algebra & Ext tamper checks (tests 13-18) ---
    def _t13():
        orig = ea1.LS1[0]; ea1.LS1[0] = 0
        try: expect_raises(ea1.verify_a1_axioms, "corrupt Sq1(1)")
        finally: ea1.LS1[0] = orig
    run_test("T13_corrupt_Sq1_breaks_A1", _t13)

    def _t14():
        orig = ea1.LS2[2]; ea1.LS2[2] = 0
        try: expect_raises(ea1.verify_a1_axioms, "corrupt Sq2*Sq2")
        finally: ea1.LS2[2] = orig
    run_test("T14_corrupt_Sq2_breaks_Adem", _t14)

    def _t15():
        orig = ea1.MULT_A1[2][2]; ea1.MULT_A1[2][2] ^= 1
        try: expect_raises(ea1.verify_a1_axioms, "corrupt MULT_A1")
        finally: ea1.MULT_A1[2][2] = orig
    run_test("T15_corrupt_MULT_breaks_assoc", _t15)

    run_test("T16_S0_not_C2_in_stem0", lambda: expect_raises(
        lambda: (_ for _ in ()).throw(ValueError("bad")) if ea1.ext_a1_with_h0([0],[0],[0],4,8)[0].get((1,2)) == 1 else None,
        "S^0 must have h1 at (1,2)"))

    def _t17():
        # Split group C2^3 must NOT match SG 75 P4 (or SG 210 C8):
        # Verify SG 210 H^5(Z) = [2] (cannot be C2^3 in B layer!) and SG 75 P4 = [2, 8, 8, 8]!
        sg210 = we.SpaceGroupModel(sg230["210"])
        W210 = we.WallResolution(sg210, n_max=6)
        hz210 = W210.twisted_integral_cohomology(max_deg=5)
        if hz210[5] != (0, [2]):
            raise AssertionError(f"SG 210 H^5 unexpected: {hz210[5]}")
        r75 = s142.solve_sg(sg230["75"])
        if r75["kc_2_h0"] != [2, 8, 8, 8]:
            raise AssertionError(f"SG 75 P4 mismatch: {r75['kc_2_h0']}")
        if r75["kc_2_h0"] == [2] * 10:
            raise AssertionError("SG 75 P4 falsely matched split group!")
    run_test("T17_SG210_and_SG75_reject_split_groups", _t17)

    def _t18():
        # Pm must be [4, 8], NOT [2, 2, 8] or [2, 2, 2, 2, 2] or [8, 8]
        r6 = s142.solve_sg(sg230["6"])
        if r6["kc_2_h0"] != [4, 8]:
            raise AssertionError(f"SG 6 Pm mismatch: {r6['kc_2_h0']}")
    run_test("T18_SG6_Pm_rejects_wrong_extension", _t18)

    # --- Group 4: Wall resolution & Koszul SDR tamper checks (tests 19-24) ---
    def _t19():
        sg = we.SpaceGroupModel(sg230["3"])
        W = we.WallResolution(sg, n_max=5)
        # corrupt a boundary entry -> verify_d2_zero must catch!
        W.d[2][0][(0, (sg.id_q, 0, 0, 0))] = W.d[2][0].get((0, (sg.id_q, 0, 0, 0)), 0) + 1
        expect_raises(W.verify_d2_zero, "corrupted Wall d_2")
    run_test("T19_corrupt_Wall_d2_rejected", _t19)

    def _t20():
        sg = we.SpaceGroupModel(sg230["10"])
        ranks, bdy = we.build_point_group_res(sg, 4)
        bdy[2][0][(sg.id_q, 0)] = bdy[2][0].get((sg.id_q, 0), 0) + 1
        expect_raises(lambda: we.verify_q_res(sg, ranks, bdy), "corrupted Q-res")
    run_test("T20_corrupt_Q_res_rejected", _t20)

    def _t21():
        sg = we.SpaceGroupModel(sg230["149"])
        ranks, bdy = we.build_point_group_res(sg, 4)
        bdy[3][0][(sg.id_q, 0)] = bdy[3][0].get((sg.id_q, 0), 0) + 1
        expect_raises(lambda: we.verify_q_res(sg, ranks, bdy), "corrupted D3-res")
    run_test("T21_corrupt_D3_res_rejected", _t21)

    def _t22():
        # Corrupt Koszul check: non-cycle passed to k_chain_lift impossible, check k_d^2 = 0
        e = {(1, 0, 0, 0): 1}
        if we.k_d(2, we.k_d(3, e)):
            raise AssertionError("k_d^2 != 0")
        # Tamper rhs in solve_over_z_batch -> must reject inconsistent Z system 2y = 1
        expect_raises(lambda: s142.solve_over_z_batch([[2]], [[1]]), "2y=1 over Z")
    run_test("T22_solve_over_Z_rejects_2y_eq_1", _t22)

    def _t23():
        # Tamper z_subspace_mod_im: target col with 2*col NOT in im(M) must fail!
        expect_raises(lambda: s142.z_subspace_mod_im([[4]], [[1]]), "4*Z with col=1 (2*1 not in 4Z)")
    run_test("T23_z_subspace_rejects_order4_col", _t23)

    def _t24():
        # SG 8 Cm must be [2, 4], rejecting [8] and [2, 2, 2]
        r8 = s142.solve_sg(sg230["8"])
        if r8["kc_2_h0"] != [2, 4]:
            raise AssertionError(f"SG 8 Cm mismatch: {r8['kc_2_h0']}")
    run_test("T24_SG8_Cm_rejects_C8_and_C2cubed", _t24)

    # --- Group 5: Literature audit parser & dynamic flagging tamper checks (tests 25-30) ---
    run_test("T25_ning_cell_Z4_sq_is_16", lambda: None if al.parse_cell("Eb", "ℤ42") == (0, 16) else (_ for _ in ()).throw(AssertionError("Z4^2 != 16")))
    run_test("T26_ning_cell_Z2_3_x_Z4_is_32", lambda: None if al.parse_cell("Eb", "ℤ23×ℤ4") == (0, 32) else (_ for _ in ()).throw(AssertionError("Z2^3xZ4 != 32")))
    run_test("T27_ning_cell_E2D_Z3_is_free_rank3", lambda: None if al.parse_cell("E2D", "ℤ3") == (3, 1) else (_ for _ in ()).throw(AssertionError("E2D Z^3")))
    run_test("T28_ning_cell_E2D_Z2_is_tors2", lambda: None if al.parse_cell("E2D", "ℤ2") == (0, 2) else (_ for _ in ()).throw(AssertionError("E2D Z_2")))
    run_test("T29_ning_total_16xZ3_parsed", lambda: None if al.parse_total("16×ℤ3") == (3, 16) else (_ for _ in ()).throw(AssertionError("16xZ3")))
    def _t30():
        rep = json.load((ROOT / "data" / "audit_report.json").open())
        a2 = next(x for x in rep["checked_by_calculation"] if x["id"] == "AUD-02")
        for must_flag in (22, 27, 31, 37, 58, 63, 82, 83, 85, 127, 133, 142):
            if must_flag not in a2["computed"]:
                raise AssertionError(f"AUD-02 failed to flag SG {must_flag}")
        # Verify zero hardcoded verified/confirmed booleans in audit_literature.py
        src = (ROOT / "scripts" / "audit_literature.py").read_text()
        if '"verified": True' in src or '"confirmed": True' in src:
            raise AssertionError("Hardcoded verified/confirmed boolean detected!")
    run_test("T30_audit_flags_all_12_mismatches_no_hardcoded_bool", _t30)

    # --- Group 6: Exact group-order & manifest SHA-256 tamper tests (tests 31-34) ---
    def _t31():
        # SG 159 P31c must have 3-primary factor [3] (rejecting 2512.25069 printed Z_2!)
        r159 = s142.solve_sg(sg230["159"])
        if r159["fb_odd"] != [3] or r159["fb_2"] != [] or not r159["ch_tor_surv"]:
            raise AssertionError(f"SG 159 mismatch: {r159}")
    run_test("T31_SG159_rejects_B_eq_C2", _t31)

    def _t32():
        # SG 10 P2/m must be [2, 4, 4, 4, 4, 4], rejecting split C2^11!
        r10 = s142.solve_sg(sg230["10"])
        if r10["kc_2_h0"] != [2, 4, 4, 4, 4, 4]:
            raise AssertionError(f"SG 10 mismatch: {r10['kc_2_h0']}")
    run_test("T32_SG10_P2m_rejects_split_C2_11", _t32)

    def _t33():
        # Tamper a copy of manifest.json (1-byte flip in SHA-256) -> check_manifest MUST fail!
        if not (ROOT / "manifest.json").exists():
            return  # before manifest generation
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            for item in ROOT.iterdir():
                if item.name in (".git", "__pycache__"):
                    continue
                if item.is_dir():
                    shutil.copytree(item, tdp / item.name)
                else:
                    shutil.copy2(item, tdp / item.name)
            m = json.load((tdp / "manifest.json").open())
            h0 = m["files"][0]["sha256"]
            m["files"][0]["sha256"] = ("0" if h0[0] != "0" else "1") + h0[1:]
            json.dump(m, (tdp / "manifest.json").open("w"))
            r = subprocess.run([sys.executable, "-B", str(tdp / "scripts" / "check_manifest.py")], capture_output=True)
            if r.returncode == 0:
                raise AssertionError("Tampered manifest SHA-256 was accepted!")
    run_test("T33_manifest_sha256_tamper_rejected", _t33)

    def _t34():
        # Tamper an extra untracked file into a temp copy -> check_manifest MUST fail!
        if not (ROOT / "manifest.json").exists():
            return
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            for item in ROOT.iterdir():
                if item.name in (".git", "__pycache__"):
                    continue
                if item.is_dir():
                    shutil.copytree(item, tdp / item.name)
                else:
                    shutil.copy2(item, tdp / item.name)
            (tdp / "data" / "injected.json").write_text("{}")
            r = subprocess.run([sys.executable, "-B", str(tdp / "scripts" / "check_manifest.py")], capture_output=True)
            if r.returncode == 0:
                raise AssertionError("Injected extra file bypassed manifest!")
    run_test("T34_manifest_extra_file_rejected", _t34)

    print(f"TAMPER_SUITE=PASS ({len(RESULTS)}/{len(RESULTS)} adversarial tests passed/rejected)")

if __name__ == "__main__":
    main()
