import gc
import os
import pathlib
import subprocess
import sys
import tempfile

import numpy as np
import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
if os.environ.get("PYRTKLIB_TEST_INSTALLED") != "1":
    sys.path.insert(0, str(REPO_ROOT))

import pyrtklib5 as prl

DATA_DIR = REPO_ROOT / "example" / "data"
OBS_FILE = str(DATA_DIR / "F9P_211203_061807.obs")
NAV_FILE = str(DATA_DIR / "BRDC00IGS_R_20213370000_01D_MN.rnx")


def _load_sample():
    obs = prl.obs_t()
    nav = prl.nav_t()
    sta = prl.sta_t()
    assert prl.readrnx(OBS_FILE, 1, "", obs, nav, sta) == 1
    assert prl.readrnx(NAV_FILE, 1, "", obs, nav, sta) == 1
    prl.sortobs(obs)
    prl.uniqnav(nav)
    return obs, nav, sta


def test_constants_and_globals():
    assert prl.VER_RTKLIB == "EX"
    assert prl.PATCH_LEVEL == "2.5.1"
    assert prl.MAXSAT > 100
    assert prl.NFREQ >= 3
    assert np.isclose(prl.FREQL1, 1.57542e9)
    assert np.isclose(prl.FREQL2, 1.22760e9)
    assert np.isclose(prl.FREQE5b, 1.20714e9)
    assert np.isclose(prl.D2R * prl.R2D, 1.0)

    # Read-only chisqr global array
    assert isinstance(prl.chisqr, np.ndarray)
    assert prl.chisqr.shape == (100,)
    assert not prl.chisqr.flags.writeable
    with pytest.raises(ValueError):
        prl.chisqr[0] = 99.0

    # formatstrs & sysopts & igpband1/2
    assert isinstance(prl.formatstrs, list) and len(prl.formatstrs) > 5
    assert len(prl.sysopts) > 10
    assert isinstance(prl.sysopts[0].name, str)
    assert prl.igpband1.shape == (9, 8)
    assert prl.igpband2.shape == (2, 5)
    band = prl.igpband1[0, 0]
    assert isinstance(band.y, np.ndarray)
    assert len(band.y) == (band.bite - band.bits + 1)
    assert not band.y.flags.writeable


def test_default_options_isolated_and_copy():
    p1 = prl.prcopt_default
    orig_mode = p1.mode
    orig_rb0 = float(p1.rb[0])
    p1.mode = prl.PMODE_KINEMA
    p1.rb[0] = 99999.0
    p2 = prl.prcopt_default
    assert p2.mode == orig_mode
    assert p2.rb[0] == orig_rb0

    p3 = p1.copy()
    p3.rb[0] = -1.0
    assert p1.rb[0] == 99999.0

    s1 = prl.solopt_default
    orig_posf = s1.posf
    s1.posf = orig_posf + 1
    assert prl.solopt_default.posf == orig_posf


def test_zero_copy_struct_numeric_arrays_and_rtk_column_major():
    obsd = prl.obsd_t()
    p_view = obsd.P
    assert isinstance(p_view, np.ndarray)
    assert p_view.shape == (prl.NFREQ + prl.NEXOBS,)
    p_view[0] = 21234567.5
    assert obsd.P[0] == 21234567.5
    assert obsd.SNR.dtype == np.float32

    # 3D and 4D arrays
    nav = prl.nav_t()
    assert nav.cbias.ndim == 3
    nav.cbias[1, 0, 2] = 3.25
    assert nav.cbias[1, 0, 2] == 3.25

    prcopt = prl.prcopt_default
    assert prcopt.odisp.shape == (2, 2, 11, 3)
    prcopt.odisp[1, 0, 5, 2] = 0.75
    assert prcopt.odisp[1, 0, 5, 2] == 0.75

    # Fixed 2D char array
    prcopt.anttype[0] = "TRM57971.00"
    assert prcopt.anttype[0] == "TRM57971.00"

    # BLAS column-major rtk.x / rtk.P / rtk.xa / rtk.Pa
    rtk = prl.rtk_t()
    assert rtk.x is None and rtk.P is None
    prl.rtkinit(rtk, prcopt)
    assert rtk.nx > 0
    assert rtk.x.shape == (rtk.nx,)
    assert rtk.P.shape == (rtk.nx, rtk.nx)
    assert rtk.P.flags.f_contiguous
    assert rtk.P.strides == (8, 8 * rtk.nx)
    rtk.P[0, 1] = 42.5
    assert rtk.P.ravel(order="F")[rtk.nx] == 42.5
    rtk.x[0] = 123.0
    assert rtk.x[0] == 123.0
    prl.rtkfree(rtk)
    assert rtk.x is None and rtk.P is None and rtk.xa is None and rtk.Pa is None


def test_strict_buffer_no_silent_copy():
    ecef = np.array([-2414266.9197, 5386768.9868, 2407460.0314], dtype=np.float64)
    pos = np.zeros(3, dtype=np.float64)
    prl.ecef2pos(ecef, pos)
    assert 20.0 < pos[0] * prl.R2D < 25.0
    assert 112.0 < pos[1] * prl.R2D < 116.0

    # Wrong dtype for mutable output -> TypeError
    with pytest.raises(TypeError):
        prl.ecef2pos(ecef, np.zeros(3, dtype=np.float32))
    with pytest.raises(TypeError):
        prl.ecef2pos(ecef, np.zeros(3, dtype=np.int32))

    # Read-only mutable output -> TypeError
    ro = np.zeros(3, dtype=np.float64)
    ro.setflags(write=False)
    with pytest.raises(TypeError):
        prl.ecef2pos(ecef, ro)

    # Non-contiguous mutable output -> TypeError
    big = np.zeros(6, dtype=np.float64)
    with pytest.raises(TypeError):
        prl.ecef2pos(ecef, big[::2])

    # const double* accepts Python list/tuple
    pos2 = np.zeros(3, dtype=np.float64)
    prl.ecef2pos([-2414266.9197, 5386768.9868, 2407460.0314], pos2)
    assert np.allclose(pos, pos2)

    # F-contiguous matrix accepted zero-copy by non-const double*
    A = np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float64, order="F")
    B = np.eye(2, dtype=np.float64, order="F")
    C = np.zeros((2, 2), dtype=np.float64, order="F")
    prl.matmul("NN", 2, 2, 2, A, B, C)
    assert np.allclose(C, A)


def test_carray_lazy_view_strided_cols_and_2d_struct():
    obs, nav, _ = _load_sample()
    assert len(obs.data) == obs.n > 0
    assert obs.data[-1].sat == obs.data[obs.n - 1].sat
    with pytest.raises(IndexError):
        _ = obs.data[obs.n]
    with pytest.raises(IndexError):
        _ = obs.data[-obs.n - 1]
    with pytest.raises(ValueError):
        _ = obs.data[::2]

    # Zero-copy strided NumPy column view
    P_col = obs.data.P
    SNR_col = obs.data.SNR
    assert P_col.shape == (obs.n, prl.NFREQ + prl.NEXOBS)
    assert SNR_col.dtype == np.float32
    old_val = float(obs.data[0].P[0])
    P_col[0, 0] = old_val + 12.5
    assert np.isclose(obs.data[0].P[0], old_val + 12.5)
    P_col[0, 0] = old_val

    # Keepalive: holding column view after deleting obs keeps memory valid
    P_keep = obs.data.P
    del obs
    gc.collect()
    assert np.isfinite(P_keep[0, 0])

    # Fixed 2D struct array
    raw = prl.raw_t()
    assert raw.tobs.shape == (prl.MAXSAT, prl.NFREQ + prl.NEXOBS)
    raw.tobs[1, 2].time = 123456
    assert raw.tobs[1][2].time == 123456

    # Self-referential struct pointer
    g1 = prl.gisd_t()
    g2 = prl.gisd_t()
    g2.type = 3
    g1.next = g2
    assert g1.next.type == 3
    g1.next = None
    assert g1.next is None


def test_shared_borrow_copy_on_realloc_self_slice_and_free():
    # 1. Shared memory borrow + freeobs does NOT free borrowed Python array
    arr = prl.Arr1Dobsd_t(5)
    arr[0].sat = 7
    obs = prl.obs_t()
    obs.data = arr
    assert obs.n == 5
    arr[0].sat = 12
    assert obs.data[0].sat == 12

    prl.freeobs(obs)
    assert obs.n == 0 and len(obs.data) == 0
    assert arr[0].sat == 12  # still alive & uncorrupted

    # 2. Copy-on-Realloc on readrnx with borrowed obs.data
    arr2 = prl.Arr1Dobsd_t(3)
    arr2[0].sat = 22
    obs2 = prl.obs_t()
    obs2.data = arr2
    assert prl.readrnx(OBS_FILE, 1, "", obs2, None, None) == 1
    assert obs2.n > 3
    assert arr2[0].sat == 22  # original borrowed buffer untouched
    del obs2
    gc.collect()
    assert arr2[0].sat == 22  # no double-free

    # 3. Copy-on-Realloc on uniqnav with borrowed nav.eph
    eph_arr = prl.Arr1Deph_t(2)
    eph_arr[0].sat = 1
    eph_arr[1].sat = 2
    nav = prl.nav_t()
    nav.eph = eph_arr
    prl.uniqnav(nav)
    del nav
    gc.collect()
    assert eph_arr[0].sat == 1

    # 4. Copy-on-Realloc on addsol with borrowed solbuf.data
    sol_arr = prl.Arr1Dsol_t(2)
    sol_arr[0].stat = 5
    sb = prl.solbuf_t()
    sb.data = sol_arr
    s = prl.sol_t()
    s.stat = 1
    assert prl.addsol(sb, s) == 1
    assert sb.n == 3
    assert sol_arr[0].stat == 5
    prl.freesolbuf(sb)
    del sb
    gc.collect()
    assert sol_arr[0].stat == 5

    # 5. Self-slice memmove (zero cycle, preserves elements)
    obs3 = prl.obs_t()
    assert prl.readrnx(OBS_FILE, 1, "", obs3, None, None) == 1
    sat5 = obs3.data[5].sat
    obs3.data = obs3.data[5:15]
    assert obs3.n == 10
    assert obs3.data[0].sat == sat5

    # 6. rtksvrfree nulls pointers cleanly
    svr = prl.rtksvr_t()
    prl.rtksvrfree(svr)
    assert len(svr.nav.eph) == 0

    # 7. Subfield reference held across o.data reassignment (TASGNSS preprocess_obs pattern)
    for _ in range(50):
        o = prl.obs_t()
        a1 = prl.Arr1Dobsd_t(4)
        a1[0].time.time = 1700000000
        a1[0].time.sec = 0.25
        o.data = a1
        del a1
        t_ref = o.data[0].time  # reference into old o.data[0]
        o.data = prl.Arr1Dobsd_t(2)  # replaces o._borrowed_data!
        gc.collect()
        assert t_ref.time == 1700000000 and np.isclose(t_ref.sec, 0.25)


def test_file_wrapper_dual_overload_and_char_buffer():
    with tempfile.TemporaryDirectory() as td:
        out_p = str(pathlib.Path(td) / "mat.txt")
        A = np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float64, order="F")
        # Path + mode overload
        prl.matfprint(A, 2, 2, 6, 2, out_p, "w")
        txt1 = pathlib.Path(out_p).read_text()
        assert "1.00" in txt1 and "4.00" in txt1

        # FileWrapper overload
        out_p2 = str(pathlib.Path(td) / "mat2.txt")
        with prl.FileWrapper(out_p2, "w") as fw:
            prl.matfprint(A, 2, 2, 6, 2, fw)
        txt2 = pathlib.Path(out_p2).read_text()
        assert txt1 == txt2

    # CharBuffer behavior
    cb = prl.Arr1Dchar("hello")
    assert cb.ptr == "hello"
    assert str(cb) == "hello"
    assert cb[0] == "hello"
    msg = prl.Arr1Dchar(64)
    msg[0] = "A"
    assert msg[0] == "A"


def test_tasgnss_compatibility_and_pntpos():
    # RtkNDArray subclass: .ptr scalar read & type(arr)(n) reflection
    vmeas = prl.Arr1Ddouble(1)
    assert isinstance(vmeas, np.ndarray)
    vmeas[0] = 0.25
    assert vmeas.ptr == 0.25
    v2 = type(vmeas)(5)
    assert isinstance(v2, np.ndarray) and v2.dtype == np.float64 and len(v2) == 5

    iv = prl.Arr1Dint(1)
    assert iv.dtype == np.int32
    iv[0] = 7
    assert iv.ptr == 7
    iv2 = type(iv)(4)
    assert iv2.dtype == np.int32 and len(iv2) == 4 and iv2[0] == 0

    # Unified zeros() factory + RTKLIB zeros(n, m)
    z_f = prl.zeros(float, 5)
    assert isinstance(z_f, np.ndarray) and z_f.dtype == np.float64 and z_f.shape == (5,)
    z_s = prl.zeros(prl.ssat_t, prl.MAXSAT)
    assert len(z_s) == prl.MAXSAT
    z_c = prl.zeros(3, 4)
    assert isinstance(z_c, np.ndarray) and z_c.shape == (3, 4) and z_c.flags.f_contiguous

    # End-to-end pntpos (both new no-.ptr style and legacy .ptr style)
    obs, nav, _ = _load_sample()
    t0 = obs.data[0].time
    m = 0
    while m < obs.n and abs(prl.timediff(obs.data[m].time, t0)) <= 0.05:
        m += 1
    assert m >= 4

    prcopt = prl.prcopt_default
    prcopt.mode = prl.PMODE_SINGLE
    prcopt.navsys = prl.SYS_ALL

    # New style (no .ptr)
    sol1 = prl.sol_t()
    sat1 = prl.zeros(prl.ssat_t, prl.MAXSAT)
    azel1 = np.zeros(2 * m, dtype=np.float64)
    msg1 = prl.Arr1Dchar(100)
    ret1 = prl.pntpos(obs.data[:m], m, nav, prcopt, sol1, azel1, sat1, msg1)
    assert ret1 == 1, f"pntpos failed: {msg1.ptr}"

    # Legacy style (with .ptr and Arr1D*)
    sol2 = prl.sol_t()
    sat2 = prl.Arr1Dssat_t(prl.MAXSAT)
    azel2 = prl.Arr1Ddouble(2 * m)
    msg2 = prl.Arr1Dchar(100)
    ret2 = prl.pntpos(obs.data.ptr, m, nav, prcopt, sol2, azel2, sat2.ptr, msg2)
    assert ret2 == 1, f"pntpos legacy failed: {msg2.ptr}"
    assert np.allclose(sol1.rr, sol2.rr)

    # Check coordinates in Hong Kong
    pos = np.zeros(3, dtype=np.float64)
    prl.ecef2pos(sol1.rr[:3], pos)
    assert 22.0 < pos[0] * prl.R2D < 23.0
    assert 113.5 < pos[1] * prl.R2D < 115.0

    # Struct reflection type(obs.data)(n)
    sel = type(obs.data)(3)
    assert len(sel) == 3


def test_forward_slash_path_win32():
    rel_fs = "example/data/F9P_211203_061807.obs"
    old_cwd = os.getcwd()
    try:
        os.chdir(REPO_ROOT)
        o = prl.obs_t()
        assert prl.readrnx(rel_fs, 1, "", o, None, None) == 1
        assert o.n > 0
    finally:
        os.chdir(old_cwd)


def test_aba_reuse_and_clean_finalize():
    # Stress ABA address reuse on borrowed structs
    for _ in range(200):
        arr = prl.Arr1Dobsd_t(4)
        arr[0].sat = 9
        obs = prl.obs_t()
        obs.data = arr
        del obs
        if _ % 50 == 0:
            gc.collect()
    gc.collect()

    # Subprocess Py_Finalize exit check with live borrowed structs
    ins = "" if os.environ.get("PYRTKLIB_TEST_INSTALLED") == "1" else f'sys.path.insert(0, r"{REPO_ROOT}")'
    code = f"""
import sys
{ins}
import pyrtklib5 as prl
arr = prl.Arr1Dobsd_t(10)
arr[0].sat = 3
obs = prl.obs_t()
obs.data = arr
sl = obs.data[2:8]
# Deliberately exit with live borrowed references and slices
"""
    res = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert res.returncode == 0, f"Crash on exit: {res.stderr}"
