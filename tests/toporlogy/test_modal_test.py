"""D06: modes from a vibration test, beside the calculated ones (docs/foundations/prereg/FD_D06_modal_test.md)."""
import copy
import math
import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.signal as sg
import yaml

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.analyse import analyse, describe, run_analysis
from toporlogy.fem.mesh.locate import interpolate, locate
from toporlogy.solvers.eigen import mac
from toporlogy.solvers.modal_test import Responses, find_taps, fit_modes, frequency_responses, paired

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "analysis" / "tapped_plate.yaml"
F, Z = np.array([48.0, 95.0, 97.5, 180.0, 260.0]), np.array([0.010, 0.012, 0.008, 0.004, 0.020])


class Structure:
    """Modes with unit mass: responses of any derivative, records under any force."""

    def __init__(self, f, z, motions=4, forces=1, seed=0):
        self.f, self.z = np.asarray(f, float), np.asarray(z, float)
        self.P = np.random.default_rng(seed).normal(size=(motions, len(self.f)))
        self.P[:forces] = np.sign(self.P[:forces]) * np.maximum(np.abs(self.P[:forces]), 0.3)
        self.Q = self.P[:forces]

    def H(self, f, order=2):
        s, w = 2j * np.pi * np.asarray(f, float), 2.0 * np.pi * self.f
        return np.einsum("fr,or,ir->foi", s[:, None] ** order / (w ** 2 + s[:, None] ** 2 + 2.0 * self.z * w * s[:, None]), self.P, self.Q)

    def motion(self, x, rate, order=2):
        """The steady motion under a force that repeats itself after the record."""
        X, f = np.fft.rfft(x, axis=0), np.fft.rfftfreq(len(x), 1.0 / rate)
        H = self.H(f, order)
        H[0] = 0.0
        return np.fft.irfft(np.einsum("foi,fi->fo", H, X), len(x), axis=0)


def noisy(H, share, rng):
    s = share * np.abs(H).max(axis=0)
    return H + s / math.sqrt(2.0) * (rng.normal(size=H.shape) + 1j * rng.normal(size=H.shape)), np.broadcast_to(s ** 2, H.shape).copy()


def shaken(n, forces, rate, rng, top=0.42):
    """Noise without anything above ``top`` of the rate."""
    X = np.fft.rfft(rng.normal(size=(n, forces)), axis=0)
    X[np.fft.rfftfreq(n) > top] = 0.0
    return np.fft.irfft(X, n, axis=0)


def test_mt1_against_scipy():
    rng = np.random.default_rng(1)
    S, rate = Structure(F, Z, 3, 1), 1024.0
    x = shaken(40_000, 1, rate, rng)
    y = S.motion(x, rate) + 5.0 * rng.normal(size=(40_000, 3))
    r = frequency_responses(rate, x, y, 1000, overlap=0.6)
    how = dict(fs=rate, window="hann", nperseg=1000, noverlap=600, detrend="constant")
    f, Pxx = sg.welch(x[:, 0], **how)
    for k in range(3):
        H = sg.csd(x[:, 0], y[:, k], **how)[1] / Pxx
        g = sg.coherence(x[:, 0], y[:, k], **how)[1]
        at = slice(1, 500)
        np.testing.assert_allclose(r.f, f[at], rtol=1e-12)
        on = r.f < 0.4 * rate                                                              # there is no force beyond
        assert np.abs(r.H[on, k, 0] / H[at][on] - 1.0).max() < 1e-10 and np.abs(r.coherence[on, k] - g[at][on]).max() < 1e-10


@pytest.mark.parametrize("overlap", [0.0, 0.5, 0.75])
def test_mt2_scatter(overlap):
    rng = np.random.default_rng(2)
    S, rate, L = Structure([90.0], [0.05], 2, 1), 512.0, 256
    ratio = []
    for _ in range(300):
        x = shaken(16 * L, 1, rate, rng)
        y = S.motion(x, rate)
        a, b = (frequency_responses(rate, x, v, L, overlap=overlap) for v in (y + 3.0 * rng.normal(size=y.shape), y))
        ratio.append(np.abs(a.H - b.H) ** 2 / a.variance)
    band = (a.f > 20.0) & (a.f < 200.0)
    got = float(np.mean(np.array(ratio)[:, band]))
    # the mean of the inverse of a variance known from n - 1 pairs of numbers is (n - 1)/(n - 2) of its own inverse
    got *= (a.n - 2.0) / (a.n - 1.0)
    print("MT2", overlap, a.n, got)
    assert 0.85 < got < 1.15


def test_mt3_noise_in_the_force():
    rng = np.random.default_rng(3)
    S, rate = Structure([90.0], [0.05], 1, 1), 512.0
    x = shaken(512 * 400, 1, rate, rng)
    y = S.motion(x, rate)
    n = shaken(len(x), 1, rate, rng) * math.sqrt(0.1)
    one, two = (frequency_responses(rate, x + n, y, 1024, estimator=e) for e in ("H1", "H2"))
    clean = frequency_responses(rate, x, y, 1024)
    band = (one.f > 20.0) & (one.f < 200.0)
    got = [float(np.mean((v.H / clean.H)[band].real)) for v in (one, two)]
    print("MT3", got)
    assert abs(got[0] - 1.0 / 1.1) < 0.01 and abs(got[1] - 1.0) < 0.01


@pytest.mark.parametrize("share", [pytest.param(1e-3, marks=pytest.mark.slow), 1e-2, pytest.param(5e-2, marks=pytest.mark.slow)])
def test_mt4_modes_from_responses(share):
    rng, S = np.random.default_rng(4), Structure(F, Z, 4, 1)
    f = np.arange(20.0, 320.0, 0.5)
    ok, ef, ez = 0, [], []
    for _ in range(40):
        G, v = noisy(S.H(f), share, rng)
        t = fit_modes(Responses(f, G, v, np.ones(G.shape[:2]), 100.0), (30.0, 300.0))
        if len(t) == 5:
            ok += 1
            ef.append((t.frequency - F) / t.frequency_error)
            ez.append((t.damping - Z) / t.damping_error)
    got = [float(np.sqrt(np.mean(np.square(e)))) for e in (ef, ez)]
    print("MT4", share, ok, got)
    assert ok >= 38 and all(0.8 < v < 1.25 for v in got)


def test_mt5_a_window_is_part_of_the_sum():
    rng, S, rate = np.random.default_rng(5), Structure(F, Z, 6, 2), 1024.0
    x = shaken(int(rate * 400), 2, rate, rng)
    y = S.motion(x, rate)
    r = frequency_responses(rate, x, y + 0.02 * y.std(axis=0) * rng.normal(size=y.shape), 2048)
    t = fit_modes(r, (30.0, 300.0))
    print("MT5", t.frequency, t.damping / Z - 1.0, t.lines)
    assert len(t) == 5 and t.lines.min() < 2.0
    np.testing.assert_allclose(t.damping, Z, rtol=0.03)
    plain = fit_modes(Responses(r.f, r.H, r.variance, r.coherence, r.n), (30.0, 300.0))
    print("MT5 without", plain.frequency, plain.damping)
    assert len(plain) > 5 or np.abs(plain.damping / Z - 1.0).max() > 0.2


def tapped(S, rate, seconds, blows, rng, silent=4):
    """Blows one after the other, each with the motion it leaves; the force is one of several in turn."""
    n, X, Y = int(rate * seconds), [], []
    for k in range(blows):
        x = np.zeros((silent * n, S.Q.shape[0]))
        at, wide = 20 + int(rng.integers(0, 20)), int(0.004 * rate) + 1
        x[at:at + wide, k % x.shape[1]] = np.sin(np.pi * np.arange(wide) / wide) ** 2 * (1.0 + rng.random())
        X.append(x[:n + n // 10])
        Y.append(S.motion(x, rate)[:n + n // 10])
    return np.concatenate(X), np.concatenate(Y), n


def test_mt6_taps_with_a_window_that_decays():
    rng, S, rate = np.random.default_rng(6), Structure(F, Z, 4, 1), 2048.0
    x, y, n = tapped(S, rate, 1.0, 3, rng, silent=16)
    starts = find_taps(x, n)
    assert len(starts) == 3
    left = max(np.abs(y[s + n - 50:s + n]).max() / np.abs(y[s:s + n]).max() for s in starts)
    t = fit_modes(frequency_responses(rate, x, y, n, starts=starts, decay=0.08), (30.0, 300.0))
    print("MT6", left, t.frequency / F - 1.0, t.damping / Z - 1.0)
    np.testing.assert_allclose(t.frequency, F, rtol=1e-5)
    np.testing.assert_allclose(t.damping, Z, rtol=1e-3)


def test_mt7_scale():
    rng, S = np.random.default_rng(7), Structure(F, Z, 6, 1)
    f = np.arange(20.0, 320.0, 0.25)
    G, v = noisy(S.H(f), 1e-3, rng)
    t = fit_modes(Responses(f, G, v, np.ones(G.shape[:2]), 100.0), (30.0, 300.0))
    got = t.unit_mass(0, 0)
    want = S.P * np.sign(S.P[0])
    print("MT7", np.abs(got - want).max(axis=0) / np.abs(want).max(axis=0), t.collinear)
    assert (np.abs(got - want).max(axis=0) < 0.01 * np.abs(want).max(axis=0)).all() and t.collinear.min() > 0.99


def test_mt8_two_modes_in_one_peak():
    rng, S = np.random.default_rng(8), Structure([100.0, 100.5], [0.01, 0.01], 6, 2, seed=3)
    f = np.arange(80.0, 121.0, 0.1)
    G, v = noisy(S.H(f), 1e-3, rng)
    t = fit_modes(Responses(f, G, v, np.ones(G.shape[:2]), 100.0), (85.0, 115.0))
    print("MT8", t.frequency, t.frequency_error, t.damping, t.damping_error)
    assert len(t) == 2 and (np.abs(t.frequency - S.f) < 4.0 * t.frequency_error).all() and (np.abs(t.damping - S.z) < 4.0 * t.damping_error).all()


SENSORS = {"a1": (10, 10), "a2": (150, 10), "a3": (290, 10), "a4": (10, 100), "a5": (200, 120), "a6": (290, 190), "a7": (100, 190)}


def plate_records(raw, E, rate=2560.0, seconds=0.25, blows=3, noise=0.003, seed=1, where=((10, 10),), sensors=None):
    """What a tapped plate with another E tells, by the same mesh: (time, force, motions in m/s²)."""
    r = {k: copy.deepcopy(v) for k, v in raw.items() if k not in ("modal_test", "limits")}
    r["material"]["E"] = E
    a = read_analysis(r, ".")
    m = a.setup(a.mesher())
    f, U = m.modes(40)
    keep = f > 1e-3 * f.max()
    at = np.array([[*p, 4.0] for p in [*(sensors or SENSORS.values()), *where]], float)
    u = interpolate(m.mesh, U[:, :, keep], locate(m.mesh, at, 1e-6))[:, 2]
    S = Structure(f[keep], 0.004 + 0.002 * np.cos(2.0 * np.arange(keep.sum())))
    S.P, S.Q = u[:-len(where)], -u[-len(where):]
    rng, n, X, Y = np.random.default_rng(seed), int(rate * seconds), [], []
    for k in range(blows):
        x = np.zeros((32 * n, len(where)))
        first = 12 + int(rng.integers(0, 8))
        x[first:first + 3, k % len(where)] = np.array([0.25, 1.0, 0.25]) * (150.0 + 100.0 * rng.random())
        X.append(x[:n + n // 10])
        Y.append(S.motion(x, rate)[:n + n // 10] / 1000.0)
    X, Y = np.concatenate(X), np.concatenate(Y)
    Y = Y + noise * np.abs(Y).max(axis=0) * rng.normal(size=Y.shape)
    return np.arange(len(X)) / rate, X + 0.2 * noise * X.max() * rng.normal(size=X.shape), Y


def write_table(path, names, columns):
    with Path(path).open("w", encoding="utf-8", newline="\n") as g:
        g.write(",".join(names) + "\n")
        g.writelines(",".join([f"{row[0]:.7g}", *(f"{v:.4g}" for v in row[1:])]) + "\n" for row in np.column_stack(columns))


def write_example():
    raw = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    write_table(EXAMPLE.with_suffix(".csv"), ["t", "F", *SENSORS], plate_records(raw, "66 GPa"))


def test_mt9_from_a_file(tmp_path):
    raw = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    (tmp_path / "tapped_plate.csv").write_bytes(EXAMPLE.with_suffix(".csv").read_bytes())
    raw["limits"] = [{"modal_test": "tapped", "within": 0.05}, {"modal_test": "tapped", "within": 0.02}]
    (tmp_path / "plate.yaml").write_text(yaml.safe_dump(raw), encoding="utf-8")
    o, folder, code = analyse(tmp_path / "plate.yaml", tmp_path / "out", lambda s: None)
    t = o.summary["modal_test"][0]
    got = t["update"]["numbers"][0]
    print("MT9", len(t["modes"]), got, [v["after"] / v["measured"] - 1.0 for v in t["update"]["modes"]], t["hold_out"], t["misfit"], [f["code"] for f in o.summary["findings"]])
    assert abs(got["sought"] / 66.0 - 1.0) < 0.005 and all(abs(v["after"] / v["measured"] - 1.0) < 1e-3 for v in t["update"]["modes"])
    assert t["hold_out"][0]["sensor"] == "a5" and t["hold_out"][0]["far"] < 0.05
    assert [q["verdict"] for q in o.summary["limits"]] == ["PASS", "FAIL"] and code == 1
    assert "Modal test tapped" in (folder / "report.html").read_text(encoding="utf-8") and any("held back" in line for line in describe(o.summary))
    assert "synthetic" in [f["code"] for f in o.summary["findings"]] and min(v["mac"] for v in t["modes"]) > 0.95


def test_mt10_what_a_test_does_not_see():
    raw = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    raw["modal_test"]["tapped"]["update"] = {"material.E": 0.1, "material.rho": 0.1}
    s = run_analysis(read_analysis(raw, EXAMPLE.parent)).summary
    t = s["modal_test"][0]["update"]
    print("MT10", t["numbers"], [v["after"] / v["measured"] - 1.0 for v in t["modes"]])
    assert "not_seen" in [f["code"] for f in s["findings"]] and all(abs(v["after"] / v["measured"] - 1.0) < 1e-3 for v in t["modes"])


def test_mt11_a_hammer_that_goes_round():
    raw = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    places = [SENSORS[k] for k in SENSORS]
    out = []
    for where, sensors in (([places[0]], places), (places, [places[0]])):
        t, x, y = plate_records(raw, "70 GPa", where=where, sensors=sensors, blows=7 * (1 + (len(where) == 1)), noise=1e-3)
        n = 640
        r = frequency_responses(2560.0, x, y, n, starts=find_taps(x, n), decay=0.08)
        out.append(fit_modes(r, (150.0, 800.0)))
    one, many = out
    A, B = one.scaled[:, :, 0].real.T, many.scaled[:, 0, :].real.T
    print("MT11", one.frequency, many.frequency / one.frequency - 1.0, many.damping / one.damping - 1.0, np.diag(mac(A, B)))
    assert len(one) == len(many) and np.abs(many.frequency / one.frequency - 1.0).max() < 1e-3
    assert np.abs(many.damping / one.damping - 1.0).max() < 0.03 and np.diag(mac(A, B)).min() > 0.999


def test_mt12_against_another_code():
    EMA = pytest.importorskip("sdypy.EMA")
    f, z = np.array([48.0, 110.0, 180.0, 260.0]), np.array([0.010, 0.012, 0.004, 0.020])
    S, at = Structure(f, z, 4, 1), np.arange(0.0, 400.0, 0.5)
    H = S.H(at, 0)
    m = EMA.Model(H[:, :, 0].T, at, lower=30, upper=300, pol_order_high=40, frf_type="receptance")
    m.get_poles(method="lscf", show_progress=False)
    m.select_closest_poles(list(f))
    t = fit_modes(Responses(at[1:], H[1:], np.full(H[1:].shape, np.nan), np.ones(H[1:].shape[:2])), (30.0, 300.0), order=0)
    print("MT12", np.array(m.nat_freq) / f - 1.0, np.array(m.nat_xi) / z - 1.0, t.frequency / f - 1.0, t.damping / z - 1.0)
    np.testing.assert_allclose(t.frequency, m.nat_freq, rtol=1e-4)
    np.testing.assert_allclose(t.damping, m.nat_xi, rtol=1e-2)


def test_mt13_blows_and_refusals():
    x = np.zeros(5000)
    x[[100, 101, 1200, 1201, 1700, 2500, 4700]] = [5.0, 4.0, 5.0, 4.0, 3.0, 6.0, 5.0]        # the second comes down twice, the last is cut off
    assert find_taps(x, 1000).tolist() == [95, 2495]
    raw = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))

    def changed(*way, to):
        r = copy.deepcopy(raw)
        v = r
        for k in way[:-1]:
            v = v[k]
        if to is None:
            del v[way[-1]]
        else:
            v[way[-1]] = to
        return r
    T = ("modal_test", "tapped")
    for bad, place, says in ((changed("modes", to=None), "modal_test", "needs modes"), (changed(*T, "time", to="x"), "modal_test.tapped.data", "no column"),
                             (changed(*T, "taps", to=None), "modal_test.tapped", "either taps or noise"), (changed(*T, "hold_out", to=["a9"]), "hold_out", "no sensor"),
                             (changed(*T, "update", to={"material.K": 0.1}), "material.K", "no number at the place"), (changed(*T, "band", to=[800, 150]), "band", "from a lower"),
                             (changed(*T, "sensors", "a1", "unit", to="N"), "a1.unit", ""), (changed(*T, "sensors", "a1", "at", to=[1, 2]), "a1.at", "needs 3"),
                             (changed("limits", 0, "modal_test", to="tap"), "limits.0", "no test"), (changed(*T, "data", to="none.csv"), "data", "none.csv")):
        with pytest.raises(ConfigError) as e:
            read_analysis(bad, EXAMPLE.parent)
        assert place in str(e.value) and says in str(e.value), (place, says, str(e.value))
    with pytest.raises(ConfigError, match="no mode is seen|lines; a dozen"):
        run_analysis(read_analysis(changed(*T, "band", to=[1, 20]), EXAMPLE.parent))
    for bad in (dict(window="x"), dict(length=4), dict(decay=0.1), dict(estimator="H3"), dict(length=10_000)):
        with pytest.raises(ValueError):
            frequency_responses(1.0, x, x, **{"length": 100, **bad})
    with pytest.raises(ValueError, match="one force"):
        frequency_responses(1.0, np.random.default_rng(0).normal(size=(500, 2)), x[:500], 100, estimator="H2")
    f, P = np.array([10.0, 20.0]), np.array([[1.0, 1.0], [1.0, -1.0]])
    assert paired(f, P, f[::-1] * 1.02, P[:, ::-1]) == [(0, 1, pytest.approx(1.0)), (1, 0, pytest.approx(1.0))]


if __name__ == "__main__" and "--write" in sys.argv:
    write_example()
