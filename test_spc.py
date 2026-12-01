import numpy as np

from spc import cp_cpk, simulate, we_rules, xbar_r_limits


def test_shift_flagged():
    d = simulate(50, shift_at=30, shift=1.5, seed=1)
    lim = xbar_r_limits(d[:30])
    f = we_rules(d.mean(axis=1), lim["xx"], lim["sigma_xbar"])
    hits = sorted(set(f[1] + f[2] + f[3] + f[4]))
    assert any(i >= 30 for i in hits), hits
    assert not f[1] or min(f[1]) >= 30, f[1]  # nothing flagged by rule 1 before the shift


def test_in_control_no_rule1():
    d = simulate(50, seed=1)
    lim = xbar_r_limits(d)
    assert we_rules(d.mean(axis=1), lim["xx"], lim["sigma_xbar"])[1] == []


def test_cpk():
    cp, cpk = cp_cpk(mean=101, sigma=1, lsl=94, usl=106)
    assert abs(cp - 2.0) < 1e-9 and abs(cpk - 5 / 3) < 1e-9


def test_rule4():
    x = [0, 0.1, -0.2] + [0.2] * 8 + [-0.1]  # 8 in a row above centre, all within 1 sigma
    f = we_rules(x, 0, 1)
    assert f[4] == [10] and not f[1] and not f[2] and not f[3], f


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
