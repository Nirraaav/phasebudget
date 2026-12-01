"""Assignment, DMR judgement and decision rules of `benchmarks/m1_pofo_distance.py` (M1)."""

import importlib.util
import math
import random
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parent.parent / "benchmarks"


def _module():
    sys.path.insert(0, str(BENCH))
    spec = importlib.util.spec_from_file_location("m1_pofo_distance", BENCH / "m1_pofo_distance.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def row(phaser, dmr, pos, wrong, distance, studies, locus=None):
    return (phaser, locus or dmr, dmr, True, pos, wrong, distance, 0.5, studies)


def test_each_variant_takes_its_nearest_called_dmr_of_its_class():
    m1 = _module()
    far_rep = row("whatshap", "a", 100, True, 5000, 3)
    near_single = row("whatshap", "b", 100, False, 300, 1)
    other = row("longphase", "a", 100, True, 10, 2)
    rows = [far_rep, near_single, other]
    assert m1.nearest(rows, True)["whatshap"] == [far_rep]
    assert m1.nearest(rows, False)["whatshap"] == [near_single]
    assert m1.nearest(rows, True)["longphase"] == [other]


def test_a_dmr_names_the_wrong_parent_when_most_near_labels_are_wrong():
    m1 = _module()
    rows = [row("w", "a", 1, True, 100, 2), row("w", "a", 2, True, 200, 2),
            row("w", "a", 3, False, 300, 2), row("w", "a", 4, False, 9000, 2),
            row("w", "b", 5, True, 100, 2), row("w", "b", 6, False, 100, 2),
            row("w", "c", 7, True, 9000, 2)]
    assert m1.dmr_calls(rows) == {"a": True, "b": False}


def test_rules_match_a_direct_reading_of_the_registration():
    m1 = _module()
    rng = random.Random(7)
    for _ in range(200):
        res = {}
        for phaser in m1.PHASERS:
            def block(n_dmrs, wrong_dmrs, w_near, m_near, w_far, m_far):
                return {"dmrs": n_dmrs, "wrong_dmrs": wrong_dmrs,
                        "bins": {"under 100 kb": (w_near, m_near), "100 kb to 1 Mb": (0, 1),
                                 "1 Mb or more": (w_far, m_far)}}
            n = rng.randint(0, 60)
            m_near, m_far = rng.randint(0, 2000), rng.randint(0, 2000)
            res[phaser] = {
                "replicated": block(n, rng.randint(0, min(n, 6)), rng.randint(0, m_near // 20),
                                    m_near, rng.randint(0, m_far // 2), m_far),
                "single-study": block(80, rng.randint(0, 12), 0, 1, 0, 1)}
        got = {(rule, phaser): ok for rule, phaser, ok, _ in m1.verdicts(res)}
        for phaser, r in res.items():
            rep, single = r["replicated"], r["single-study"]
            n, k = rep["dmrs"], rep["wrong_dmrs"]
            tail = sum(math.comb(n, i) * 0.05**i * 0.95 ** (n - i) for i in range(k, n + 1))
            assert got[("M1-1", phaser)] == (n >= 20 and tail >= 0.05 / 4)
            assert got[("M1-2", phaser)] == (single["wrong_dmrs"] / single["dmrs"] >= 0.05)
            (wn, mn), (wf, mf) = rep["bins"]["under 100 kb"], rep["bins"]["1 Mb or more"]
            assert got[("M1-3", phaser)] == (mn > 0 and mf > 0 and wn / mn <= 0.03
                                             and wf / mf >= 0.10)


def test_upper_p_is_the_binomial_tail():
    m1 = _module()
    assert m1.upper_p(0, 40, 0.05) == 1.0
    n, beta = 30, 0.1
    for k in range(1, 8):
        tail = sum(math.comb(n, i) * beta**i * (1 - beta) ** (n - i) for i in range(k, n + 1))
        assert abs(m1.upper_p(k, n, beta) - tail) < 1e-12
