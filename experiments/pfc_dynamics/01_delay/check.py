"""Check archived session statistics and guard against using future observations."""

from itertools import permutations
import json
import numpy as np

from run import HERE, fit, fit_fold, forecast, swap_cost


def check_models():
    rng = np.random.default_rng(79)
    # A known non-normal system checks the transpose convention and trial boundaries.
    a = np.array([[0.93, 2.0], [0.0, 0.75]])
    b = np.array([0.1, -0.05])
    obs = forecast(rng.normal(size=(80, 2)), a, b)
    a_fit, b_fit = fit(obs, 0)
    np.testing.assert_allclose(a_fit, a, atol=1e-11)
    np.testing.assert_allclose(b_fit, b, atol=1e-11)

    # Test-time future bins can affect errors, never the forecast or fitted weights.
    sample = rng.normal(size=(80, 25, 14))
    test = sample[60:].copy()
    original = fit_fold(sample[:60], test, np.random.default_rng(3))
    test[:, 1:] += 1000
    altered = fit_fold(sample[:60], test, np.random.default_rng(3))
    np.testing.assert_array_equal(original[2], altered[2])
    np.testing.assert_array_equal(original[-1], altered[-1])

    pred, real = rng.normal(size=(2, 4, 5, 3))
    shuffled = [np.sum((pred[list(ix)] - real) ** 2) for ix in permutations(range(4))]
    expected = np.mean(shuffled) - np.sum((pred - real) ** 2)
    np.testing.assert_allclose(swap_cost(pred, real, np.zeros(4)), expected)


def check_results():
    results = json.loads((HERE / "results.json").read_text())
    sessions = results["sessions"]
    assert len(sessions) == len({s["sha256"] for s in sessions}) == 25
    assert sum(s["trials"] for s in sessions) == 15468
    assert sum(s["included"] for s in sessions) == 14019
    for session in sessions:
        outcomes = session["outcomes"]
        assert sum(outcomes.values()) == session["trials"]
        assert session["included"] == sum(session["by_position"]) == outcomes["correct"] + outcomes["incorrect"]
        for split in ("random_folds", "continuous_blocks"):
            scores = session[split]
            assert len(scores["folds"]) == 5
            assert scores["late_skill"]["time_mean"] == 0
            assert len(scores["skill_by_step"]["transition"]) == 24
            projected = scores["projection_hz"]
            np.testing.assert_allclose(projected["observed"][0], projected["transition"][0])
            assert all(0 <= x <= 1 for x in scores["readout"].values())
            for fold in scores["folds"]:
                assert len(fold["eigenvalues"]) == 10
                radii = np.linalg.norm(fold["eigenvalues"], axis=1)
                np.testing.assert_allclose(radii.max(), fold["rho"])
                assert np.all(np.asarray(fold["task_gain"]) <= np.asarray(fold["gain"]) + 1e-10)

    for period in ("baseline", "early", "late"):
        value = np.mean([s["decode"][period]["accuracy"] for s in sessions])
        print(f"Full population, {period}: {value:.2%}")
    for method in ("observed", "transition", "direct"):
        value = np.mean([s["random_folds"]["readout"][method] for s in sessions])
        print(f"Late readout, {method}: {value:.2%}")


if __name__ == "__main__":
    check_models()
    check_results()
    print("Model checks and session summaries passed.")
