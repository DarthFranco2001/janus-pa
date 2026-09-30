"""Synthetic transport checks; no private MATLAB files are needed in CI."""

from dataclasses import FrozenInstanceError
from math import exp, sqrt

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from janus_pa.kernel.transport import MonteCarloResult, simulate_fluence
from janus_pa.kernel.transport import monte_carlo as mc


def run(mu_a=None, mu_s=None, g=None, **kwargs):
    if mu_a is None:
        mu_a = np.zeros((1, 1, 4))
    if mu_s is None:
        mu_s = np.zeros_like(mu_a)
    if g is None:
        g = np.zeros_like(mu_a)
    parameters = {
        "voxel_size_m": 0.01,
        "pulse_energy_j": 0.002,
        "photon_packets": 40,
        "seed": 2026,
    }
    parameters.update(kwargs)
    return simulate_fluence(mu_a, mu_s, g, **parameters)


def test_vacuum_column_normalization_and_extent():
    result = run()
    ideal = 0.002 / 0.01**2
    # Historical launch/nudges omit epsilon in EACH voxel. This analytic
    # correction is necessary: exact E/h² conflicts with the required epsilon.
    assert_allclose(result.fluence_j_m2, ideal * (1 - 1e-9), rtol=2e-15)
    assert_allclose(result.fluence_j_m2, ideal, rtol=1.01e-9)
    assert result.incident_exposure_j_m2 == ideal
    assert result.fluence_j_m2.dtype == np.float64
    assert result.escaped_packets == 40
    assert result.total_interactions == result.truncated_packets == 0
    assert result.absorbed_packets == result.roulette_terminated_packets == 0


def test_energy_scaling_and_seed_equality():
    a = np.full((3, 2, 4), 50.0)
    s = np.full_like(a, 800.0)
    g = np.full_like(a, 0.8)
    first = run(a, s, g)
    assert first == run(a, s, g)
    doubled = run(a, s, g, pulse_energy_j=0.004)
    assert_array_equal(doubled.fluence_j_m2, 2 * first.fluence_j_m2)
    assert doubled.incident_exposure_j_m2 == 2 * first.incident_exposure_j_m2
    assert doubled.total_interactions == first.total_interactions
    other = run(a, s, g, seed=3026)
    assert first != other
    assert not np.array_equal(first.fluence_j_m2, other.fluence_j_m2)
    assert first.photon_packets == 40 and first.seed == 2026


def test_global_random_state_and_input_maps_are_untouched():
    original_state = np.random.get_state()
    try:
        np.random.seed(712)
        before = np.random.get_state()
        maps = [np.full((2, 3, 4), value) for value in (10.0, 100.0, 0.5)]
        originals = [array.copy() for array in maps]
        run(*maps)
        after = np.random.get_state()
        assert before[0] == after[0]
        assert_array_equal(before[1], after[1])
        assert before[2:] == after[2:]
        for array, original in zip(maps, originals, strict=True):
            assert_array_equal(array, original)
    finally:
        np.random.set_state(original_state)


def test_result_is_deeply_immutable():
    result = run()
    assert isinstance(result, MonteCarloResult)
    with pytest.raises(FrozenInstanceError):
        result.seed = 5
    with pytest.raises(ValueError):
        result.fluence_j_m2[0, 0, 0] = 1
    with pytest.raises(ValueError):
        result.fluence_j_m2.setflags(write=True)


def test_non_cubic_axes_and_full_entrance_face():
    shape = (4, 3, 5)
    h, energy, packets, seed = 0.002, 0.003, 100, 42
    result = run(
        np.zeros(shape),
        voxel_size_m=h,
        pulse_energy_j=energy,
        photon_packets=packets,
        seed=seed,
    )
    rng = np.random.Generator(np.random.MT19937(seed))
    launches = rng.random((packets, 3))  # x, y, optical depth per vacuum packet
    counts = np.zeros(shape[:2], dtype=int)
    for x, y in launches[:, :2]:
        counts[int(x * shape[0]), int(y * shape[1])] += 1
    expected = counts[:, :, None] * energy / packets / h**2 * (1 - 1e-9)
    assert result.fluence_j_m2.shape == shape
    assert_allclose(result.fluence_j_m2, np.broadcast_to(expected, shape), rtol=1e-14)
    assert_allclose(result.incident_exposure_j_m2, energy / (4 * 3 * h**2))


@pytest.mark.parametrize("name", ["mu_a", "mu_s", "g"])
@pytest.mark.parametrize("bad", [-1.0, np.nan, np.inf, -np.inf, 1j])
def test_invalid_map_values(name, bad):
    maps = {key: np.zeros((1, 1, 4)) for key in ("mu_a", "mu_s", "g")}
    maps[name] = np.full((1, 1, 4), bad)
    with pytest.raises(ValueError):
        run(**maps)


@pytest.mark.parametrize("name", ["mu_a", "mu_s", "g"])
@pytest.mark.parametrize(
    "shape", [(), (4,), (1, 4), (1, 1, 4, 1), (1, 0, 4), (2, 1, 4)]
)
def test_invalid_map_shapes(name, shape):
    maps = {key: np.zeros((1, 1, 4)) for key in ("mu_a", "mu_s", "g")}
    maps[name] = np.zeros(shape)
    with pytest.raises(ValueError):
        run(**maps)


@pytest.mark.parametrize("bad", [1.0, 1.1])
def test_g_upper_bound(bad):
    with pytest.raises(ValueError):
        run(g=np.full((1, 1, 4), bad))


@pytest.mark.parametrize("name", ["voxel_size_m", "pulse_energy_j"])
@pytest.mark.parametrize("bad", [0, -1, np.nan, np.inf, True, np.bool_(False), [1], 1j])
def test_invalid_physical_scalars(name, bad):
    with pytest.raises((TypeError, ValueError)):
        run(**{name: bad})


@pytest.mark.parametrize("name", ["photon_packets", "seed"])
@pytest.mark.parametrize("bad", [True, np.bool_(True), 2.0, 1.5, np.nan, np.inf, "2"])
def test_integer_contract(name, bad):
    with pytest.raises(TypeError):
        run(**{name: bad})


@pytest.mark.parametrize("bad", [0, -1])
def test_positive_packet_count(bad):
    with pytest.raises(ValueError):
        run(photon_packets=bad)


def test_signed_and_numpy_integer_seeds():
    assert run(seed=-2026, photon_packets=np.int64(3)) == run(
        seed=np.int64(-2026), photon_packets=3
    )


@pytest.mark.parametrize(
    "kwargs",
    [{"voxel_size_m": 1e-200}, {"voxel_size_m": 1e200}, {"pulse_energy_j": 1e308}],
)
def test_unrepresentable_normalization(kwargs):
    with pytest.raises(ValueError, match="representable"):
        run(**kwargs)


def test_extinction_overflow():
    with pytest.raises(ValueError, match=r"mu_a \+ mu_s"):
        run(np.full((1, 1, 1), 1e308), np.full((1, 1, 1), 1e308))


class ScriptedRNG:
    """Controlled histories verify physics independently of random streams."""

    def __init__(self, values):
        self.values = iter(values)
        self.draws = 0

    def random(self):
        self.draws += 1
        return next(self.values)


def controlled(monkeypatch, values, **kwargs):
    rng = ScriptedRNG(values)
    monkeypatch.setattr(mc.np.random, "Generator", lambda _: rng)
    return run(photon_packets=1, voxel_size_m=1, pulse_energy_j=1, **kwargs), rng


def test_residual_depth_across_heterogeneous_and_vacuum_layers(monkeypatch):
    # Depth 1: consume .2*(1-eps), cross vacuum without consuming depth,
    # then absorb inside coefficient-2 layer. No new draw at either interface.
    a = np.array([0.2, 0.0, 2.0]).reshape(1, 1, 3)
    result, rng = controlled(monkeypatch, [0.5, 0.5, exp(-1)], mu_a=a)
    expected = [1 - 1e-9, 1 - 1e-9, (1 - 0.2 * (1 - 1e-9)) / 2]
    assert_allclose(result.fluence_j_m2.ravel(), expected, rtol=1e-14)
    assert rng.draws == 3
    assert result.absorbed_packets == result.total_interactions == 1
    assert result.escaped_packets == result.truncated_packets == 0


@pytest.mark.parametrize("draw,survived", [(0.1, True), (0.10001, False)])
def test_roulette_survival_and_preinteraction_weight(monkeypatch, draw, survived):
    # First flight .25, then absorption leaves 5e-5. Isotropic backscatter
    # points to z_min. A survivor is boosted to 5e-4 for the remaining flight.
    values = [0.5, 0.5, exp(-0.25), 0.0, 0.0, draw]
    if survived:
        values.append(exp(-2))
    result, _ = controlled(
        monkeypatch,
        values,
        mu_a=np.full((1, 1, 1), 1 - 5e-5),
        mu_s=np.full((1, 1, 1), 5e-5),
    )
    expected = 0.25 + (5e-4 * (0.25 + 1e-9) if survived else 0)
    assert_allclose(result.fluence_j_m2.item(), expected, rtol=1e-14)
    assert result.escaped_packets == int(survived)
    assert result.roulette_terminated_packets == int(not survived)
    assert result.absorbed_packets == result.truncated_packets == 0


def test_historical_cap_is_reached_with_positive_weight():
    # Optical thickness 1e12 confines one purely scattering packet easily
    # through the actual historical cap. This checks the production constant.
    result = run(
        np.zeros((1, 1, 1)), np.full((1, 1, 1), 1e12), voxel_size_m=1, photon_packets=1
    )
    assert result.total_interactions == 100_000
    assert result.truncated_packets == 1
    assert result.escaped_packets == result.absorbed_packets == 0
    assert result.roulette_terminated_packets == 0


def test_termination_on_last_allowed_interaction_is_not_truncation(monkeypatch):
    monkeypatch.setattr(mc, "_MAX_INTERACTIONS", 1)
    result, _ = controlled(monkeypatch, [0.5, 0.5, exp(-0.5)], mu_a=np.ones((1, 1, 1)))
    assert result.absorbed_packets == 1
    assert result.truncated_packets == 0


@pytest.mark.parametrize(
    "direction", [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
)
def test_open_boundary_on_each_face(monkeypatch, direction):
    monkeypatch.setattr(mc, "_scatter", lambda *args: direction)
    result, _ = controlled(
        monkeypatch,
        [0.5, 0.5, exp(-0.5), exp(-2)],
        mu_a=np.zeros((1, 1, 1)),
        mu_s=np.ones((1, 1, 1)),
    )
    assert result.escaped_packets == result.total_interactions == 1
    assert_allclose(result.fluence_j_m2.item(), 1, atol=1.01e-9, rtol=0)


@pytest.mark.parametrize(
    "direction",
    [(1 / sqrt(3),) * 3, (-1 / sqrt(3),) * 3, (1 / sqrt(2), 1 / sqrt(2), 0)],
)
def test_exact_corner_and_edge_crossings(direction):
    position = (1.5, 1.5, 1.5)
    index = (1, 1, 1)
    distances = mc._face_distances(position, direction, index, 1)
    crossed = mc._cross_face(position, direction, index, 1, distances)
    expected = tuple(2 if u > 0 else 0 if u < 0 else 1 for u in direction)
    assert tuple(int(p) for p in crossed) == expected
    assert_allclose(min(distances), 0.5 / max(abs(u) for u in direction))


def test_grazing_nudge_guarantees_face_progress():
    position = (1.0, 0.5, 0.5)
    direction = (-1e-20, 1.0, 0.0)
    distances = mc._face_distances(position, direction, (1, 0, 0), 1)
    crossed = mc._cross_face(position, direction, (1, 0, 0), 1, distances)
    assert crossed[0] < 1.0
    assert min(distances) == 0.0


def test_negative_grazing_crossing_survives_index_division_roundoff():
    h = 1e-4
    position = (9 * h, 0.5 * h, 0.5 * h)
    direction = (-1e-20, 1.0, 0.0)
    distances = mc._face_distances(position, direction, (9, 0, 0), h)
    crossed = mc._cross_face(position, direction, (9, 0, 0), h, distances)
    assert crossed[0] < 9 * h
    assert mc._voxel_index(crossed, (10, 1, 1), h) == (8, 0, 0)


def test_packet_termination_counts_partition_all_packets():
    result = run(
        np.full((2, 3, 4), 300.0), np.full((2, 3, 4), 600.0), photon_packets=500
    )
    assert result.roulette_terminated_packets > 0
    assert result.escaped_packets > 0
    assert (
        result.escaped_packets
        + result.truncated_packets
        + result.absorbed_packets
        + result.roulette_terminated_packets
        == 500
    )


@pytest.mark.parametrize("direction", [(0, 0, 1), (0, 0, -1), (0.6, 0, 0.8)])
@pytest.mark.parametrize("g", [0.0, 1e-13, 0.8, np.nextafter(1.0, 0.0)])
def test_hg_normalization_and_mean_cosine(direction, g):
    rng = np.random.Generator(np.random.MT19937(7))
    scattered = np.array([mc._scatter(direction, g, rng) for _ in range(3000)])
    assert_allclose(np.linalg.norm(scattered, axis=1), 1, atol=3e-16)
    assert abs(np.mean(scattered @ direction) - g) < 0.035


def test_pure_absorption_layer_matches_analytic_fluence():
    # E/A * exp(-mu*z0) * (1-exp(-mu*h))/(mu*h), adjusted for epsilon.
    mu, h, energy = 100.0, 0.01, 0.002
    result = run(np.full((1, 1, 3), mu), photon_packets=12_000)
    optical_step = mu * h * (1 - 1e-9)
    expected = energy / h**2 * np.exp(-optical_step * np.arange(3))
    expected *= -np.expm1(-optical_step) / (mu * h)
    assert_allclose(result.fluence_j_m2.ravel(), expected, rtol=0.04)
    assert result.escaped_packets + result.absorbed_packets == result.photon_packets
