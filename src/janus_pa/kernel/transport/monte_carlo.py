"""Historical voxel Monte Carlo transport, with SI track-length fluence.

Scientific reference: matlab-legacy/code/experimentos/
simulateDualWavelengthFluenceMC.m (the per-channel loop only). Illumination is
uniform over xy, collimated along +z, with open boundaries on all six faces.
Refractive-index mismatch is neglected; no refractive index is assumed.

Vacuum traversal and floating-point face guards are Janus-PA robustness
extensions. MT19937 is local, but its sequence is NOT MATLAB's Twister sequence.
This float64 reference engine is intentionally separate from the public wrapper
so a future accelerated backend need not change callers.
"""

from dataclasses import dataclass, fields
from math import copysign, cos, hypot, inf, isfinite, log, pi, sin, sqrt
from numbers import Integral, Real

import numpy as np
from numpy.typing import ArrayLike, NDArray

_MAX_INTERACTIONS = 100_000
_ROULETTE_THRESHOLD = 1e-4
_ROULETTE_SURVIVAL = 0.10
_TINY = np.finfo(np.float64).tiny
_EPSILON_FRACTION = 1e-9


@dataclass(frozen=True, slots=True, eq=False)
class MonteCarloResult:
    """Immutable fluence in J/m², indexed (x, y, z), and deterministic counts.

    Each packet ends in exactly one of escaped, truncated, absorbed or roulette
    terminated. Truncation means positive weight after the interaction cap and
    can bias fluence. Equality compares the array and all diagnostics exactly.
    The array uses immutable storage, including when constructed by a caller.
    """

    fluence_j_m2: NDArray[np.float64]
    photon_packets: int
    seed: int
    escaped_packets: int
    truncated_packets: int
    absorbed_packets: int
    roulette_terminated_packets: int
    total_interactions: int
    incident_exposure_j_m2: float

    def __post_init__(self) -> None:
        array = np.asarray(self.fluence_j_m2, dtype=np.float64)
        if array.ndim != 3:
            raise ValueError("fluence_j_m2 must be a 3-D array.")
        immutable = np.frombuffer(array.tobytes(), dtype=np.float64).reshape(
            array.shape
        )
        object.__setattr__(self, "fluence_j_m2", immutable)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, MonteCarloResult):
            return NotImplemented
        return np.array_equal(self.fluence_j_m2, other.fluence_j_m2) and all(
            getattr(self, field.name) == getattr(other, field.name)
            for field in fields(self)
            if field.name != "fluence_j_m2"
        )

    __hash__ = None


def _positive_scalar(value: float, name: str) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise TypeError(f"{name} must be a finite positive real scalar.")
    value = float(value)
    if not isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a finite positive real scalar.")
    return value


def _integer(value: int, name: str, *, positive: bool = False) -> int:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral):
        raise TypeError(f"{name} must be an integer (not bool).")
    value = int(value)
    if positive and value <= 0:
        raise ValueError(f"{name} must be positive.")
    return value


def simulate_fluence(
    mu_a: ArrayLike,
    mu_s: ArrayLike,
    g: ArrayLike,
    *,
    voxel_size_m: float,
    pulse_energy_j: float,
    photon_packets: int,
    seed: int,
) -> MonteCarloResult:
    """Simulate a single optical channel using prebuilt (Nx, Ny, Nz) maps.

    ``mu_a`` and ``mu_s`` are finite nonnegative coefficients in m^-1; ``g``
    is finite with 0 <= g < 1. All maps must be nonempty 3-D arrays of the same
    shape. Cubic voxel edge and pulse energy must be finite and positive.
    Packet count is a positive integer; seed is an integer; booleans are rejected.
    Signed seeds are supported: negative seeds use SeedSequence([abs(seed), 1]);
    nonnegative seeds are passed directly to MT19937. Global RNG state is unused.

    The domain is [0, Nx*h) × [0, Ny*h) × [0, Nz*h). Packets start at uniformly
    sampled x/y, z = 1e-9*h, direction (0, 0, 1), weight 1. At voxel interfaces
    the same residual optical depth is retained. The historical 1e-9*h nudge
    contributes neither track length nor optical depth. Consequently a vacuum
    column gives (1 - 1e-9)*E/h² per voxel up to roundoff, rather than exactly
    E/h²: the launch offset and interface nudges omit those tiny segments.

    Vacuum (mu_a + mu_s == 0) is traversed ballistically, with track length
    accumulated and optical depth unchanged. This is a Janus-PA extension,
    not a verified historical behavior. Accumulation and output are float64.
    Fluence is E/(N*h³) times weighted track length, with no additional area,
    absorption, peak or photon-energy normalization. Incident exposure alone
    is E/(Nx*Ny*h²). There is no pulse-duration or time-of-flight model.

    TypeError reports invalid scalar types; ValueError reports invalid values or
    unrepresentable scales; FloatingPointError reports a nonfinite accumulated
    result. No experiment defaults are supplied.
    """
    maps = []
    for name, value in (("mu_a", mu_a), ("mu_s", mu_s), ("g", g)):
        if np.iscomplexobj(value):
            raise ValueError(f"{name} must be real.")
        array = np.asarray(value, dtype=np.float64)
        if array.ndim != 3 or array.size == 0:
            raise ValueError(f"{name} must be a nonempty 3-D array.")
        if not np.all(np.isfinite(array)) or np.any(array < 0):
            raise ValueError(f"{name} must be finite and nonnegative.")
        maps.append(array)
    absorption, scattering, anisotropy = maps
    if absorption.shape != scattering.shape or absorption.shape != anisotropy.shape:
        raise ValueError("mu_a, mu_s and g must have identical shape.")
    if np.any(anisotropy >= 1):
        raise ValueError("g must satisfy 0 <= g < 1.")
    h = _positive_scalar(voxel_size_m, "voxel_size_m")
    energy = _positive_scalar(pulse_energy_j, "pulse_energy_j")
    packets = _integer(photon_packets, "photon_packets", positive=True)
    seed = _integer(seed, "seed")
    with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
        extinction = absorption + scattering
        lengths = np.asarray(absorption.shape, dtype=np.float64) * h
        volume = np.float64(h) ** 3
        area = lengths[0] * lengths[1]
        scale = energy / packets / volume
        exposure = energy / area
    if not np.all(np.isfinite(extinction)):
        raise ValueError("mu_a + mu_s must be representable in float64.")
    derived = (*lengths, volume, area, scale, exposure, _EPSILON_FRACTION * h)
    if any(not isfinite(value) or value <= 0 for value in derived):
        raise ValueError("Physical lengths and normalization must be representable.")
    rng = np.random.Generator(np.random.MT19937(seed if seed >= 0 else [abs(seed), 1]))
    tracks, escaped, truncated, absorbed, roulette, interactions = _transport(
        extinction, scattering, anisotropy, h, packets, rng
    )
    with np.errstate(over="ignore", invalid="ignore"):
        fluence = tracks * scale
    if not np.all(np.isfinite(fluence)):
        raise FloatingPointError("Track-length fluence overflowed float64.")
    return MonteCarloResult(
        fluence,
        packets,
        seed,
        escaped,
        truncated,
        absorbed,
        roulette,
        interactions,
        float(exposure),
    )


def _voxel_index(position, shape, h):
    # p/h can round onto an integer even if p is strictly below that face.
    # Compare against the same physical faces used by the traversal, otherwise
    # a negative grazing crossing can repeatedly select its previous voxel.
    result = []
    for p, n in zip(position, shape, strict=True):
        i = min(int(p / h), n - 1)
        if i > 0 and p < i * h:
            i -= 1
        elif i + 1 < n and p >= (i + 1) * h:
            i += 1
        result.append(i)
    return tuple(result)


def _face_distances(position, direction, index, h):
    """Zero direction components never select a face; roundoff cannot go backward."""
    return tuple(
        max(0.0, ((i + (u > 0)) * h - p) / u) if u else inf
        for p, u, i in zip(position, direction, index, strict=True)
    )


def _cross_face(position, direction, index, h, distances):
    distance = min(distances)
    nudged = [
        p + (distance + _EPSILON_FRACTION * h) * u
        for p, u in zip(position, direction, strict=True)
    ]
    # At grazing incidence the nudge can round away. nextafter guarantees
    # progress across every tied face, including exact edge and corner hits.
    for axis, face_distance in enumerate(distances):
        if face_distance == distance:
            u = direction[axis]
            face = (index[axis] + (u > 0)) * h
            past = float(np.nextafter(face, inf if u > 0 else -inf))
            nudged[axis] = max(nudged[axis], past) if u > 0 else min(nudged[axis], past)
    return nudged


def _scatter(direction, g, rng):
    random = rng.random()
    if abs(g) < 1e-12:
        cosine = 2 * random - 1
    else:
        # Algebraically equivalent to historical HG, but (1-g)*(1+g) avoids
        # cancellation in 1-g² as g approaches 1.
        ratio = (1 - g) * (1 + g) / (1 - g + 2 * g * random)
        cosine = (1 + g * g - ratio * ratio) / (2 * g)
    cosine = min(1.0, max(-1.0, cosine))
    sine = sqrt(max(0.0, 1 - cosine * cosine))
    phi = 2 * pi * rng.random()
    cp, sp = cos(phi), sin(phi)
    ux, uy, uz = direction
    if abs(uz) > 0.99999:
        result = (sine * cp, sine * sp, copysign(1.0, uz) * cosine)
    else:
        transverse = sqrt(max(0.0, 1 - uz * uz))
        result = (
            sine * (ux * uz * cp - uy * sp) / transverse + ux * cosine,
            sine * (uy * uz * cp + ux * sp) / transverse + uy * cosine,
            -sine * cp * transverse + uz * cosine,
        )
    norm = hypot(*result)
    return tuple(component / norm for component in result)


def _transport(extinction, scattering, anisotropy, h, packets, rng):
    """Private reference engine: no normalization, public validation or I/O."""
    shape = extinction.shape
    lengths = tuple(n * h for n in shape)
    tracks = np.zeros(shape, dtype=np.float64)
    escaped = truncated = absorbed = roulette = total_interactions = 0
    for _ in range(packets):
        position = [
            rng.random() * lengths[0],
            rng.random() * lengths[1],
            _EPSILON_FRACTION * h,
        ]
        direction = (0.0, 0.0, 1.0)
        weight = 1.0
        interactions = 0
        exited = False
        while weight > 0 and interactions < _MAX_INTERACTIONS:
            tau = -log(max(rng.random(), _TINY))
            while True:
                if any(
                    p < 0 or p >= length
                    for p, length in zip(position, lengths, strict=True)
                ):
                    escaped += 1
                    exited = True
                    break
                index = _voxel_index(position, shape, h)
                mu_t = float(extinction[index])
                distances = _face_distances(position, direction, index, h)
                face_distance = min(distances)
                optical_depth = mu_t * face_distance
                if mu_t > 0 and tau <= optical_depth:
                    distance = tau / mu_t
                    tracks[index] += weight * distance
                    position = [
                        p + distance * u
                        for p, u in zip(position, direction, strict=True)
                    ]
                    interactions += 1
                    weight *= float(scattering[index]) / mu_t
                    if weight <= 0:
                        absorbed += 1
                        break
                    direction = _scatter(direction, float(anisotropy[index]), rng)
                    if weight < _ROULETTE_THRESHOLD:
                        if rng.random() <= _ROULETTE_SURVIVAL:
                            weight /= _ROULETTE_SURVIVAL
                        else:
                            weight = 0.0
                            roulette += 1
                    break
                tracks[index] += weight * face_distance
                position = _cross_face(position, direction, index, h, distances)
                # Vacuum is deliberately ballistic and consumes no optical depth.
                tau = max(0.0, tau - optical_depth)
            if exited:
                break
        total_interactions += interactions
        if interactions >= _MAX_INTERACTIONS and weight > 0:
            truncated += 1
    return tracks, escaped, truncated, absorbed, roulette, total_interactions
