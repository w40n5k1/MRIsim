# By Bruno Mota - METAbio
"""Tests of the pixel colors and of the vector-sum view (run headless with the Agg backend).
Run from the folder of this package:  python -m pytest -q

1. test_chain_ends_at_the_signal: the partial sums of the pixels' transverse magnetization start at 0 and end
   at the signal, at every instant; at an acquired sample the end of the chain is that sample.
2. test_chain_of_a_uniform_object: for a uniform object the chain is straight at k = 0 (every pixel in phase,
   so |S| is the length of the chain) and closed at every other k (the DFT of a constant vanishes there), while
   it still has links of nonzero length.
3. test_phase_mode_shows_the_density_at_rest: with no transverse magnetization the "phase" cell mode is the
   "density" mode, gray; right after the 90 degree pulse the cells are saturated, with the hue of the phase of
   M_perp and the brightness of the density.
4. test_plot_vector_sum_scales: the full disc has radius sum(M0), the zoomed disc the radius of the farthest
   point of the chain.
"""
import colorsys
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from mrisim import load_json, load_tissues, load_phantom, compile_sequence, simulate, plot_pixels, plot_vector_sum, vector_chain
from mrisim.plot import cell_rgb

ROOT = pathlib.Path(__file__).resolve().parent.parent
TIS = load_tissues(ROOT / "tissues.json")


def _run(seq, phantom, N, params=None):
    S = compile_sequence(load_json(ROOT / "sequences" / f"{seq}.json"), params, "pt", N)
    ph = load_phantom(ROOT / "phantoms" / f"{phantom}.json", N, TIS)
    return simulate(S, ph.M0, ph.T1, ph.T2), ph


@pytest.mark.parametrize("seq,phantom,N", [("spin_echo", "ramp", 5), ("fast_spin_echo", "brain", 9), ("flair", "brain", 7)])
def test_chain_ends_at_the_signal(seq, phantom, N):
    sim, _ = _run(seq, phantom, N)
    for i in range(0, len(sim.times), max(1, len(sim.times) // 400)):
        c = vector_chain(sim, i)
        assert c.shape == (N * N + 1,) and c[0] == 0
        assert abs(c[-1] - sim.signal[i]) < 1e-12 * sim.Smax
        assert np.allclose(np.diff(c), sim.Mx[i] + 1j * sim.My[i], atol=1e-12 * sim.Smax)
    for s in sim.samples:
        assert abs(vector_chain(sim, s["idx"])[-1] - s["S"]) < 1e-12 * sim.Smax


def test_chain_of_a_uniform_object():
    N = 7
    sim, _ = _run("spin_echo", "uniform", N)
    seen = 0
    for s in sim.samples:
        c = vector_chain(sim, s["idx"])
        length = np.abs(np.diff(c)).sum()
        assert length > 1e-3 * sim.Smax                      # the pixels do have transverse magnetization
        if s["kx"] == 0 and s["ky"] == 0:
            assert abs(abs(c[-1]) - length) < 1e-9 * length  # straight: all pixels in phase
            seen += 1
        else:
            assert abs(c[-1]) < 1e-9 * length                # closed: the pixel phases cancel
            assert np.abs(c).max() > 1e-3 * length           # ... although the chain leaves the origin
    assert seen >= 1


def test_phase_mode_shows_the_density_at_rest():
    N = 5
    sim, ph = _run("spin_echo", "ramp", N)
    rest = cell_rgb(sim, 0, "phase")
    assert np.array_equal(rest, cell_rgb(sim, 0, "density"))
    assert np.ptp(rest, axis=2).max() == 0                   # gray
    assert rest.min() >= 0.1                                 # never dark where there is no transverse magnetization
    # The instant at which the pixels are most nearly transverse: just after the first excitation pulse.
    on = sim.M0 > 1e-9
    frac = (np.hypot(sim.Mx, sim.My)[:, on] / sim.M0[on]).min(axis=1)
    i = int(frac.argmax())
    assert frac[i] > 0.9                                     # less than 1 by the T2 decay over half the drawn pulse width
    img = cell_rgb(sim, i, "phase").reshape(N * N, 3)
    g = 0.1 + 0.9 * sim.M0 / sim.M0.max()
    for p in np.flatnonzero(on):
        phi = np.arctan2(sim.My[i][p], sim.Mx[i][p])
        a = np.sqrt(min(1.0, np.hypot(sim.Mx[i][p], sim.My[i][p]) / sim.M0[p]))
        hue = np.array(colorsys.hls_to_rgb((phi / (2 * np.pi)) % 1.0, 0.46, 0.85))
        assert np.allclose(img[p], g[p] * ((1 - a) + a * hue), atol=1e-12)
        assert np.ptp(img[p]) > 0.3 * g[p]                   # colored, not gray
    assert np.array_equal(cell_rgb(sim, i, "tissue", ph), ph.colors())
    assert np.array_equal(cell_rgb(sim, i, "tissue"), cell_rgb(sim, i, "density"))


def test_plot_vector_sum_scales():
    sim, ph = _run("spin_echo", "brain", 9)
    s = next(s for s in sim.samples if (s["kx"], s["ky"]) == (2, 1))
    far = np.abs(vector_chain(sim, s["idx"])).max()
    assert 0 < far < sim.Smax
    fig, (a, b, c) = plt.subplots(1, 3)
    assert plot_vector_sum(sim, s["idx"], ax=a) is a
    assert plot_vector_sum(sim, s["idx"], ax=b, zoom=True) is b
    assert np.allclose(a.get_xlim(), (-1.04 * sim.Smax, 1.04 * sim.Smax)) and np.allclose(a.get_ylim(), a.get_xlim())
    assert np.allclose(b.get_xlim(), (-1.04 * far, 1.04 * far)) and np.allclose(b.get_ylim(), b.get_xlim())
    plot_vector_sum(sim, 0, ax=c, zoom=True)                 # equilibrium: no chain, the disc keeps the full radius
    assert np.allclose(c.get_xlim(), (-1.04 * sim.Smax, 1.04 * sim.Smax))
    for mode in ("density", "tissue", "phase"):
        plot_pixels(sim, s["idx"], phantom=ph, mode=mode)
    fig.canvas.draw()
    plt.close("all")
