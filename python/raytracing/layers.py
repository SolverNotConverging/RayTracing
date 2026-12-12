"""Transmission through finite parallel dielectric layers in a common lossless exterior.

Use Stack.plane_wave for an infinite planar stack or frequency_response for two
points on opposite sides. The first model sums an infinite echo train. The second
retains explicit stationary paths through the common rectangular footprint.
"""

from __future__ import annotations

import numpy as np

from ._core.layers import Layer, Path, Stack

__all__ = ["Layer", "Path", "Stack", "frequency_response"]


def frequency_response(stack: Stack, tx, rx, frequencies_hz, max_internal_reflections=0,
                       output="matched_port"):
    """Compute explicit finite-link transmission at each frequency.

    Retain at most max_internal_reflections bounces per path. One slab round
    trip costs two reflections. Output is either a dimensionless matched-port
    transfer or the projected electric field in V/m. All source and receiver
    antenna patterns are reevaluated at each tone.

    Point propagation assumes weak loss (Im(n)/Re(n) <= 0.01). Side-wall
    interactions, edge scattering and rays bypassing the footprint are excluded.
    """
    from .channel import FrequencyResponse, _describe, _frequencies, _port_metadata, _scene_hash

    if output not in ("matched_port", "field"):
        raise ValueError("output must be 'matched_port' or 'field'")
    frequencies = _frequencies(frequencies_hz)
    result = stack._frequency_response(tx, rx, frequencies, max_internal_reflections, output == "matched_port")
    paths = result.paths
    geometry = {}
    if result.aligned:
        shape = len(paths), len(frequencies)
        geometry = dict(
            contributions=np.asarray(result.contributions, complex).reshape(shape),
            fields=np.asarray(result.fields, complex).reshape(*shape, 3),
            delays=np.asarray([p.delay for p in paths]),
            vertices=tuple(p.vertices for p in paths),
            kinds=tuple("transmission" if not p.internal_reflections else "internal echo" for p in paths),
        )
    else:
        geometry["warnings"] = ("Layer path set changes across frequencies. Only summed transfer is available.",)
    stack_metadata = _describe(stack)
    return FrequencyResponse(frequencies, result.values, output=output, **geometry, metadata={
        **_port_metadata(tx, rx),
        "scene_hash": _scene_hash(stack_metadata),
        "stack": stack_metadata,
        "model": "plane-parallel point transmission",
        "thickness_m": stack.thickness,
        "max_internal_reflections": max_internal_reflections,
        "time_origin": "transmitter",
        "geometry_frequency_hz": frequencies[0],
        "path_regions": [p.regions for p in paths],
        "internal_reflections": [p.internal_reflections for p in paths],
    })
