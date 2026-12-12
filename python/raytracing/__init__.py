"""Electromagnetic ray tracing: point-ray multipath and Gaussian-beam solvers.

The numerical types come from the native ``_core`` extension. Gaussian-beam
transport lives in :mod:`raytracing.beam`; plotting helpers import Matplotlib
or PyVista on first use.
"""
from ._core import (
    __version__, FREE_SPACE_IMPEDANCE, SPEED_OF_LIGHT, VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY,
    Antenna, Box, Candidate, Cylinder, DeduplicationOptions, DiffractionCoefficients, DiffractionPath,
    Disk, FarfieldImportOptions, FarfieldPattern, Fresnel, ImpulseResponse, ImpulseTap, Isotropic,
    Material, MaterialKind, NativeScene, NativeSpectrum, Path, PathField, PhasorConvention,
    Polarization, PowerReference, Receiver, ReceiverApproach, Rectangle, RectangularAperture,
    RefinementOptions, RefinementResult, RefinementStatus, Reflection, Scene, SequenceEvaluation,
    SequenceReflection, SequenceStatus, ShortDipole, SimulationResult, SolverConfig, SolverDiagnostics,
    Sphere, SpreadingOptions, SpreadingResult, SpreadingStatus, ThinWireDipole, TraceStatus,
    Transmitter, Triangle, Wedge, calculate_spreading, compile_geometry, cuda_available,
    evaluate_spectrum, faces, fresnel, frozen_response, launch_directions, load_farfield,
    pec_diffraction, refine_path, set_receiver_antenna, solve, solve_compiled, solve_spectrum,
    stationary_edge_path, utd_transition, visible,
)
from . import beam, layers, radar
from .channel import *  # noqa: F403
from .diagnostics import *  # noqa: F403
from .plot import plot_impulse_response, plot_field
from .view import show_paths, show_beams, preview
